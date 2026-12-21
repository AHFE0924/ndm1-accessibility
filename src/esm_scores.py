"""Zero-shot protein-language-model scores for every NDM-1 substitution.

For each model we compute, using ONLY the wild-type sequence:
  * masked marginal   log p(mut | x_\\i) - log p(wt | x_\\i)   [Meier et al. 2021]
  * wt marginal       log p(mut | x)    - log p(wt | x)
  * per-position entropy of the masked distribution

Separately, and only to reproduce the original NDMGNN pipeline, we compute the
cross-variant embedding variance over the 15 clinical variant sequences. That
quantity is a function of the clinical mutation list and is NOT a predictor.
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1, variant_sequences  # noqa: E402

MODELS = [
    "esm2_t6_8M_UR50D",
    "esm2_t12_35M_UR50D",
    "esm2_t30_150M_UR50D",
    "esm2_t33_650M_UR50D",
    "esm1v_t33_650M_UR90S_1",
]


def load(name):
    import esm

    model, alphabet = getattr(esm.pretrained, name)()
    model.eval()
    return model, alphabet


@torch.no_grad()
def masked_marginals(model, alphabet, seq, batch_size=4):
    """Return (L, 20) log-prob matrix; row i = masked distribution at position i."""
    bc = alphabet.get_batch_converter()
    _, _, toks = bc([("wt", seq)])
    L = len(seq)
    aa_idx = [alphabet.get_idx(a) for a in AAS]
    out = np.zeros((L, 20), dtype=np.float64)
    t0 = time.time()
    for start in range(0, L, batch_size):
        idxs = list(range(start, min(start + batch_size, L)))
        batch = toks.repeat(len(idxs), 1).clone()
        for row, i in enumerate(idxs):
            batch[row, i + 1] = alphabet.mask_idx  # +1 for BOS
        logits = model(batch)["logits"]
        lp = torch.log_softmax(logits, dim=-1)
        for row, i in enumerate(idxs):
            out[i] = lp[row, i + 1, aa_idx].numpy()
        if start % 40 == 0:
            el = time.time() - t0
            done = min(start + batch_size, L)
            print(
                f"    masked {done}/{L}  {el:.0f}s elapsed, "
                f"~{el / max(done, 1) * (L - done):.0f}s left",
                flush=True,
            )
    return out


@torch.no_grad()
def wt_marginals(model, alphabet, seq):
    bc = alphabet.get_batch_converter()
    _, _, toks = bc([("wt", seq)])
    lp = torch.log_softmax(model(toks)["logits"], dim=-1)[0]
    aa_idx = [alphabet.get_idx(a) for a in AAS]
    return lp[1 : len(seq) + 1, aa_idx].numpy().astype(np.float64)


@torch.no_grad()
def variant_embedding_variance(model, alphabet, repr_layer):
    """Faithful reproduction of the NDMGNN 'signal': variance of final-layer
    per-residue embeddings across the 15 clinical variant sequences."""
    bc = alphabet.get_batch_converter()
    seqs = variant_sequences()
    embs = []
    for name, s in seqs.items():
        _, _, toks = bc([(name, s)])
        rep = model(toks, repr_layers=[repr_layer])["representations"][repr_layer]
        embs.append(rep[0, 1 : len(s) + 1].numpy().astype(np.float64))
    stack = np.stack(embs, axis=0)  # (15, L, D)
    return np.var(stack, axis=0).mean(axis=1)  # (L,)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", nargs="*", default=MODELS)
    ap.add_argument("--outdir", default="results/esm")
    ap.add_argument("--batch", type=int, default=4)
    ap.add_argument("--variance-for", default="esm2_t33_650M_UR50D")
    args = ap.parse_args()

    torch.set_num_threads(os.cpu_count() or 4)
    os.makedirs(args.outdir, exist_ok=True)
    L = len(NDM1)

    for name in args.models:
        sub_path = os.path.join(args.outdir, f"{name}_subs.csv")
        if os.path.exists(sub_path):
            print(f"[skip] {name} already done", flush=True)
            continue
        print(f"\n=== {name} ===", flush=True)
        t0 = time.time()
        model, alphabet = load(model_name := name)
        nparam = sum(p.numel() for p in model.parameters())
        print(f"  loaded {nparam/1e6:.0f}M params in {time.time()-t0:.0f}s", flush=True)

        mm = masked_marginals(model, alphabet, NDM1, args.batch)
        wm = wt_marginals(model, alphabet, NDM1)

        rows = []
        for i, wt in enumerate(NDM1):
            wj = AAS.index(wt)
            for j, mut in enumerate(AAS):
                if mut == wt:
                    continue
                rows.append(
                    {
                        "pos": i + 1,
                        "wt": wt,
                        "mut": mut,
                        "masked_marginal": mm[i, j] - mm[i, wj],
                        "wt_marginal": wm[i, j] - wm[i, wj],
                    }
                )
        pd.DataFrame(rows).to_csv(sub_path, index=False)

        p = np.exp(mm)
        p = p / p.sum(axis=1, keepdims=True)
        ent = -(p * np.log(p + 1e-12)).sum(axis=1)
        pos = pd.DataFrame({"pos": np.arange(1, L + 1), "wt": list(NDM1), "entropy": ent})
        pos[f"wt_logprob"] = [mm[i, AAS.index(NDM1[i])] for i in range(L)]

        if model_name == args.variance_for:
            layer = model.num_layers
            print("  computing cross-variant embedding variance (NDMGNN signal)", flush=True)
            pos["variant_emb_var"] = variant_embedding_variance(model, alphabet, layer)

        pos.to_csv(os.path.join(args.outdir, f"{name}_pos.csv"), index=False)
        print(f"  done in {time.time()-t0:.0f}s -> {sub_path}", flush=True)
        del model
    print("\nALL MODELS COMPLETE", flush=True)


if __name__ == "__main__":
    main()
