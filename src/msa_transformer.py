"""MSA Transformer (esm_msa1b_t12_100M_UR50S) variant effect scores.

Protocol follows Meier et al. 2021: the query is row 0 of a sub-sampled MSA;
for each column we mask the query residue and read the log-odds of mutant vs
wild type at that position. Uses the Chen et al. curated B1 alignment, which
covers NDM-1 positions 47-268 (wider than the Pfam domain).
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1  # noqa: E402

OUT = "results/esm/msa_transformer_subs.csv"


def read_fasta(p):
    names, seqs, n, cur = [], [], None, []
    for line in open(p):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if n is not None:
                names.append(n)
                seqs.append("".join(cur))
            n, cur = line[1:], []
        elif line:
            cur.append(line.strip())
    if n is not None:
        names.append(n)
        seqs.append("".join(cur))
    return names, seqs


def pick_rows(msa, n_rows, rng):
    """Query (row 0) plus a diversity-spread sample of the rest."""
    if len(msa) <= n_rows:
        return list(range(len(msa)))
    keep = [0]
    pool = rng.permutation(np.arange(1, len(msa)))[: 12 * n_rows]
    arr = np.array([list(msa[i]) for i in pool])
    chosen = np.zeros(len(pool), bool)
    # greedy max-min hamming distance, seeded from the query
    q = np.array(list(msa[0]))
    mind = (arr != q).mean(1)
    for _ in range(n_rows - 1):
        j = int(np.argmax(np.where(chosen, -1, mind)))
        chosen[j] = True
        keep.append(int(pool[j]))
        d = (arr != arr[j]).mean(1)
        mind = np.minimum(mind, d)
    return keep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", type=int, default=256)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--groups", type=int, default=16)
    ap.add_argument("--validate", action="store_true")
    a = ap.parse_args()

    names, seqs = read_fasta("data/raw/chen/MOESM9.txt")
    L = len(seqs[0])
    print(f"Chen B1 alignment: {len(seqs)} x {L}")

    tab = pd.read_csv("data/proc/chen_dca.csv", low_memory=False)
    m = tab[["pos_model", "pos_ndm"]].dropna()
    col2ndm = {int(r.pos_model) - 1: int(r.pos_ndm) for _, r in m.iterrows()}

    # NDM-1 is NOT a row of this alignment; the mapping says which column holds
    # which NDM-1 position, so build the query row from it.
    q = ["-"] * L
    for c, p in col2ndm.items():
        if c < L:
            q[c] = NDM1[p - 1]
    query = "".join(q)
    print(f"constructed NDM-1 query row: {sum(ch != '-' for ch in query)}"
          f"/{L} columns occupied, NDM positions "
          f"{min(col2ndm.values())}-{max(col2ndm.values())}")

    msa = [query] + [s.upper().replace(".", "-") for s in seqs]
    rng = np.random.default_rng(a.seed)
    keep = pick_rows(msa, a.rows, rng)
    nm = ["NDM-1_query"] + [n[:40] for n in names]
    sub = [(nm[i], msa[i]) for i in keep]
    print(f"sub-sampled {len(sub)} rows by greedy max-min diversity")

    model, alphabet = torch.hub.load("facebookresearch/esm:main",
                                     "esm_msa1b_t12_100M_UR50S")
    model.eval()
    bc = alphabet.get_batch_converter()
    _, _, toks = bc([sub])
    print("token tensor", tuple(toks.shape))

    cols = [c for c in sorted(col2ndm) if c < L and msa[0][c] != "-"]
    print(f"scoring {len(cols)} columns")

    def score_cols(groups):
        """Mask each group of well-separated columns in one forward pass."""
        got = {}
        t0 = time.time()
        with torch.no_grad():
            for gi, grp in enumerate(groups):
                t = toks.clone()
                for c in grp:
                    t[0, 0, c + 1] = alphabet.mask_idx   # +1 for the BOS column
                lg = model(t)["logits"][0, 0]
                for c in grp:
                    lp = torch.log_softmax(lg[c + 1], -1)
                    wt = NDM1[col2ndm[c] - 1]
                    lw = lp[alphabet.get_idx(wt)].item()
                    got[c] = {mu: lp[alphabet.get_idx(mu)].item() - lw
                              for mu in AAS if mu != wt}
                el = time.time() - t0
                print(f"  pass {gi+1}/{len(groups)}  {el:.0f}s elapsed, "
                      f"~{el/(gi+1)*(len(groups)-gi-1):.0f}s left", flush=True)
        return got

    # validation: exact one-at-a-time masking on a spread-out subset
    if a.validate:
        probe = cols[:: max(1, len(cols) // 16)][:16]
        print(f"\nvalidating grouped masking against exact masking "
              f"on {len(probe)} columns")
        exact = score_cols([[c] for c in probe])
        grp = score_cols([[c for c in cols[g::a.groups]] for g in range(a.groups)])
        x = [exact[c][m] for c in probe for m in exact[c]]
        y = [grp[c][m] for c in probe for m in exact[c]]
        r = spearmanr(x, y).correlation
        mad = float(np.mean(np.abs(np.array(x) - np.array(y))))
        print(f"  exact vs grouped: Spearman {r:.4f}, mean |diff| {mad:.4f}")
        json.dump({"spearman": float(r), "mean_abs_diff": mad,
                   "n_probe_cols": len(probe), "groups": a.groups},
                  open("results/esm/msa_transformer_validation.json", "w"), indent=2)
        if r < 0.99:
            print("  WARNING: grouped masking disagrees with exact masking")
        got = grp
    else:
        got = score_cols([[c for c in cols[g::a.groups]] for g in range(a.groups)])

    rows = [{"pos": col2ndm[c], "wt": NDM1[col2ndm[c] - 1], "mut": mu,
             "msa_transformer": v}
            for c, d in got.items() for mu, v in d.items()]
    df = pd.DataFrame(rows).sort_values(["pos", "mut"])
    os.makedirs("results/esm", exist_ok=True)
    df.to_csv(OUT, index=False)
    print(f"\nwrote {OUT}: {len(df)} substitutions at {df.pos.nunique()} positions")
    json.dump({"rows_used": len(sub), "alignment": "Chen MOESM9",
               "groups": a.groups,
               "positions": int(df.pos.nunique())},
              open("results/esm/msa_transformer_meta.json", "w"), indent=2)


if __name__ == "__main__":
    main()
