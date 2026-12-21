"""EVE-style variational autoencoder on the Chen B1 alignment.

This follows the EVE recipe (Frazer et al. 2021, Nature 599:91) in structure --
a VAE over one-hot aligned sequences, trained with phylogenetic reweighting,
scoring variants by the ELBO difference against wild type -- but uses a plain
Gaussian decoder rather than EVE's Bayesian sparse decoder. It is therefore
labelled "eve_style_vae", not "EVE".
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1  # noqa: E402

GAP = "-"
STATES = [GAP] + AAS                      # 21
S2I = {c: i for i, c in enumerate(STATES)}
THETA = 0.2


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


def seq_weights(X, theta=THETA):
    """1 / (number of sequences within theta identity), computed in blocks."""
    n = len(X)
    w = np.ones(n)
    B = 512
    for i in range(0, n, B):
        blk = X[i:i + B]
        sim = (blk[:, None, :] == X[None, :, :]).mean(2)
        w[i:i + B] = (sim > 1 - theta).sum(1)
    return 1.0 / w


class VAE(nn.Module):
    def __init__(self, L, Q, h=1000, z=50):
        super().__init__()
        d = L * Q
        self.L, self.Q = L, Q
        self.enc = nn.Sequential(nn.Linear(d, h), nn.ReLU(),
                                 nn.Linear(h, h), nn.ReLU())
        self.mu = nn.Linear(h, z)
        self.lv = nn.Linear(h, z)
        self.dec = nn.Sequential(nn.Linear(z, h), nn.ReLU(),
                                 nn.Linear(h, h), nn.ReLU(),
                                 nn.Linear(h, d))

    def forward(self, x):
        e = self.enc(x)
        return self.mu(e), self.lv(e)

    def logits(self, z):
        return self.dec(z).view(-1, self.L, self.Q)

    def elbo(self, x, n_samples=1):
        """x: (B, L*Q) one-hot. Returns per-sequence ELBO."""
        mu, lv = self(x)
        xi = x.view(-1, self.L, self.Q).argmax(-1)
        tot = 0.0
        for _ in range(n_samples):
            z = mu + torch.randn_like(mu) * (0.5 * lv).exp()
            lg = torch.log_softmax(self.logits(z), -1)
            rec = lg.gather(2, xi.unsqueeze(-1)).squeeze(-1).sum(1)
            tot = tot + rec
        rec = tot / n_samples
        kl = -0.5 * (1 + lv - mu.pow(2) - lv.exp()).sum(1)
        return rec - kl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, default=12000)
    ap.add_argument("--batch", type=int, default=256)
    ap.add_argument("--samples", type=int, default=20)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    torch.manual_seed(a.seed)
    rng = np.random.default_rng(a.seed)

    names, seqs = read_fasta("data/raw/chen/MOESM9.txt")
    Lf = len(seqs[0])
    tab = pd.read_csv("data/proc/chen_dca.csv", low_memory=False)
    m = tab[["pos_model", "pos_ndm"]].dropna()
    col2ndm = {int(r.pos_model) - 1: int(r.pos_ndm) for _, r in m.iterrows()}
    cols = [c for c in sorted(col2ndm) if c < Lf]
    pos = [col2ndm[c] for c in cols]
    L = len(cols)
    print(f"alignment {len(seqs)} x {Lf} -> {L} mapped columns "
          f"(NDM {min(pos)}-{max(pos)})")

    Xc = np.array([[S2I.get(s[c].upper(), 0) for c in cols] for s in seqs],
                  dtype=np.int8)
    print("computing sequence weights ...", flush=True)
    w = seq_weights(Xc)
    meff = w.sum()
    print(f"  Meff = {meff:.1f}, Meff/L = {meff/L:.1f}")

    Q = len(STATES)
    X = torch.zeros(len(Xc), L, Q)
    X.scatter_(2, torch.from_numpy(Xc.astype(np.int64)).unsqueeze(-1), 1.0)
    X = X.view(len(Xc), -1)
    wt_idx = torch.tensor([[S2I[NDM1[p - 1]] for p in pos]])
    wt = torch.zeros(1, L, Q)
    wt.scatter_(2, wt_idx.unsqueeze(-1), 1.0)
    wt = wt.view(1, -1)

    model = VAE(L, Q)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3)
    p = torch.from_numpy(w / w.sum()).float()
    print(f"training VAE ({sum(x.numel() for x in model.parameters())/1e6:.1f}M "
          f"params) for {a.steps} steps ...", flush=True)
    t0 = time.time()
    model.train()
    for step in range(a.steps):
        idx = torch.multinomial(p, a.batch, replacement=True)
        loss = -model.elbo(X[idx]).mean()
        opt.zero_grad()
        loss.backward()
        opt.step()
        if step % 1000 == 0:
            el = time.time() - t0
            print(f"  step {step:5d}  -ELBO {loss.item():8.2f}  {el:.0f}s "
                  f"elapsed, ~{el/max(step,1)*(a.steps-step):.0f}s left",
                  flush=True)

    model.eval()
    print("\nscoring variants ...", flush=True)
    torch.manual_seed(a.seed + 1)
    with torch.no_grad():
        base = model.elbo(wt, n_samples=a.samples).item()
        rows, batch, meta = [], [], []
        for j, p1 in enumerate(pos):
            w0 = NDM1[p1 - 1]
            for mu_ in AAS:
                if mu_ == w0:
                    continue
                v = wt.view(1, L, Q).clone()
                v[0, j, :] = 0.0
                v[0, j, S2I[mu_]] = 1.0
                batch.append(v.view(-1))
                meta.append((p1, w0, mu_))
        B = 512
        vals = []
        for i in range(0, len(batch), B):
            vals.extend(model.elbo(torch.stack(batch[i:i + B]),
                                   n_samples=a.samples).tolist())
        rows = [{"pos": p1, "wt": w0, "mut": mu_, "eve_style_vae": v - base}
                for (p1, w0, mu_), v in zip(meta, vals)]

    df = pd.DataFrame(rows)
    os.makedirs("results/msa", exist_ok=True)
    df.to_csv("results/msa/eve_vae_subs.csv", index=False)
    json.dump({"meff": float(meff), "L": L, "steps": a.steps,
               "samples": a.samples, "seconds": time.time() - t0,
               "alignment": "Chen MOESM9"},
              open("results/msa/eve_vae_meta.json", "w"), indent=2)
    print(f"wrote results/msa/eve_vae_subs.csv: {len(df)} substitutions "
          f"at {df.pos.nunique()} positions")


if __name__ == "__main__":
    main()
