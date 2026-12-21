"""Profile and DCA models on the curated B1 metallo-beta-lactamase alignment
published with Chen et al. 2024 (supplementary MOESM9), mapped onto NDM-1
positions via their MOESM5 position table. Also exports their published
context-dependent entropy (CDE) as a position-level predictor.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1  # noqa: E402
from msa_models import PSEUDO, Q, one_hot, seq_weights  # noqa: E402

AA2I = {a: i + 1 for i, a in enumerate(AAS)}


def read_fasta(p):
    seqs, n = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            n = line[1:]
            seqs[n] = []
        elif n:
            seqs[n].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def fit_dca(msa, ref):
    n, L = msa.shape
    w = seq_weights(msa)
    meff = w.sum()
    wn = w / w.sum()
    X = one_hot(msa)
    f1 = (wn[:, None] * X).sum(axis=0).reshape(L, Q)
    f1_pc = (1 - PSEUDO) * f1 + PSEUDO / Q
    f2 = (X * wn[:, None]).T @ X
    f2_pc = (1 - PSEUDO) * f2 + PSEUDO / (Q * Q)
    for i in range(L):
        s = slice(i * Q, (i + 1) * Q)
        f2_pc[s, s] = np.diag(f1_pc[i])
    keep = np.array([i * Q + a for i in range(L) for a in range(1, Q)])
    C = f2_pc[np.ix_(keep, keep)] - np.outer(
        f1_pc.reshape(-1)[keep], f1_pc.reshape(-1)[keep]
    )
    J = -np.linalg.inv(C)
    Jf = np.zeros((L, Q, L, Q))
    for i in range(L):
        for j in range(L):
            Jf[i, 1:, j, 1:] = J[
                np.ix_(range(i * (Q - 1), (i + 1) * (Q - 1)),
                       range(j * (Q - 1), (j + 1) * (Q - 1)))
            ]
        Jf[i, :, i, :] = 0.0
    h = np.log(f1_pc / f1_pc[:, [0]]) - np.einsum("iajb,jb->ia", Jf, f1_pc)
    bg = ref.astype(int)
    Jbg = Jf[:, :, np.arange(L), bg].sum(axis=2) - Jf[np.arange(L), :, np.arange(L), bg]
    return f1_pc, h, Jbg, meff


def main():
    aln = read_fasta("data/raw/chen/MOESM9.txt")
    names = list(aln)
    L = len(aln[names[0]])
    msa = np.zeros((len(names), L), dtype=np.uint8)
    for i, k in enumerate(names):
        msa[i] = [AA2I.get(c.upper(), 0) for c in aln[k]]
    print(f"Chen B1 alignment: {msa.shape}")

    tab = pd.read_csv("data/proc/chen_dca.csv", low_memory=False)
    m = tab[["pos_model", "pos_ndm", "NDM1"]].dropna(subset=["pos_ndm"])
    model2ndm = {int(r.pos_model): int(r.pos_ndm) for _, r in m.iterrows()}
    print(f"mapped model positions: {len(model2ndm)}, "
          f"NDM-1 range {min(model2ndm.values())}..{max(model2ndm.values())}")

    ref = np.zeros(L, dtype=np.uint8)
    for mp, np_ in model2ndm.items():
        ref[mp - 1] = AA2I[NDM1[np_ - 1]]
    cover = (ref > 0)
    print(f"reference covers {cover.sum()}/{L} alignment columns")

    print("fitting DCA on the curated alignment ...", flush=True)
    f1_pc, h, Jbg, meff = fit_dca(msa, ref)
    print(f"  Meff = {meff:.1f}, Meff/L = {meff/L:.1f}")

    rows = []
    for mp, np_ in sorted(model2ndm.items()):
        col = mp - 1
        wt = NDM1[np_ - 1]
        a = AA2I[wt]
        for mut in AAS:
            if mut == wt:
                continue
            b = AA2I[mut]
            rows.append(
                {
                    "pos": np_,
                    "wt": wt,
                    "mut": mut,
                    "chen_profile": float(np.log(f1_pc[col, b]) - np.log(f1_pc[col, a])),
                    "chen_dca": float((h[col, b] - h[col, a]) + (Jbg[col, b] - Jbg[col, a])),
                }
            )
    sub = pd.DataFrame(rows)
    os.makedirs("results/chen", exist_ok=True)
    sub.to_csv("results/chen/chen_msa_subs.csv", index=False)

    cde = pd.DataFrame(
        {
            "pos": [model2ndm[int(r.pos_model)] for _, r in m.iterrows()],
            "chen_cde": m["NDM1"].astype(float).to_numpy(),
        }
    )
    cde.to_csv("results/chen/chen_cde_pos.csv", index=False)
    json.dump({"meff": float(meff), "n_seqs": int(msa.shape[0]), "L": int(L)},
              open("results/chen/chen_msa_stats.json", "w"))
    print(f"wrote {len(sub)} substitution scores and {len(cde)} CDE positions")


if __name__ == "__main__":
    main()
