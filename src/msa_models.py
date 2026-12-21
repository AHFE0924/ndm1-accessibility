"""Evolutionary models on the NDM-1 homolog MSA.

  profile  : independent-site log-odds, log f_i(mut) - log f_i(wt)
  mfDCA    : mean-field Direct Coupling Analysis statistical energy,
             -dE = (h_i(b)-h_i(a)) + sum_j (J_ij(b,x_j) - J_ij(a,x_j))
  entropy  : per-position Shannon entropy of the reweighted column
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1  # noqa: E402

Q = 21  # 20 amino acids + gap (state 0)
THETA = 0.2  # reweighting: sequences >80% identical share weight
PSEUDO = 0.5  # pseudocount fraction for DCA


def seq_weights(msa, theta=THETA):
    """w_s = 1 / #{t : hamming_identity(s,t) >= 1-theta}, computed blockwise."""
    n, L = msa.shape
    counts = np.ones(n, dtype=np.float64)
    block = 512
    cutoff = (1.0 - theta) * L
    for a in range(0, n, block):
        A = msa[a : a + block].astype(np.int16)
        for b in range(a, n, block):
            B = msa[b : b + block].astype(np.int16)
            same = (A[:, None, :] == B[None, :, :]).sum(axis=2)
            hit = same >= cutoff
            if a == b:
                counts[a : a + len(A)] += hit.sum(axis=1) - 1
            else:
                counts[a : a + len(A)] += hit.sum(axis=1)
                counts[b : b + len(B)] += hit.sum(axis=0)
    return 1.0 / counts


def one_hot(msa):
    n, L = msa.shape
    X = np.zeros((n, L * Q), dtype=np.float64)
    idx = msa.astype(np.int64) + np.arange(L)[None, :] * Q
    X[np.arange(n)[:, None], idx] = 1.0
    return X


def main():
    msa = np.load("data/proc/msa.npy")
    ref = np.load("data/proc/msa_ref.npy")
    meta = json.load(open("data/proc/msa_meta.json"))
    ndmpos = meta["ndm_positions"]
    n, L = msa.shape
    print(f"MSA {n} x {L}, NDM-1 positions {ndmpos[0]}..{ndmpos[-1]}")

    print("computing sequence weights ...", flush=True)
    w = seq_weights(msa)
    meff = w.sum()
    print(f"  Meff = {meff:.1f} (raw N = {n}, Meff/L = {meff/L:.1f})")

    # ---- single-site frequencies -------------------------------------------
    X = one_hot(msa)
    wn = w / w.sum()
    f1 = (wn[:, None] * X).sum(axis=0).reshape(L, Q)
    f1_pc = (1 - PSEUDO) * f1 + PSEUDO / Q

    ent = np.array([-(p[p > 0] * np.log(p[p > 0])).sum() for p in f1_pc])

    # ---- mean-field DCA -----------------------------------------------------
    print("computing pair frequencies ...", flush=True)
    f2 = (X * wn[:, None]).T @ X
    f2_pc = (1 - PSEUDO) * f2 + PSEUDO / (Q * Q)
    # restore single-site consistency on the diagonal blocks
    for i in range(L):
        s = slice(i * Q, (i + 1) * Q)
        f2_pc[s, s] = np.diag(f1_pc[i])

    keep = np.array([i * Q + a for i in range(L) for a in range(1, Q)])  # drop gap state
    C = f2_pc[np.ix_(keep, keep)] - np.outer(
        f1_pc.reshape(-1)[keep], f1_pc.reshape(-1)[keep]
    )
    print(f"  inverting {C.shape[0]}x{C.shape[0]} covariance ...", flush=True)
    J = -np.linalg.inv(C)
    Jf = np.zeros((L, Q, L, Q))
    kk = keep.reshape(L, Q - 1)
    for i in range(L):
        for j in range(L):
            Jf[i, 1:, j, 1:] = J[np.ix_(range(i * (Q - 1), (i + 1) * (Q - 1)),
                                        range(j * (Q - 1), (j + 1) * (Q - 1)))]
    for i in range(L):
        Jf[i, :, i, :] = 0.0

    # mean-field fields, gauge: state 0 (gap) as reference
    h = np.log(f1_pc / f1_pc[:, [0]])
    h -= np.einsum("iajb,jb->ia", Jf, f1_pc)
    print("  fields and couplings ready", flush=True)

    # coupling of every (position, state) to the NDM-1 background, vectorised
    bg = ref.astype(int)
    Jbg = Jf[:, :, np.arange(L), bg].sum(axis=2)  # (L, Q)
    Jself = Jf[np.arange(L), :, np.arange(L), bg]  # (L, Q), zero by construction
    Jbg = Jbg - Jself

    # ---- score every substitution in the modelled region --------------------
    rows = []
    for col, p1 in enumerate(ndmpos):
        wt = NDM1[p1 - 1]
        a = AAS.index(wt) + 1
        assert ref[col] == a
        for mut in AAS:
            if mut == wt:
                continue
            b = AAS.index(mut) + 1
            dh = h[col, b] - h[col, a]
            dJ = Jbg[col, b] - Jbg[col, a]
            rows.append(
                {
                    "pos": p1,
                    "wt": wt,
                    "mut": mut,
                    "profile": np.log(f1_pc[col, b]) - np.log(f1_pc[col, a]),
                    "dca": dh + dJ,
                }
            )
    sub = pd.DataFrame(rows)
    os.makedirs("results/msa", exist_ok=True)
    sub.to_csv("results/msa/msa_subs.csv", index=False)
    pd.DataFrame(
        {"pos": ndmpos, "wt": [NDM1[p - 1] for p in ndmpos], "msa_entropy": ent,
         "msa_gapfreq": f1[:, 0]}
    ).to_csv("results/msa/msa_pos.csv", index=False)
    with open("results/msa/msa_stats.json", "w") as fh:
        json.dump({"n_seqs": int(n), "meff": float(meff), "L": int(L),
                   "pos_min": int(ndmpos[0]), "pos_max": int(ndmpos[-1])}, fh)
    print(f"wrote {len(sub)} substitution scores -> results/msa/msa_subs.csv")


if __name__ == "__main__":
    main()
