"""Faithful reproduction of the original NDMGNN scoring pipeline, plus the
diagnostics that show its score is a function of the clinical mutation labels.

Pipeline (jupnb, _train_gnn):
  s0        = minmax(cross-variant ESM-2 embedding variance)
  s_{t+1}   = 0.6*s0 + 0.4 * D^-1(A+I) s_t , two iterations, renormalised
  combined  = 0.80 * propagated + 0.20 * biophysical propensity
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from baselines import ndmgnn_biophysics  # noqa: E402
from common import NDM1, known_positions_1idx, variant_sequences  # noqa: E402

L = 270
ALPHA = 0.6
ITERS = 2


def minmax(x):
    return (x - np.nanmin(x)) / (np.nanmax(x) - np.nanmin(x) + 1e-8)


def adjacency():
    """|i-j| <= 5 in sequence, or Cbeta-Cbeta < 8 A in 3SPU."""
    A = np.zeros((L, L))
    for i in range(L):
        for j in range(max(0, i - 5), min(L, i + 6)):
            if i != j:
                A[i, j] = 1.0
    con = json.load(open("results/struct/contacts.json"))
    for a, b in con["edges"]:
        A[a - 1, b - 1] = A[b - 1, a - 1] = 1.0
    return A


def propagate(s0, A):
    An = A + np.eye(L)
    An = An / An.sum(axis=1, keepdims=True)
    s = s0.copy()
    for _ in range(ITERS):
        s = ALPHA * s0 + (1 - ALPHA) * (An @ s)
    return minmax(s)


def main():
    pos = pd.read_csv("results/esm/esm2_t33_650M_UR50D_pos.csv")
    assert "variant_emb_var" in pos.columns, "run esm_scores.py for the 650M model first"
    var = pos["variant_emb_var"].to_numpy()

    known = known_positions_1idx()
    kidx = np.array(known) - 1
    mask = np.zeros(L, bool)
    mask[kidx] = True

    print("=== cross-variant ESM-2 embedding variance ===")
    print(f"  at the {mask.sum()} clinically mutated positions : "
          f"mean {var[mask].mean():.4g}  min {var[mask].min():.4g}")
    print(f"  at the {(~mask).sum()} other positions           : "
          f"mean {var[~mask].mean():.4g}  max {var[~mask].max():.4g}")
    print(f"  ratio of means: {var[mask].mean()/var[~mask].mean():.1f}x")
    order = np.argsort(-var)
    top = [int(i + 1) for i in order[:12]]
    print(f"  top 12 positions by raw variance: {top}")
    print(f"  of which clinically mutated     : {[p for p in top if p in known]}")
    rank_of_known = {int(p): int(np.where(order == p - 1)[0][0]) + 1 for p in known}
    print(f"  rank of each clinical position  : {rank_of_known}")

    A = adjacency()
    s0 = minmax(var)
    prop = propagate(s0, A)
    bio = ndmgnn_biophysics()
    combined = 0.80 * prop + 0.20 * bio

    out = pd.DataFrame(
        {
            "pos": np.arange(1, L + 1),
            "wt": list(NDM1),
            "esm_var": var,
            "esm_var_norm": s0,
            "propagated": prop,
            "biophysics": bio,
            "ndmgnn_combined": combined,
            "is_clinical": mask,
        }
    )
    os.makedirs("results/ndmgnn", exist_ok=True)
    out.to_csv("results/ndmgnn/ndmgnn_scores.csv", index=False)

    # reproduce the headline numbers
    from sklearn.metrics import roc_auc_score

    y = mask.astype(int)
    auc_real = roc_auc_score(y, combined)
    print("\n=== reproduction of the published metrics ===")
    for nm, sc in [
        ("ESM variance only", s0),
        ("after graph propagation", prop),
        ("combined 80/20 (published score)", combined),
        ("biophysics only", bio),
    ]:
        auc = roc_auc_score(y, sc)
        t30 = set(np.argsort(-sc)[:30] + 1)
        rec = len(t30 & set(known))
        enr = (rec / 30) / (len(known) / L)
        print(f"  {nm:34s} AUC {auc:.3f}   known in top30 {rec}/{len(known)}   "
              f"enrichment {enr:.1f}x")

    # the decisive control: shuffle which positions are "clinical"
    rng = np.random.default_rng(0)
    print("\n=== control: invent a fake clinical mutation set ===")
    print("  (same pipeline, same code, mutations placed at random positions)")
    aucs = []
    for rep in range(20):
        fake = rng.choice(L, size=len(known), replace=False)
        fv = np.zeros(L)
        fv[fake] = 1.0  # a position only varies if it was mutated
        fp = propagate(minmax(fv), A)
        fc = 0.80 * fp + 0.20 * bio
        yy = np.zeros(L, int)
        yy[fake] = 1
        aucs.append(roc_auc_score(yy, fc))
    print(f"  AUC against the fake labels: {np.mean(aucs):.3f} "
          f"(sd {np.std(aucs):.3f}, n=20 draws)")
    print("  A pipeline with real predictive signal could not score a random label set.")

    json.dump(
        {
            "auc_real": float(auc_real),
            "auc_fake_mean": float(np.mean(aucs)),
            "auc_fake_sd": float(np.std(aucs)),
            "n_fake_draws": len(aucs),
            "auc_esm_var_only": float(roc_auc_score(y, s0)),
            "auc_propagated": float(roc_auc_score(y, prop)),
            "auc_biophysics": float(roc_auc_score(y, bio)),
            "var_ratio_known_vs_other": float(var[mask].mean() / var[~mask].mean()),
            "n_clinical_positions": int(mask.sum()),
        },
        open("results/ndmgnn/control.json", "w"), indent=2,
    )
    print(f"\nwrote results/ndmgnn/ndmgnn_scores.csv and control.json")


if __name__ == "__main__":
    main()
