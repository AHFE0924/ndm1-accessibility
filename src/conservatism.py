"""Are clinical NDM substitutions chemically conservative, and is conservatism
tied to how constrained the position is?

This is the mechanism behind the position-vs-substitution result in
clinical_expanded.py: clinical evolution does not pick tolerant positions, it
picks the conservative substitution a constrained position will accept.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

H = "0.25_MEM_score"
KEY = ["pos", "wt", "mut"]


def main():
    w = pd.read_csv("results/final/clinical_full_merged.csv")
    b = pd.read_csv("results/baselines/baseline_subs.csv")
    t = pd.read_csv("results/final/position_tolerance_full.csv")
    d = (w.merge(b[KEY + ["blosum62", "d_hydropathy", "d_volume"]], on=KEY)
          .merge(t[["pos", "tolerance"]], on="pos")
          .dropna(subset=[H, "tolerance"]))
    d["pos_pct"] = d.tolerance.rank(pct=True) * 100
    out = {}

    print("=" * 78)
    print("Are clinical substitutions chemically conservative?")
    print("=" * 78)
    for col, lab in [("blosum62", "BLOSUM62"),
                     ("d_hydropathy", "-|delta hydropathy|"),
                     ("d_volume", "-|delta volume|")]:
        a, o = d[d.is_clinical][col], d[~d.is_clinical][col]
        u, p = mannwhitneyu(a, o)
        out[col] = {"clinical": float(a.mean()), "other": float(o.mean()),
                    "p": float(p)}
        print(f"  {lab:22s} clinical {a.mean():+8.3f}   other {o.mean():+8.3f}"
              f"   p = {p:.2e}")

    print("\n" + "=" * 78)
    print("Split by how tolerant the position is")
    print("=" * 78)
    for nm, sub in [("intolerant positions (bottom half)", d[d.pos_pct < 50]),
                    ("tolerant positions (top half)", d[d.pos_pct >= 50])]:
        a, o = sub[sub.is_clinical], sub[~sub.is_clinical]
        u, p = mannwhitneyu(a.blosum62, o.blosum62)
        pct = np.median([(d[H] < v).mean() * 100 for v in a[H]])
        out[nm] = {"n_clinical": int(len(a)), "blosum_clinical": float(a.blosum62.mean()),
                   "blosum_other": float(o.blosum62.mean()), "p": float(p),
                   "median_fitness_pctile": float(pct)}
        print(f"  {nm}")
        print(f"    n = {len(a):3d}   BLOSUM62 clinical {a.blosum62.mean():+.3f} "
              f"vs other {o.blosum62.mean():+.3f}   p = {p:.2e}")
        print(f"    median fitness percentile of those substitutions: {pct:.1f}")

    print("\n" + "=" * 78)
    print("Does conservatism scale with constraint?")
    print("=" * 78)
    cl = d[d.is_clinical]
    r = spearmanr(cl.pos_pct, cl.blosum62)
    out["constraint_vs_conservatism"] = {"rho": float(r.correlation),
                                         "p": float(r.pvalue), "n": int(len(cl))}
    print(f"  Spearman(position tolerance percentile, BLOSUM62) among the "
          f"{len(cl)} clinical substitutions:")
    print(f"    rho = {r.correlation:+.3f}, p = {r.pvalue:.4f}")
    print("  Negative: the more constrained the position, the more conservative")
    print("  the substitution that clinical evolution actually uses.")

    json.dump(out, open("results/final/conservatism.json", "w"), indent=2)
    print("\nwrote results/final/conservatism.json")


if __name__ == "__main__":
    main()
