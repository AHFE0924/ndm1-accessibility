"""Clinical-emergence analysis against the FULL NDM variant catalogue
(100 designations, 98 sequenced, 90 distinct substitutions at 68 positions),
rather than the 15 variants / 9 positions used in the original study.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(__file__))
from common import NDM1  # noqa: E402

HEADLINE = "0.25_MEM_score"
KEY = ["pos", "wt", "mut"]


def load_catalog():
    c = pd.read_csv("data/proc/ndm_variant_catalog.csv")
    rows = []
    for _, r in c.iterrows():
        if pd.isna(r.mutations):
            continue
        for s in str(r.mutations).split(";"):
            s = s.strip()
            if not s or not (s[0].isalpha() and s[-1].isalpha() and s[1:-1].isdigit()):
                continue
            rows.append({"variant": r.variant, "sub": s, "pos": int(s[1:-1]),
                         "wt": s[0], "mut": s[-1]})
    m = pd.DataFrame(rows)
    assert all(NDM1[p - 1] == w for p, w in zip(m.pos, m.wt))
    return m


def boot_auc(y, s, n=2000, rng=np.random.default_rng(0)):
    out = []
    idx = np.arange(len(y))
    for _ in range(n):
        b = rng.choice(idx, len(idx), replace=True)
        if len(np.unique(y[b])) < 2:
            continue
        out.append(roc_auc_score(y[b], s[b]))
    return np.percentile(out, [2.5, 97.5])


def main():
    cat = load_catalog()
    nvar = cat.variant.nunique()
    subs = cat.drop_duplicates("sub")
    pos_count = cat.groupby("pos").variant.nunique()
    clin_pos = set(pos_count.index)
    clin_sub = set(subs["sub"])
    print(f"catalogue: {nvar} variants, {len(clin_sub)} distinct substitutions, "
          f"{len(clin_pos)} distinct positions")

    wide = pd.read_csv("results/final/merged_all.csv")
    acc = pd.read_csv("results/final/accessibility.csv")
    wide = wide.merge(acc[KEY + ["min_nt", "accessible_1nt"]], on=KEY, how="left")
    wide["sub"] = [f"{w}{p}{m}" for w, p, m in zip(wide.wt, wide.pos, wide.mut)]
    wide["is_clinical"] = wide["sub"].isin(clin_sub)
    wide["pos_clinical"] = wide.pos.isin(clin_pos)
    print(f"of {len(clin_sub)} clinical substitutions, "
          f"{int(wide.is_clinical.sum())} have a DMS measurement")

    tol = wide.groupby("pos")[HEADLINE].mean().reset_index(name="tolerance")
    tol["is_clinical"] = tol.pos.isin(clin_pos)
    tol["n_variants"] = tol.pos.map(pos_count).fillna(0).astype(int)

    print("\n" + "=" * 94)
    print("POSITION LEVEL: 68 clinically mutated positions vs the rest")
    print("=" * 94)
    a = tol[tol.is_clinical].tolerance.dropna()
    b = tol[~tol.is_clinical].tolerance.dropna()
    u, pv = mannwhitneyu(a, b)
    y = tol.is_clinical.astype(int).to_numpy()
    s = tol.tolerance.fillna(tol.tolerance.mean()).to_numpy()
    auc = roc_auc_score(y, s)
    lo, hi = boot_auc(y, s)
    print(f"  clinical  (n={len(a):3d})  mean tolerance {a.mean():+.3f}")
    print(f"  other     (n={len(b):3d})  mean tolerance {b.mean():+.3f}")
    print(f"  Mann-Whitney U={u:.0f}  p={pv:.2e}")
    print(f"  AUC of measured tolerance = {auc:.3f}  95% CI [{lo:.3f}, {hi:.3f}]")
    print("  (with the 9 positions used in the original study this AUC was 0.568, p=0.49)")

    rho = spearmanr(tol.tolerance.fillna(tol.tolerance.mean()), tol.n_variants).correlation
    print(f"\n  Spearman(tolerance, number of variants carrying that position) = {rho:.3f}")
    rec = tol[tol.n_variants > 0].sort_values("n_variants", ascending=False).head(8)
    print("  most-reused positions:")
    for _, r in rec.iterrows():
        print(f"    pos {int(r.pos):3d}  in {r.n_variants:2d} variants   "
              f"tolerance {r.tolerance:+.2f}")

    print("\n" + "=" * 94)
    print("SUBSTITUTION LEVEL")
    print("=" * 94)
    meas = wide.dropna(subset=[HEADLINE])
    cs = meas[meas.is_clinical]
    print(f"  clinical substitutions    n={len(cs):3d}  median fitness {cs[HEADLINE].median():+.3f}")
    print(f"  all measured substitutions n={len(meas):3d}  median fitness "
          f"{meas[HEADLINE].median():+.3f}")
    pct = [(meas[HEADLINE] < v).mean() * 100 for v in cs[HEADLINE]]
    print(f"  median percentile of clinical substitutions: {np.median(pct):.1f}")
    u2, pv2 = mannwhitneyu(cs[HEADLINE], meas[~meas.is_clinical][HEADLINE])
    print(f"  Mann-Whitney vs the rest: p = {pv2:.2e}")
    ysub = meas.is_clinical.astype(int).to_numpy()
    aucs = roc_auc_score(ysub, meas[HEADLINE].to_numpy())
    lo2, hi2 = boot_auc(ysub, meas[HEADLINE].to_numpy())
    print(f"  AUC of measured fitness for clinical substitutions: {aucs:.3f} "
          f"95% CI [{lo2:.3f}, {hi2:.3f}]")

    n1 = int(meas[meas.is_clinical].accessible_1nt.sum())
    print(f"\n  single-nucleotide accessible: {n1}/{len(cs)} clinical substitutions "
          f"({100*n1/len(cs):.0f}%) vs {100*meas.accessible_1nt.mean():.0f}% of all")

    print("\n" + "=" * 94)
    print("CANDIDATE POOL, full catalogue")
    print("=" * 94)
    thr = meas[HEADLINE].quantile(0.75)
    meas = meas.assign(fit=meas[HEADLINE] >= thr)
    stages = [("all measured", meas),
              ("1-nt accessible", meas[meas.accessible_1nt]),
              ("1-nt accessible AND fit", meas[meas.accessible_1nt & meas.fit])]
    funnel = []
    for lbl, sel in stages:
        nc = int(sel.is_clinical.sum())
        funnel.append({"stage": lbl, "pool": len(sel), "clinical": nc})
        print(f"  {lbl:26s} pool {len(sel):5d}   clinical {nc:3d}   "
              f"1 in {len(sel)/max(nc,1):.0f}   ({100*nc/max(len(sel),1):.1f}%)")
    pool = meas[meas.accessible_1nt]
    ct = [[int((pool.fit & pool.is_clinical).sum()), int((pool.fit & ~pool.is_clinical).sum())],
          [int((~pool.fit & pool.is_clinical).sum()), int((~pool.fit & ~pool.is_clinical).sum())]]
    orr, pvf = fisher_exact(ct)
    print(f"\n  fitness enrichment among accessible substitutions: "
          f"OR {orr:.2f}, Fisher p = {pvf:.2e}")

    # ---- predictors, properly powered -------------------------------------
    print("\n" + "=" * 94)
    print("PREDICTING CLINICAL POSITIONS, 68 positives (honest predictors only)")
    print("=" * 94)
    skip = ("NDMGNN", "pos", "wt", "mut", "sub", "is_clinical", "pos_clinical",
            "min_nt", "accessible_1nt")
    conds = [c for c in wide.columns if c.endswith("_score")]
    names = [c for c in wide.columns if not c.startswith(skip) and c not in conds]
    rows = []
    for n in names:
        sp = wide.dropna(subset=[n]).groupby("pos")[n].mean()
        full = pd.Series(index=np.arange(1, 271), dtype=float)
        full.loc[sp.index] = sp.values
        if full.notna().sum() < 180:
            continue
        yy = np.array([1 if i in clin_pos else 0 for i in full.index])
        ss = full.fillna(full.mean()).to_numpy()
        rows.append({"predictor": n, "AUC": roc_auc_score(yy, ss)})
    rows.append({"predictor": "MEASURED DMS tolerance", "AUC": auc})
    pr = pd.DataFrame(rows).sort_values("AUC", ascending=False)
    print(pr.round(3).to_string(index=False))

    os.makedirs("results/final", exist_ok=True)
    tol.to_csv("results/final/position_tolerance_full.csv", index=False)
    pr.to_csv("results/final/benchmark_clinical_full.csv", index=False)
    wide[KEY + ["sub", "is_clinical", "accessible_1nt", HEADLINE]].to_csv(
        "results/final/clinical_full_merged.csv", index=False)
    json.dump({"n_variants": int(nvar), "n_clin_subs": len(clin_sub),
               "n_clin_pos": len(clin_pos), "auc_tolerance_pos": float(auc),
               "auc_ci": [float(lo), float(hi)], "mw_p_pos": float(pv),
               "auc_fitness_sub": float(aucs), "mw_p_sub": float(pv2),
               "median_pctile": float(np.median(pct)),
               "funnel": funnel, "fisher_or": float(orr), "fisher_p": float(pvf),
               "frac_1nt_clinical": float(n1 / len(cs)),
               "frac_1nt_all": float(meas.accessible_1nt.mean())},
              open("results/final/clinical_full_summary.json", "w"), indent=2)
    print("\nwrote results/final/*_full*")


if __name__ == "__main__":
    main()
