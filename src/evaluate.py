"""Benchmark every predictor against the Chen et al. 2024 NDM-1 deep mutational
scan, and test whether measured mutational tolerance explains which substitutions
actually appear in clinical NDM variants.

Ground truth: Chen JZ et al., Nat Commun 15:8441 (2024), doi 10.1038/s41467-024-52614-w
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import RidgeCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold

sys.path.insert(0, os.path.dirname(__file__))
from common import NDM1, known_mutations, known_positions_1idx  # noqa: E402

CONDS = [
    "32.0_AMP_score", "256.0_AMP_score", "512.0_AMP_score",
    "2.0_CTX_score", "16.0_CTX_score", "32.0_CTX_score",
    "0.0625_MEM_score", "0.25_MEM_score", "0.5_MEM_score",
]
HEADLINE = "0.25_MEM_score"
KEY = ["pos", "wt", "mut"]
RNG = np.random.default_rng(0)


def load_dms():
    d = pd.read_csv("data/proc/chen_ndm_fitness.csv")
    d = d[(d.identity == "var") & (d.mut != "*") & (d.pos <= 270)].copy()
    for c in CONDS:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[["mut", "pos", "wt"] + CONDS]
    assert all(NDM1[p - 1] == w for p, w in zip(d.pos, d.wt))
    return d.groupby(KEY, as_index=False)[CONDS].mean()


def load_predictors():
    p = {}
    for f in sorted(glob.glob("results/esm/*_subs.csv")):
        tag = os.path.basename(f).replace("_subs.csv", "")
        tag = tag.replace("_UR50D", "").replace("_UR90S_1", "")
        d = pd.read_csv(f)
        if "msa_transformer" in d.columns:      # single-score file
            p["msa/msa_transformer"] = d.rename(
                columns={"msa_transformer": "score"})[KEY + ["score"]]
            continue
        p[f"{tag}/masked"] = d.rename(columns={"masked_marginal": "score"})[KEY + ["score"]]
        p[f"{tag}/wtmarg"] = d.rename(columns={"wt_marginal": "score"})[KEY + ["score"]]
    for f, cols in [
        ("results/msa/msa_subs.csv", ["profile", "dca"]),
        ("results/chen/chen_msa_subs.csv", ["chen_profile", "chen_dca"]),
        ("results/msa/eve_vae_subs.csv", ["eve_style_vae"]),
    ]:
        if os.path.exists(f):
            d = pd.read_csv(f)
            for c in cols:
                p[f"msa/{c}"] = d.rename(columns={c: "score"})[KEY + ["score"]]
    if os.path.exists("results/mpnn/mpnn_subs.csv"):
        d = pd.read_csv("results/mpnn/mpnn_subs.csv")
        for c in [c for c in d.columns if c.startswith("mpnn_")]:
            p[f"struct/{c.replace('mpnn_','mpnn-')}"] = d.rename(columns={c: "score"})[
                KEY + ["score"]
            ]
    if os.path.exists("results/baselines/baseline_subs.csv"):
        d = pd.read_csv("results/baselines/baseline_subs.csv")
        for c in [c for c in d.columns if c not in KEY]:
            p[f"baseline/{c}"] = d.rename(columns={c: "score"})[KEY + ["score"]]
    if os.path.exists("results/chen/chen_cde_pos.csv"):
        cde = pd.read_csv("results/chen/chen_cde_pos.csv")
        base = pd.read_csv("results/baselines/baseline_subs.csv")[KEY]
        p["msa/chen_cde(published)"] = base.merge(cde, on="pos").rename(
            columns={"chen_cde": "score"}
        )[KEY + ["score"]]
    if os.path.exists("results/ndmgnn/ndmgnn_scores.csv"):
        n = pd.read_csv("results/ndmgnn/ndmgnn_scores.csv")
        base = pd.read_csv("results/baselines/baseline_subs.csv")[KEY]
        for c in ["ndmgnn_combined", "esm_var_norm", "propagated"]:
            p[f"NDMGNN/{c}"] = base.merge(n[["pos", c]], on="pos").rename(
                columns={c: "score"}
            )[KEY + ["score"]]
    return p


def boot_spearman(x, y, n=1000):
    rs = []
    idx = np.arange(len(x))
    for _ in range(n):
        s = RNG.choice(idx, len(idx), replace=True)
        if len(np.unique(y[s])) < 3:
            continue
        rs.append(spearmanr(x[s], y[s]).correlation)
    return np.percentile(rs, [2.5, 97.5]) if rs else (np.nan, np.nan)


def main():
    dms = load_dms()
    preds = load_predictors()
    print(f"DMS: {len(dms)} substitutions, {dms.pos.nunique()} positions")
    print(f"predictors: {len(preds)}\n")

    wide = dms.copy()
    for name, p in preds.items():
        wide = wide.merge(p.rename(columns={"score": name}), on=KEY, how="left")
    wide.to_csv("results/final/merged_all.csv", index=False)

    names = list(preds)
    common = wide.dropna(subset=names + [HEADLINE])
    print(f"common subset where every predictor is defined: {len(common)} substitutions "
          f"at {common.pos.nunique()} positions\n")

    rows = []
    for name in names:
        m = wide.dropna(subset=[name, HEADLINE])
        r = {"predictor": name, "n": len(m)}
        for c in CONDS:
            mm = m.dropna(subset=[c])
            r[c] = spearmanr(mm[name], mm[c]).correlation if len(mm) > 50 else np.nan
        r["mean_abs"] = np.nanmean([abs(r[c]) for c in CONDS])
        lo, hi = boot_spearman(m[name].to_numpy(), m[HEADLINE].to_numpy(), 400)
        r["ci_lo"], r["ci_hi"] = lo, hi
        cm = common
        r["common_rho"] = spearmanr(cm[name], cm[HEADLINE]).correlation
        rows.append(r)
    bench = pd.DataFrame(rows).sort_values("common_rho", ascending=False)
    os.makedirs("results/final", exist_ok=True)
    bench.to_csv("results/final/benchmark_substitution.csv", index=False)

    print("=" * 100)
    print("SUBSTITUTION-LEVEL BENCHMARK  (Spearman rho vs measured meropenem fitness)")
    print("=" * 100)
    print(f"{'predictor':32s} {'n':>5s} {'rho':>7s} {'95% CI':>16s} "
          f"{'common':>7s} {'AMP256':>7s} {'CTX16':>7s}")
    for _, r in bench.iterrows():
        print(f"{r.predictor:32s} {int(r.n):5d} {r[HEADLINE]:7.3f} "
              f"[{r.ci_lo:6.3f},{r.ci_hi:6.3f}] {r.common_rho:7.3f} "
              f"{r['256.0_AMP_score']:7.3f} {r['16.0_CTX_score']:7.3f}")

    # ---------------- supervised, positions held out ------------------------
    print("\n" + "=" * 100)
    print("SUPERVISED MODEL (features = all predictors; 10-fold CV grouped BY POSITION)")
    print("=" * 100)
    feat = [n for n in names if not n.startswith("NDMGNN/")]
    X = common[feat].to_numpy()
    y = common[HEADLINE].to_numpy()
    g = common["pos"].to_numpy()
    for label, mk in [("ridge", lambda: RidgeCV(alphas=np.logspace(-3, 3, 13))),
                      ("gradient boosting", lambda: HistGradientBoostingRegressor(
                          max_iter=400, learning_rate=0.06, max_depth=6, random_state=0))]:
        oof = np.zeros(len(y))
        for tr, te in GroupKFold(n_splits=10).split(X, y, groups=g):
            mdl = mk()
            mdl.fit(X[tr], y[tr])
            oof[te] = mdl.predict(X[te])
        rho = spearmanr(oof, y).correlation
        lo, hi = boot_spearman(oof, y, 400)
        print(f"  {label:20s} out-of-fold Spearman {rho:.3f}  95% CI [{lo:.3f}, {hi:.3f}]")
        common_out = common[KEY].copy()
        common_out[f"oof_{label.replace(' ','_')}"] = oof
        common_out.to_csv(f"results/final/oof_{label.replace(' ','_')}.csv", index=False)
    best_single = bench.iloc[0]
    print(f"  best single predictor: {best_single.predictor} rho {best_single.common_rho:.3f}")

    # ---------------- position-level tolerance ------------------------------
    tol = dms.groupby("pos")[CONDS].mean().reset_index()
    known_pos = known_positions_1idx()
    tol["is_clinical"] = tol.pos.isin(known_pos)
    tol.to_csv("results/final/position_tolerance.csv", index=False)

    print("\n" + "=" * 100)
    print("ARE CLINICALLY MUTATED POSITIONS UNUSUALLY TOLERANT?")
    print("=" * 100)
    mw_p = {}
    for c, lbl in [(HEADLINE, "meropenem 0.25"), ("256.0_AMP_score", "ampicillin 256")]:
        a = tol[tol.is_clinical][c].dropna()
        b = tol[~tol.is_clinical][c].dropna()
        u, pv = mannwhitneyu(a, b)
        mw_p[c] = float(pv)
        auc = roc_auc_score(tol.is_clinical.astype(int), tol[c].fillna(tol[c].mean()))
        print(f"  {lbl:16s} clinical {a.mean():+.3f} (n={len(a)})  vs  others "
              f"{b.mean():+.3f} (n={len(b)})   U={u:.0f} p={pv:.3f}   AUC={auc:.3f}")
    auc_tol = roc_auc_score(
        tol.is_clinical.astype(int), tol[HEADLINE].fillna(tol[HEADLINE].mean())
    )

    # ---------------- the clinical substitutions themselves -----------------
    print("\n" + "=" * 100)
    print("MEASURED FITNESS OF THE CLINICAL NDM SUBSTITUTIONS")
    print("=" * 100)
    allv = dms[HEADLINE].dropna()
    alla = dms["256.0_AMP_score"].dropna()
    recs = []
    for mut in known_mutations():
        p1, nw = int(mut[1:-1]), mut[-1]
        r = dms[(dms.pos == p1) & (dms.mut == nw)]
        if not len(r):
            continue
        v, va = float(r[HEADLINE].iloc[0]), float(r["256.0_AMP_score"].iloc[0])
        recs.append({"mut": mut, "MEM_0.25": v, "MEM_pctile": (allv < v).mean() * 100,
                     "AMP_256": va, "AMP_pctile": (alla < va).mean() * 100})
    cl = pd.DataFrame(recs)
    cl.to_csv("results/final/clinical_substitutions.csv", index=False)
    print(cl.round(2).to_string(index=False))
    print(f"\n  median meropenem percentile: {cl.MEM_pctile.median():.1f} "
          f"| median ampicillin percentile: {cl.AMP_pctile.median():.1f}")

    # ---------------- recovering clinical positions -------------------------
    print("\n" + "=" * 100)
    print("RECOVERING CLINICAL POSITIONS (the original paper's task)")
    print("=" * 100)
    prows = [{"predictor": "MEASURED DMS tolerance (meropenem)", "AUC": auc_tol,
              "coverage": int(tol[HEADLINE].notna().sum())}]
    for name in names:
        s = wide.dropna(subset=[name]).groupby("pos")[name].mean()
        full = pd.Series(index=np.arange(1, 271), dtype=float)
        full.loc[s.index] = s.values
        cov = int(full.notna().sum())
        if cov < 180:
            continue
        y2 = np.array([1 if i in known_pos else 0 for i in full.index])
        prows.append({"predictor": name,
                      "AUC": roc_auc_score(y2, full.fillna(full.mean()).to_numpy()),
                      "coverage": cov})
    pr = pd.DataFrame(prows).sort_values("AUC", ascending=False)
    pr.to_csv("results/final/benchmark_clinical.csv", index=False)
    print(pr.round(3).to_string(index=False))

    json.dump(
        {"headline": HEADLINE, "n_dms": int(len(dms)), "n_common": int(len(common)),
         "n_predictors": len(preds), "auc_measured_tolerance": float(auc_tol),
         "best_predictor": str(bench.iloc[0].predictor),
         "best_rho": float(bench.iloc[0].common_rho),
         "mw_p": mw_p[HEADLINE], "mw_p_amp": mw_p["256.0_AMP_score"],
         "n_clinical_positions": int(tol.is_clinical.sum())},
        open("results/final/summary.json", "w"), indent=2)
    print("\nwrote results/final/*")


if __name__ == "__main__":
    main()
