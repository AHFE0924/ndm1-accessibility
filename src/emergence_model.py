"""Predict which NDM-1 substitutions are observed in clinical variants.

This is the study's actual deliverable: a validated ranking model, not an
association test. Two variants are built.

  oracle     - includes the measured DMS fitness as a feature. Tells us how
               much of clinical emergence measured fitness explains. Only
               applicable to proteins that already have a DMS.
  deployable - only features computable from sequence and structure, with no
               DMS. This is the one that transfers to another enzyme.

Evaluation is 10-fold cross-validation GROUPED BY POSITION: substitutions at a
position are never split across train and test, so the model cannot memorise
"position 154 is a hotspot" and score itself on M154L. Because positives are
~1.8% of the data, average precision is the headline metric, not AUROC.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(__file__))

HEADLINE = "0.25_MEM_score"
KEY = ["pos", "wt", "mut"]
SEED = 0


def build():
    d = pd.read_csv("results/final/merged_all.csv")
    acc = pd.read_csv("results/final/accessibility.csv")
    cat = pd.read_csv("data/proc/ndm_variant_catalog.csv")
    base = pd.read_csv("results/baselines/baseline_subs.csv")

    clin = {}
    for _, r in cat.iterrows():
        if pd.isna(r.mutations):
            continue
        for s in str(r.mutations).split(";"):
            s = s.strip()
            if s and s[0].isalpha() and s[-1].isalpha() and s[1:-1].isdigit():
                clin[s] = clin.get(s, 0) + 1

    d = d.merge(acc[KEY + ["min_nt", "accessible_1nt"]], on=KEY, how="left")
    extra = [c for c in ["blosum62", "d_hydropathy", "d_volume", "d_charge",
                         "to_proline", "from_glycine"] if c in base.columns]
    d = d.merge(base[KEY + extra], on=KEY, how="left", suffixes=("", "_b"))
    d["sub"] = [f"{w}{p}{m}" for w, p, m in zip(d.wt, d.pos, d.mut)]
    d["y"] = d["sub"].isin(clin).astype(int)
    d["n_variants"] = d["sub"].map(clin).fillna(0).astype(int)

    # position-level context, computed from predictors (not from labels)
    for src, nm in [("baseline/neg_wcn", "pos_burial"),
                    ("esm2_t33_650M/masked", "pos_esm_mean")]:
        if src in d.columns:
            d[nm] = d.pos.map(d.groupby("pos")[src].mean())
    return d


DEPLOYABLE = ["esm2_t33_650M/masked", "esm2_t33_650M/wtmarg",
              "msa/chen_cde(published)", "msa/chen_dca",
              "baseline/neg_wcn", "baseline/rsa", "baseline/dist_zn",
              "struct/mpnn-v_48_020_conditional",
              "blosum62", "d_hydropathy", "d_volume", "d_charge",
              "min_nt", "pos_burial", "pos_esm_mean"]
ORACLE_EXTRA = [HEADLINE, "256.0_AMP_score", "16.0_CTX_score"]


def evaluate(d, feats, name, out):
    sub = d.dropna(subset=[f for f in feats if f in d.columns]).copy()
    feats = [f for f in feats if f in sub.columns]
    X, y, g = sub[feats].values, sub.y.values, sub.pos.values
    cv = GroupKFold(10)
    res = {}
    for mdl_name, mdl in [
        ("logistic", make_pipeline(StandardScaler(),
                                   LogisticRegression(max_iter=4000,
                                                      class_weight="balanced"))),
        ("gbm", HistGradientBoostingClassifier(max_iter=300, random_state=SEED,
                                               class_weight="balanced"))]:
        p = cross_val_predict(mdl, X, y, cv=cv, groups=g, method="predict_proba")[:, 1]
        ap = average_precision_score(y, p)
        auc = roc_auc_score(y, p)
        # enrichment in the top-ranked 100 and 250 candidates
        o = np.argsort(-p)
        enr = {f"recall@{k}": float(y[o[:k]].sum() / y.sum()) for k in (50, 100, 250)}
        enr.update({f"precision@{k}": float(y[o[:k]].mean()) for k in (50, 100, 250)})
        res[mdl_name] = {"average_precision": float(ap), "roc_auc": float(auc),
                         "baseline_rate": float(y.mean()), **enr}
        sub[f"p_{mdl_name}"] = p
        print(f"  {name:11s} {mdl_name:9s}  AP {ap:.3f} "
              f"(chance {y.mean():.4f}, {ap/y.mean():.1f}x)   AUROC {auc:.3f}   "
              f"recall@100 {enr['recall@100']:.2f}")
    res["n"] = int(len(sub))
    res["n_positive"] = int(y.sum())
    res["features"] = feats
    out[name] = res
    return sub


def main():
    d = build()
    print(f"{len(d)} substitutions, {int(d.y.sum())} observed in clinical variants "
          f"({100*d.y.mean():.2f}%)\n")
    out = {}

    print("single-feature baselines (average precision):")
    sub0 = d.dropna(subset=[HEADLINE, "min_nt"])
    for f, lab in [(HEADLINE, "measured fitness"), ("min_nt", "codon distance"),
                   ("blosum62", "BLOSUM62"),
                   ("esm2_t33_650M/masked", "ESM-2 650M")]:
        if f not in sub0.columns:
            continue
        s = sub0[f].values
        s = -s if f == "min_nt" else s
        ok = ~np.isnan(s)
        ap = average_precision_score(sub0.y.values[ok], s[ok])
        print(f"  {lab:18s} AP {ap:.3f}  ({ap/sub0.y.mean():.1f}x chance)")
        out.setdefault("single", {})[lab] = float(ap)

    print("\ncross-validated models (10-fold, grouped by position):")
    dep = evaluate(d, DEPLOYABLE, "deployable", out)
    evaluate(d, DEPLOYABLE + ORACLE_EXTRA, "oracle", out)
    evaluate(d, [f for f in DEPLOYABLE if f != "min_nt"], "no-accessibility", out)

    # which features carry the signal
    feats = [f for f in DEPLOYABLE if f in dep.columns]
    m = HistGradientBoostingClassifier(max_iter=300, random_state=SEED,
                                       class_weight="balanced").fit(
        dep[feats].values, dep.y.values)
    pi = permutation_importance(m, dep[feats].values, dep.y.values,
                                scoring="average_precision", n_repeats=8,
                                random_state=SEED)
    imp = sorted(zip(feats, pi.importances_mean), key=lambda t: -t[1])
    print("\npermutation importance (deployable model, drop in AP):")
    for f, v in imp[:10]:
        print(f"  {f:34s} {v:+.4f}")
    out["importance"] = {f: float(v) for f, v in imp}

    # the watchlist: top-ranked substitutions NOT yet seen clinically
    dep = dep.sort_values("p_gbm", ascending=False)
    watch = dep[dep.y == 0].head(30)[
        ["sub", "pos", "wt", "mut", "p_gbm", "min_nt", HEADLINE]]
    watch.to_csv("results/final/watchlist.csv", index=False)
    print("\ntop 15 substitutions not yet observed clinically:")
    print(watch.head(15).to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    os.makedirs("results/final", exist_ok=True)
    dep.to_csv("results/final/emergence_predictions.csv", index=False)
    json.dump(out, open("results/final/emergence_model.json", "w"), indent=2)
    print("\nwrote results/final/emergence_model.json, watchlist.csv")


if __name__ == "__main__":
    main()
