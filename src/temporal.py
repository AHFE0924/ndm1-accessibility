"""Prospective test: freeze at year Y, predict which substitutions appear later.

This is the only genuinely forward-looking validation available. Everything
else in the study is retrospective association. The design:

  - "known by Y"  : substitutions carried by an allele first collected <= Y
  - "emerged after Y" : substitutions whose earliest allele was collected > Y
  - the model is fitted using ONLY pre-Y positives, then asked to rank the
    substitutions not yet seen by Y. Post-Y substitutions are the held-out
    positives. No post-Y information enters training.

If the collection dates are too sparse or too clustered to support a split,
this script says so and refuses to produce a number rather than reporting a
weak one.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(__file__))
from emergence_model import DEPLOYABLE, build  # noqa: E402

DATES = "data/proc/ndm_collection_dates.csv"
MIN_TEST = 8          # fewest post-cutoff substitutions worth testing
MIN_TRAIN = 15        # fewest pre-cutoff positives worth fitting on


def parse_year(v):
    if pd.isna(v) or not str(v).strip():
        return np.nan
    s = str(v).strip()[:4]
    return float(s) if s.isdigit() else np.nan


def load_dates():
    if not os.path.exists(DATES):
        print(f"{DATES} not found - the collection-date agent has not "
              f"delivered yet. Nothing to do.")
        return None
    d = pd.read_csv(DATES)
    d["year"] = d.earliest_collection_date.map(parse_year)
    ev = d.evidence.fillna("").str.upper()
    d["is_real"] = ~ev.str.startswith("DEPOSIT ONLY") & d.year.notna()
    print(f"{len(d)} alleles; {int(d.is_real.sum())} with a real collection "
          f"date, {int(d.year.notna().sum() - d.is_real.sum())} deposit-only")
    if d.is_real.sum():
        yr = d[d.is_real].year
        print(f"  real-date range {int(yr.min())}-{int(yr.max())}, "
              f"median {int(yr.median())}")
        print("  per year:", dict(sorted(yr.value_counts().items())))
    return d


def sub_first_year(cat, dates):
    """Earliest real collection year for each substitution."""
    y = dict(zip(dates.variant, np.where(dates.is_real, dates.year, np.nan)))
    first = {}
    for _, r in cat.iterrows():
        if pd.isna(r.mutations):
            continue
        yr = y.get(r.variant, np.nan)
        if pd.isna(yr):
            continue
        for s in str(r.mutations).split(";"):
            s = s.strip()
            if s and s[0].isalpha() and s[-1].isalpha() and s[1:-1].isdigit():
                first[s] = min(first.get(s, 9999), yr)
    return first


def evaluate(d, feats, yrs, quiet=False):
    """Walk every viable freeze year. d must already carry first_year."""
    results = []
    for cut in range(int(yrs.min()) + 1, int(yrs.max())):
        pre = d.first_year.notna() & (d.first_year <= cut)
        post = d.first_year.notna() & (d.first_year > cut)
        if pre.sum() < MIN_TRAIN or post.sum() < MIN_TEST:
            continue
        train = d.copy()
        train["y_pre"] = pre.astype(int)
        # test pool: everything not already known by the cutoff
        pool = d[~pre].copy()
        pool["y"] = post[~pre].astype(int).values
        if pool.y.sum() < MIN_TEST:
            continue
        row = {"cutoff": cut, "n_train_pos": int(pre.sum()),
               "n_test_pos": int(pool.y.sum()), "n_pool": int(len(pool))}
        for nm, mdl in [
            ("logistic", make_pipeline(StandardScaler(),
                                       LogisticRegression(max_iter=4000,
                                                          class_weight="balanced"))),
            ("gbm", HistGradientBoostingClassifier(max_iter=300, random_state=0,
                                                   class_weight="balanced"))]:
            mdl.fit(train[feats].values, train.y_pre.values)
            p = mdl.predict_proba(pool[feats].values)[:, 1]
            row[f"{nm}_ap"] = float(average_precision_score(pool.y, p))
            row[f"{nm}_auc"] = float(roc_auc_score(pool.y, p))
            o = np.argsort(-p)
            row[f"{nm}_recall@100"] = float(pool.y.values[o[:100]].sum()
                                            / pool.y.sum())
        row["chance_ap"] = float(pool.y.mean())

        # Is it only succeeding at positions already known to be hotspots?
        # Split the held-out positives into those at a position that already
        # carried a pre-cutoff substitution, and those at a genuinely new one.
        known_pos = set(d.loc[pre, "pos"])
        mdl = HistGradientBoostingClassifier(max_iter=300, random_state=0,
                                             class_weight="balanced")
        mdl.fit(train[feats].values, train.y_pre.values)
        p = mdl.predict_proba(pool[feats].values)[:, 1]
        for lab, sel in [("seen_pos", pool.pos.isin(known_pos)),
                         ("new_pos", ~pool.pos.isin(known_pos))]:
            s = pool[sel]
            if s.y.sum() >= 4 and len(s) > 50:
                row[f"{lab}_auc"] = float(roc_auc_score(s.y, p[sel.values]))
                row[f"{lab}_n_pos"] = int(s.y.sum())
        results.append(row)
        if not quiet:
            print(f"  cutoff {cut}: train+{row['n_train_pos']:3d} "
                  f"test+{row['n_test_pos']:3d}  gbm AP {row['gbm_ap']:.3f} "
                  f"(chance {row['chance_ap']:.4f}, "
                  f"{row['gbm_ap']/row['chance_ap']:.1f}x)  AUC {row['gbm_auc']:.3f}")
    return results


def main():
    dates = load_dates()
    if dates is None:
        return
    cat = pd.read_csv("data/proc/ndm_variant_catalog.csv")
    first = sub_first_year(cat, dates)
    print(f"\n{len(first)} substitutions have a real first-collection year")
    if len(first) < MIN_TRAIN + MIN_TEST:
        print(f"Too few ({len(first)}) to split. A temporal holdout is NOT "
              f"viable on this data; reporting nothing rather than a weak "
              f"number.")
        json.dump({"viable": False, "n_dated_subs": len(first),
                   "reason": "too few substitutions with real collection dates"},
                  open("results/final/temporal.json", "w"), indent=2)
        return

    yrs = pd.Series(list(first.values()))
    print("  by year:", dict(sorted(yrs.value_counts().items())))

    d = build()
    d = d.dropna(subset=[f for f in DEPLOYABLE if f in d.columns])
    feats = [f for f in DEPLOYABLE if f in d.columns]
    d["first_year"] = d["sub"].map(first)

    results = evaluate(d, feats, yrs)

    if not results:
        print("\nNo cutoff year leaves enough substitutions on both sides. "
              "A temporal holdout is NOT viable on this data.")
        json.dump({"viable": False, "n_dated_subs": len(first),
                   "reason": "no cutoff with enough pre and post substitutions"},
                  open("results/final/temporal.json", "w"), indent=2)
        return

    r = pd.DataFrame(results)
    r.to_csv("results/final/temporal.csv", index=False)
    json.dump({"viable": True, "n_dated_subs": len(first),
               "cutoffs": results,
               "median_gbm_auc": float(r.gbm_auc.median()),
               "median_gbm_ap": float(r.gbm_ap.median())},
              open("results/final/temporal.json", "w"), indent=2)
    print(f"\nmedian across {len(r)} cutoffs: AUC {r.gbm_auc.median():.3f}, "
          f"AP {r.gbm_ap.median():.3f}")
    print("wrote results/final/temporal.csv and temporal.json")


if __name__ == "__main__":
    main()
