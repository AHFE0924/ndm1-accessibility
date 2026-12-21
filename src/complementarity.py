"""Is ESM-2 just an expensive burial detector?

Weighted contact number alone nearly matches ESM-2 650M on this protein, which
invites the question. It is not: the two correlate only rho ~ 0.40 and combine
to well above either alone.
"""
import json
import itertools

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

H = "0.25_MEM_score"
COLS = {"esm": "esm2_t33_650M/masked",
        "wcn": "baseline/neg_wcn",
        "cde": "msa/chen_cde(published)"}


def main():
    d = pd.read_csv("results/final/merged_all.csv")
    sub = d.dropna(subset=[H] + list(COLS.values())).copy()
    g = sub.pos.values
    out = {"n": int(len(sub)), "pairwise": {}, "cv": {}}
    print(f"n = {len(sub)} substitutions where all three are defined\n")

    print("pairwise Spearman between the predictors themselves:")
    for a, b in itertools.combinations(COLS, 2):
        r = float(spearmanr(sub[COLS[a]], sub[COLS[b]]).correlation)
        out["pairwise"][f"{a}_{b}"] = r
        print(f"  {a:4s} vs {b:4s}   rho = {r:+.3f}")

    def cv(feats):
        X = sub[[COLS[f] for f in feats]].values
        m = make_pipeline(StandardScaler(),
                          RidgeCV(alphas=np.logspace(-3, 3, 13)))
        p = cross_val_predict(m, X, sub[H].values, cv=GroupKFold(10), groups=g)
        return float(spearmanr(sub[H], p).correlation)

    print("\nout-of-fold Spearman, 10-fold CV grouped by position:")
    for n in (1, 2, 3):
        for f in itertools.combinations(COLS, n):
            r = cv(list(f))
            out["cv"]["+".join(f)] = r
            print(f"  {'+'.join(f):16s}  rho = {r:.3f}")

    json.dump(out, open("results/final/complementarity.json", "w"), indent=2)
    print("\nwrote results/final/complementarity.json")


if __name__ == "__main__":
    main()
