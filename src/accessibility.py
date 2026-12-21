"""Codon-level mutational accessibility for NDM-1.

A clinical variant arises by point mutation of blaNDM-1, so the realistic
candidate set is not all 19 substitutions per position but only those reachable
by a single nucleotide change. This script computes that set and asks how much
of clinical NDM variation is explained by accessibility plus measured fitness.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from Bio.Data.CodonTable import standard_dna_table
from Bio.Seq import Seq
from scipy.stats import fisher_exact

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1, known_mutations  # noqa: E402

HEADLINE = "0.25_MEM_score"


def min_nt_changes(codon, target_aa):
    best = 9
    for a in "ACGT":
        for b in "ACGT":
            for c in "ACGT":
                cod = a + b + c
                if standard_dna_table.forward_table.get(cod) != target_aa:
                    continue
                d = sum(x != y for x, y in zip(codon, cod))
                best = min(best, d)
    return best


def main():
    cds = open("data/proc/ndm1_cds.txt").read().strip().upper()
    assert str(Seq(cds).translate()).rstrip("*") == NDM1
    codons = [cds[i * 3 : i * 3 + 3] for i in range(270)]

    rows = []
    for i, (wt, cod) in enumerate(zip(NDM1, codons)):
        for mut in AAS:
            if mut == wt:
                continue
            rows.append({"pos": i + 1, "wt": wt, "mut": mut, "codon": cod,
                         "min_nt": min_nt_changes(cod, mut)})
    acc = pd.DataFrame(rows)
    acc["accessible_1nt"] = acc.min_nt == 1
    os.makedirs("results/final", exist_ok=True)
    acc.to_csv("results/final/accessibility.csv", index=False)

    print("=" * 92)
    print("CODON ACCESSIBILITY OF NDM-1 SUBSTITUTIONS")
    print("=" * 92)
    print(acc.min_nt.value_counts().sort_index().rename("n substitutions").to_string())
    n1 = int(acc.accessible_1nt.sum())
    print(f"\n  reachable by ONE nucleotide change: {n1} / {len(acc)} "
          f"({100*n1/len(acc):.1f}%)")

    km = known_mutations()
    ka = acc.merge(pd.DataFrame({"mut_str": km,
                                 "pos": [int(m[1:-1]) for m in km],
                                 "mut": [m[-1] for m in km]}),
                   on=["pos", "mut"])
    print(f"\n  of the {len(km)} clinical substitutions, "
          f"{int(ka.accessible_1nt.sum())} are single-nucleotide reachable")
    print(ka[["mut_str", "codon", "min_nt"]].to_string(index=False))

    # --- combine accessibility with measured fitness -----------------------
    dms = pd.read_csv("results/final/merged_all.csv")
    m = acc.merge(dms[["pos", "wt", "mut", HEADLINE, "256.0_AMP_score"]],
                  on=["pos", "wt", "mut"], how="left")
    m["is_clinical"] = [
        f"{w}{p}{mu}" in km for w, p, mu in zip(m.wt, m.pos, m.mut)
    ]
    meas = m.dropna(subset=[HEADLINE])
    thr = meas[HEADLINE].quantile(0.75)
    meas = meas.assign(fit=meas[HEADLINE] >= thr)

    print("\n" + "=" * 92)
    print("WHAT EXPLAINS WHICH SUBSTITUTIONS BECOME CLINICAL VARIANTS?")
    print("=" * 92)
    print(f"  'fit' = measured meropenem fitness in the top quartile (score >= {thr:.2f})")
    tab = pd.crosstab(meas.accessible_1nt, meas.fit)
    print(f"\n  candidate pool of {len(meas)} measured substitutions:")
    print(f"    1-nt accessible AND fit : {int(tab.loc[True, True])}")
    print(f"    1-nt accessible, unfit  : {int(tab.loc[True, False])}")
    print(f"    needs >=2 nt, fit       : {int(tab.loc[False, True])}")
    print(f"    needs >=2 nt, unfit     : {int(tab.loc[False, False])}")

    for label, sel in [
        ("all measured substitutions", meas),
        ("1-nt accessible only", meas[meas.accessible_1nt]),
        ("1-nt accessible AND fit", meas[meas.accessible_1nt & meas.fit]),
    ]:
        nc = int(sel.is_clinical.sum())
        print(f"\n  {label:30s} pool {len(sel):5d}   clinical in pool {nc:2d}   "
              f"1 in {len(sel)/max(nc,1):.0f}")

    pool = meas[meas.accessible_1nt]
    ct = [[int((pool.fit & pool.is_clinical).sum()),
           int((pool.fit & ~pool.is_clinical).sum())],
          [int((~pool.fit & pool.is_clinical).sum()),
           int((~pool.fit & ~pool.is_clinical).sum())]]
    orr, pv = fisher_exact(ct)
    print(f"\n  among 1-nt accessible substitutions, clinical ones are enriched for "
          f"high fitness:\n    odds ratio {orr:.1f}, Fisher p = {pv:.4f}")

    enr = (ct[0][0] / (ct[0][0] + ct[0][1])) / (
        pool.is_clinical.sum() / len(pool)
    )
    print(f"    enrichment of clinical substitutions in the fit+accessible set: {enr:.1f}x")

    fitacc = meas[meas.accessible_1nt & meas.fit]
    json.dump({"n_1nt": n1, "n_total": int(len(acc)),
               "clinical_1nt": int(ka.accessible_1nt.sum()),
               "fit_threshold": float(thr), "odds_ratio": float(orr),
               "fisher_p": float(pv), "enrichment": float(enr),
               "n_total_measured": int(len(meas)),
               "pool_1nt": int(meas.accessible_1nt.sum()),
               "pool_fit_accessible": int(len(fitacc)),
               "clin_all": int(meas.is_clinical.sum()),
               "clin_1nt": int(meas[meas.accessible_1nt].is_clinical.sum()),
               "clin_fit_accessible": int(fitacc.is_clinical.sum())},
              open("results/final/accessibility_summary.json", "w"), indent=2)
    m.to_csv("results/final/accessibility_merged.csv", index=False)
    print("\nwrote results/final/accessibility*.csv")


if __name__ == "__main__":
    main()
