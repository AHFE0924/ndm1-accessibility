"""Constraint x conservatism gradient across all readouts of all three enzymes.

The headline test is borderline in VIM-2 (n=26), so report every readout rather
than the single pre-specified one. Readouts within an enzyme are correlated
(same substitutions), so the sign consistency is descriptive, not a valid
combined p-value.
"""
import json, re, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from Bio.Align import substitution_matrices

BL = substitution_matrices.load("BLOSUM62")
def bl(w, m): return float(BL[w, m]) if (w, m) in BL else float(BL[m, w])


def grad(d, col, key, poscol="pos"):
    d = d.dropna(subset=[col]).copy()
    d["is_clin"] = [(p, m) in key for p, m in zip(d[poscol], d.mut)]
    if d.is_clin.sum() < 10:
        return None
    d["bl"] = [bl(w, m) for w, m in zip(d.wt, d.mut)]
    pp = (d.groupby(poscol)[col].mean().rank(pct=True) * 100)
    d["pos_pct"] = d[poscol].map(pp)
    s = d[d.is_clin]
    r = spearmanr(s.pos_pct, s.bl)
    return {"readout": col, "rho": float(r.correlation), "p": float(r.pvalue),
            "n": int(len(s))}


def subs_from_catalog(path):
    cat = pd.read_csv(path, comment="#")
    key = set()
    for m in cat.mutations.dropna():
        for s in str(m).split(";"):
            s = s.strip()
            if re.fullmatch(r"[A-Z]\d+[A-Z]", s):
                key.add((int(s[1:-1]), s[-1]))
    return key


def main():
    out = {}

    # NDM-1
    f = pd.read_csv("results/final/merged_all.csv")
    key = subs_from_catalog("data/proc/ndm_variant_catalog.csv")
    cols = [c for c in f.columns if c.endswith("_score")]
    out["NDM-1"] = {"class": "B1 metallo", "headline": "0.25_MEM_score",
                    "readouts": [g for c in cols if (g := grad(f, c, key))]}

    # VIM-2
    f = pd.read_csv("data/proc/vim2_fitness.csv")
    cl = pd.read_csv("data/proc/vim2_clinical_subs.csv")
    key = set(zip(cl.pos, cl.mut))
    out["VIM-2"] = {"class": "B1 metallo", "headline": "0.031ug/mL_MEM_37C",
                    "readouts": [g for c in f.columns[3:] if (g := grad(f, c, key))]}

    # TEM-1
    f = pd.read_csv("data/proc/tem1_fitness.csv", comment="#")
    key = subs_from_catalog("data/proc/tem1_variant_catalog.csv")
    cols = [c for c in f.columns if ("stiffler" in c or c == "firnberg_fitness")
            and "unselected" not in c]
    out["TEM-1"] = {"class": "A serine", "headline": "stiffler_amp_2500",
                    "readouts": [g for c in cols if (g := grad(f, c, key))]}

    for e, v in out.items():
        rs = [r["rho"] for r in v["readouts"]]
        v["n_readouts"] = len(rs)
        v["median_rho"] = float(np.median(rs))
        v["all_negative"] = bool(all(x < 0 for x in rs))
        v["n_sig"] = int(sum(r["p"] < 0.05 for r in v["readouts"]))
        v["headline_rho"] = next((r["rho"] for r in v["readouts"]
                                  if r["readout"] == v["headline"]), None)
        v["headline_p"] = next((r["p"] for r in v["readouts"]
                                if r["readout"] == v["headline"]), None)
        sys.stdout.write(
            f"{e:7} ({v['class']:10}) readouts={v['n_readouts']}  "
            f"median rho={v['median_rho']:+.3f}  all_neg={v['all_negative']}  "
            f"n_sig={v['n_sig']}  headline rho={v['headline_rho']:+.3f} "
            f"p={v['headline_p']:.4f}  n={v['readouts'][0]['n']}\n")
    json.dump(out, open("results/final/gradient_across_enzymes.json", "w"), indent=2)
    sys.stdout.write("\nwrote results/final/gradient_across_enzymes.json\n")


if __name__ == "__main__":
    main()
