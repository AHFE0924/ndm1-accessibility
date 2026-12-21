"""Does the NDM-1 result replicate in TEM-1?

Runs the same three tests on an independent enzyme (class A serine
beta-lactamase, different fold family, different DMS, different variant
catalogue):

  1. position level   - are clinically mutated positions more tolerant?
  2. substitution level - are clinical substitutions fitter than chance?
  3. the mechanism    - are they conservative, and more so where constrained?
  4. codon accessibility - the single-nucleotide filter

TEM-1 fitness uses ABLER numbering, matching the catalogue. Codon
accessibility is computed in sequential numbering off the real 861-bp CDS and
mapped back.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS  # noqa: E402

try:
    from Bio.Align import substitution_matrices
    BL = substitution_matrices.load("BLOSUM62")
except Exception:
    BL = None

CODON = {}
_B = "TCAG"
_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
for i, c1 in enumerate(_B):
    for j, c2 in enumerate(_B):
        for k, c3 in enumerate(_B):
            CODON[c1 + c2 + c3] = _AA[i * 16 + j * 4 + k]

# primary readout: strongest ampicillin selection, closest analogue to the
# meropenem 0.25 condition used for NDM-1
PRIMARY = "stiffler_amp_2500"
FALLBACK = "firnberg_fitness"
MAX_MUT = 7          # drop likely-misassigned alleles (see README_tem.md)


def one_nt_reachable(cds):
    """sequential position -> set of amino acids one nucleotide away."""
    out = {}
    for i in range(0, len(cds) - 2, 3):
        cod = cds[i:i + 3]
        p = i // 3 + 1
        got = set()
        for k in range(3):
            for b in "ACGT":
                if b == cod[k]:
                    continue
                aa = CODON[cod[:k] + b + cod[k + 1:]]
                if aa != "*":
                    got.add(aa)
        out[p] = got
    return out


def boot_auc(y, s, n=2000, seed=0):
    rng = np.random.default_rng(seed)
    out, idx = [], np.arange(len(y))
    for _ in range(n):
        b = rng.choice(idx, len(idx), replace=True)
        if len(np.unique(y[b])) > 1:
            out.append(roc_auc_score(y[b], s[b]))
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def main():
    f = pd.read_csv("data/proc/tem1_fitness.csv", comment="#")
    cat = pd.read_csv("data/proc/tem1_variant_catalog.csv", comment="#")
    cds = open("data/proc/tem1_cds.txt").read().strip().upper()

    col = PRIMARY if f[PRIMARY].notna().sum() > 3000 else FALLBACK
    f = f[f.mut.isin(AAS) & f.wt.isin(AAS)].copy()
    print(f"TEM-1 DMS: {len(f)} missense rows, readout = {col} "
          f"({f[col].notna().sum()} measured)")

    # clinical substitutions, in ABLER numbering, excluding suspect alleles
    keep = cat[(cat.n_mutations.fillna(0) <= MAX_MUT)
               & (cat.source != "bldb_listed_no_sequence")]
    print(f"catalogue: {len(cat)} alleles, {len(keep)} kept "
          f"(sequence present, <= {MAX_MUT} substitutions)")
    clin, npos = {}, {}
    for _, r in keep.iterrows():
        if pd.isna(r.mutations):
            continue
        for s in str(r.mutations).split(";"):
            s = s.strip()
            if s and s[0].isalpha() and s[-1].isalpha() and s[1:-1].isdigit():
                clin[s] = clin.get(s, 0) + 1
                npos[int(s[1:-1])] = npos.get(int(s[1:-1]), 0) + 1
    f["sub"] = [f"{w}{p}{m}" for w, p, m in zip(f.wt, f.pos, f.mut)]
    f["is_clinical"] = f["sub"].isin(clin)
    print(f"  {len(clin)} distinct clinical substitutions at {len(npos)} positions; "
          f"{int(f.is_clinical.sum())} have a DMS measurement")

    # verify wild-type identity before trusting any of this
    wtmap = dict(zip(f.pos, f.wt))
    bad = [s for s in clin if int(s[1:-1]) in wtmap and wtmap[int(s[1:-1])] != s[0]]
    assert not bad, f"wild-type mismatch between catalogue and DMS: {bad[:5]}"
    print("  wild-type identity agrees between catalogue and DMS at every position")

    d = f.dropna(subset=[col]).copy()
    out = {"readout": col, "n_measured": int(len(d)),
           "n_clinical_subs": len(clin), "n_clinical_pos": len(npos)}

    # ---- 1. position level -------------------------------------------------
    print("\n" + "=" * 78)
    print("1. POSITION LEVEL - are clinically mutated positions more tolerant?")
    print("=" * 78)
    tol = d.groupby("pos")[col].mean().reset_index(name="tolerance")
    tol["is_clinical"] = tol.pos.isin(npos)
    a, b = tol[tol.is_clinical].tolerance, tol[~tol.is_clinical].tolerance
    u, p = mannwhitneyu(a, b)
    y = tol.is_clinical.astype(int).to_numpy()
    auc = roc_auc_score(y, tol.tolerance.to_numpy())
    lo, hi = boot_auc(y, tol.tolerance.to_numpy())
    print(f"  clinical (n={len(a)})  mean {a.mean():+.4f}")
    print(f"  other    (n={len(b)})  mean {b.mean():+.4f}")
    print(f"  Mann-Whitney p = {p:.3e}   AUC = {auc:.3f} [{lo:.3f}, {hi:.3f}]")
    out["position"] = {"n_clin": int(len(a)), "n_other": int(len(b)),
                       "mean_clin": float(a.mean()), "mean_other": float(b.mean()),
                       "p": float(p), "auc": float(auc), "auc_ci": [lo, hi]}

    # ---- 2. substitution level --------------------------------------------
    print("\n" + "=" * 78)
    print("2. SUBSTITUTION LEVEL - are clinical substitutions fitter?")
    print("=" * 78)
    cs, oth = d[d.is_clinical], d[~d.is_clinical]
    u2, p2 = mannwhitneyu(cs[col], oth[col])
    ys = d.is_clinical.astype(int).to_numpy()
    auc2 = roc_auc_score(ys, d[col].to_numpy())
    lo2, hi2 = boot_auc(ys, d[col].to_numpy())
    pct = float(np.median([(d[col] < v).mean() * 100 for v in cs[col]]))
    print(f"  clinical (n={len(cs)})  median {cs[col].median():+.4f}")
    print(f"  all      (n={len(d)})  median {d[col].median():+.4f}")
    print(f"  median percentile of clinical substitutions: {pct:.1f}")
    print(f"  Mann-Whitney p = {p2:.3e}   AUC = {auc2:.3f} [{lo2:.3f}, {hi2:.3f}]")
    out["substitution"] = {"n_clin": int(len(cs)), "median_pctile": pct,
                           "p": float(p2), "auc": float(auc2),
                           "auc_ci": [lo2, hi2]}

    # ---- 3. the mechanism --------------------------------------------------
    print("\n" + "=" * 78)
    print("3. MECHANISM - conservative substitutions at constrained positions?")
    print("=" * 78)
    if BL is not None:
        d = d.assign(blosum62=[float(BL[w, m]) if (w, m) in BL else float(BL[m, w])
                               for w, m in zip(d.wt, d.mut)])
        d["pos_pct"] = d.pos.map(tol.set_index("pos").tolerance.rank(pct=True) * 100)
        ca, co = d[d.is_clinical].blosum62, d[~d.is_clinical].blosum62
        u3, p3 = mannwhitneyu(ca, co)
        print(f"  BLOSUM62  clinical {ca.mean():+.3f}  vs other {co.mean():+.3f}"
              f"   p = {p3:.3e}")
        for nm, s in [("intolerant positions (bottom half)", d[d.pos_pct < 50]),
                      ("tolerant positions (top half)", d[d.pos_pct >= 50])]:
            x, o2 = s[s.is_clinical], s[~s.is_clinical]
            if len(x) < 3:
                continue
            _, pp = mannwhitneyu(x.blosum62, o2.blosum62)
            print(f"    {nm}: n={len(x)}, BLOSUM62 {x.blosum62.mean():+.3f} "
                  f"vs {o2.blosum62.mean():+.3f}, p = {pp:.2e}")
        r = spearmanr(d[d.is_clinical].pos_pct, d[d.is_clinical].blosum62)
        print(f"  Spearman(position tolerance, BLOSUM62) among clinical subs: "
              f"rho = {r.correlation:+.3f}, p = {r.pvalue:.4f}")
        out["mechanism"] = {"blosum_clin": float(ca.mean()),
                            "blosum_other": float(co.mean()), "p": float(p3),
                            "constraint_rho": float(r.correlation),
                            "constraint_p": float(r.pvalue)}

    # ---- 4. codon accessibility -------------------------------------------
    print("\n" + "=" * 78)
    print("4. CODON ACCESSIBILITY")
    print("=" * 78)
    reach = one_nt_reachable(cds)
    d["acc"] = [m in reach.get(ps, set()) for ps, m in zip(d.pos_seq, d.mut)]
    ca_, oa = d[d.is_clinical].acc.mean(), d.acc.mean()
    print(f"  single-nucleotide accessible: {100*ca_:.1f}% of clinical "
          f"substitutions vs {100*oa:.1f}% of all")
    thr = d[col].quantile(0.75)
    d["fit"] = d[col] >= thr
    pool = d[d.acc]
    ct = [[int((pool.fit & pool.is_clinical).sum()),
           int((pool.fit & ~pool.is_clinical).sum())],
          [int((~pool.fit & pool.is_clinical).sum()),
           int((~pool.fit & ~pool.is_clinical).sum())]]
    orr, pf = fisher_exact(ct)
    print(f"  fitness enrichment among accessible: OR {orr:.2f}, p = {pf:.2e}")
    funnel = []
    for lab, s in [("all measured", d), ("1-nt accessible", d[d.acc]),
                   ("accessible AND fit", d[d.acc & d.fit])]:
        nc = int(s.is_clinical.sum())
        funnel.append({"stage": lab, "pool": int(len(s)), "clinical": nc})
        print(f"  {lab:22s} pool {len(s):5d}  clinical {nc:3d}  "
              f"1 in {len(s)/max(nc,1):.0f}")
    out["accessibility"] = {"frac_clin": float(ca_), "frac_all": float(oa),
                            "or": float(orr), "p": float(pf), "funnel": funnel}

    os.makedirs("results/tem", exist_ok=True)
    d.to_csv("results/tem/tem1_merged.csv", index=False)
    tol.to_csv("results/tem/tem1_position_tolerance.csv", index=False)
    json.dump(out, open("results/tem/tem1_replication.json", "w"), indent=2)
    print("\nwrote results/tem/")


if __name__ == "__main__":
    main()
