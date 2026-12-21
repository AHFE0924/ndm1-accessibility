"""CTX-M replication: the two tests that need no deep mutational scan.

The only CTX-M scans cover 17 active-site positions, so positional-tolerance
tests are not possible here (see REPORT). Codon accessibility and chemical
conservatism need only the coding sequence and the clinical catalogue, so they
extend to CTX-M as a fourth enzyme.
"""
import csv, json, os, sys
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu
from Bio.Align import substitution_matrices
from tem_replication import one_nt_reachable

AA = "ACDEFGHIKLMNPQRSTVWY"
OUT = "results/ctxm"


def main():
    ref = "".join(l.strip() for l in open("data/proc/ctxm14_ref.faa")
                  if not l.startswith(">"))
    cds = open("data/proc/ctxm14_cds.txt").read().strip().upper()
    cl = list(csv.DictReader(open("data/proc/ctxm_clinical_subs.csv", encoding="utf8")))
    os.makedirs(OUT, exist_ok=True)

    for r in cl:
        assert ref[int(r["pos"]) - 1] == r["wt"], f"wt disagreement at {r['pos']}"
    sys.stdout.write(f"CTX-M-14 reference {len(ref)} aa; "
                     f"{len(cl)} clinical substitutions at "
                     f"{len({r['pos'] for r in cl})} positions; "
                     f"wild-type agreement {len(cl)}/{len(cl)}\n\n")

    # universe of all possible missense substitutions
    rows = [{"pos": p, "wt": ref[p - 1], "mut": m}
            for p in range(1, len(ref) + 1) for m in AA if m != ref[p - 1]]
    key = {(int(r["pos"]), r["mut"]) for r in cl}
    for r in rows:
        r["is_clinical"] = (r["pos"], r["mut"]) in key

    BL = substitution_matrices.load("BLOSUM62")
    reach = one_nt_reachable(cds)
    for r in rows:
        w, m = r["wt"], r["mut"]
        r["blosum62"] = float(BL[w, m]) if (w, m) in BL else float(BL[m, w])
        r["acc"] = m in reach.get(r["pos"], set())

    cls = [r for r in rows if r["is_clinical"]]
    oth = [r for r in rows if not r["is_clinical"]]
    sys.stdout.write(f"universe: {len(rows)} possible substitutions, "
                     f"{len(cls)} clinical\n\n")

    # conservatism
    bc = np.array([r["blosum62"] for r in cls])
    bo = np.array([r["blosum62"] for r in oth])
    _, p = mannwhitneyu(bc, bo, alternative="greater")
    sys.stdout.write(f"CONSERVATISM: BLOSUM62 {bc.mean():+.3f} (clinical) vs "
                     f"{bo.mean():+.3f} (all other), p = {p:.2e}\n")

    # accessibility
    fc = np.mean([r["acc"] for r in cls])
    fa = np.mean([r["acc"] for r in rows])
    tab = [[sum(r["acc"] for r in cls), sum(not r["acc"] for r in cls)],
           [sum(r["acc"] for r in oth), sum(not r["acc"] for r in oth)]]
    orr, p2 = fisher_exact(tab, alternative="greater")
    sys.stdout.write(f"ACCESSIBILITY: {fc:.1%} of clinical vs {fa:.1%} of all "
                     f"(OR {orr:.2f}, p = {p2:.2e})\n")
    sys.stdout.write(f"   funnel: 1 in {len(rows)/len(cls):.0f} -> "
                     f"1 in {tab[0][0] and sum(r['acc'] for r in rows)/tab[0][0]:.0f}\n")

    out = {"reference": "CTX-M-14 (blaCTX-M-14, 291 aa precursor)",
           "n_alleles": 75, "n_clinical_subs": len(cl),
           "n_clinical_pos": len({r["pos"] for r in cl}),
           "n_universe": len(rows),
           "conservatism": {"blosum_clin": float(bc.mean()),
                            "blosum_other": float(bo.mean()), "p": float(p)},
           "accessibility": {"frac_clin": float(fc), "frac_all": float(fa),
                             "or": float(orr), "p": float(p2)},
           "note": ("Positional-tolerance and constraint-gradient tests are not "
                    "possible: the only CTX-M scans cover 17 active-site positions.")}
    json.dump(out, open(f"{OUT}/ctxm_replication.json", "w"), indent=2)
    sys.stdout.write(f"\nwrote {OUT}/ctxm_replication.json\n")


if __name__ == "__main__":
    main()
