"""Does the beta-lactamase conservatism claim survive conditioning on accessibility?

The manuscript reports that clinically observed substitutions are chemically
conservative: BLOSUM62 about -0.21 against -1.41 for everything else in NDM-1,
and similar in VIM-2, TEM-1 and CTX-M-14. It separately reports that those
substitutions are overwhelmingly reachable by one nucleotide.

Those two claims are not independent. The genetic code places chemically similar
amino acids one nucleotide apart, so an accessible substitution is conservative
by construction. If conservatism is only a shadow of accessibility, the honest
statement is that there is ONE finding, not two.

The test: restrict to substitutions that are already one nucleotide away, and ask
whether BLOSUM62 still separates clinical from non-clinical within that set.

This script READS the published results and changes nothing. The pipeline that
produced them is untouched and remains reproducible from the
betalactamase-submission tag.

    python audit/src/conditioning.py
"""
import csv, io, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "audit", "results", "conditioning.json")

AA = "ACDEFGHIKLMNPQRSTVWY"

_B = ("TTT F TTC F TTA L TTG L CTT L CTC L CTA L CTG L ATT I ATC I ATA I ATG M "
      "GTT V GTC V GTA V GTG V TCT S TCC S TCA S TCG S CCT P CCC P CCA P CCG P "
      "ACT T ACC T ACA T ACG T GCT A GCC A GCA A GCG A TAT Y TAC Y TAA * TAG * "
      "CAT H CAC H CAA Q CAG Q AAT N AAC N AAA K AAG K GAT D GAC D GAA E GAG E "
      "TGT C TGC C TGA * TGG W CGT R CGC R CGA R CGG R AGT S AGC S AGA R AGG R "
      "GGT G GGC G GGA G GGG G").split()
CODON = dict(zip(_B[::2], _B[1::2]))


def w(s):
    sys.stdout.write(s.encode("ascii", "replace").decode() + "\n")


def p(*a):
    return os.path.join(ROOT, *a)


def truthy(v):
    return str(v).strip().lower() in ("true", "1", "yes", "t")


def reachable(codon):
    out = set()
    for k in range(3):
        for b in "ACGT":
            if b == codon[k]:
                continue
            aa = CODON.get(codon[:k] + b + codon[k + 1:])
            if aa and aa != "*":
                out.add(aa)
    return out


def load_ndm1(BL):
    """clinical_full_merged.csv, which is what src/conservatism.py itself reads:
    89 clinical substitutions. accessibility_merged.csv looks like the obvious
    input but carries only 11, a narrower pool built for a different test, and
    using it would audit a claim the manuscript does not make."""
    rows = []
    for r in csv.DictReader(io.open(p("results", "final", "clinical_full_merged.csv"),
                                    encoding="utf-8", newline="")):
        wt, mt = r["wt"], r["mut"]
        if wt not in AA or mt not in AA:
            continue
        rows.append(dict(blosum=float(BL[wt, mt]), acc=truthy(r["accessible_1nt"]),
                         clin=truthy(r["is_clinical"])))
    return rows


def load_merged(path, BL):
    rows = []
    for r in csv.DictReader(io.open(path, encoding="utf-8", newline="")):
        wt, mt = r["wt"], r["mut"]
        if wt not in AA or mt not in AA:
            continue
        b = r.get("blosum62")
        rows.append(dict(blosum=float(b) if b not in (None, "") else float(BL[wt, mt]),
                         acc=truthy(r["acc"]), clin=truthy(r["is_clinical"])))
    return rows


def load_ctxm(BL):
    """Rebuilt the way src/ctxm_replication.py builds it: no table was saved."""
    ref = "".join(l.strip() for l in io.open(p("data", "proc", "ctxm14_ref.faa"),
                                            encoding="utf-8") if not l.startswith(">"))
    cds = io.open(p("data", "proc", "ctxm14_cds.txt"), encoding="utf-8").read().strip().upper()
    cl = list(csv.DictReader(io.open(p("data", "proc", "ctxm_clinical_subs.csv"),
                                     encoding="utf-8", newline="")))
    for r in cl:                      # same wild-type gate as the original
        assert ref[int(r["pos"]) - 1] == r["wt"], "wt disagreement at %s" % r["pos"]
    key = {(int(r["pos"]), r["mut"]) for r in cl}
    rows = []
    for pos in range(1, len(ref) + 1):
        wt = ref[pos - 1]
        if wt not in AA:
            continue
        reach = reachable(cds[(pos - 1) * 3:(pos - 1) * 3 + 3])
        for mt in AA:
            if mt == wt:
                continue
            rows.append(dict(blosum=float(BL[wt, mt]), acc=mt in reach,
                             clin=(pos, mt) in key))
    return rows


def main():
    from Bio.Align import substitution_matrices
    from scipy.stats import mannwhitneyu
    import numpy as np
    BL = substitution_matrices.load("BLOSUM62")

    sets = {
        "NDM-1": load_ndm1(BL),
        "VIM-2": load_merged(p("results", "vim", "vim2_merged.csv"), BL),
        "TEM-1": load_merged(p("results", "tem", "tem1_merged.csv"), BL),
        "CTX-M-14": load_ctxm(BL),
    }

    out = {}
    w("Does the conservatism signal survive conditioning on accessibility?")
    w("")
    w("%-10s %-26s %7s %7s %10s" % ("enzyme", "set", "clin", "other", "p"))
    w("-" * 64)
    for name, rows in sets.items():
        acc_only = [r for r in rows if r["acc"]]
        rec = {"n_all": len(rows), "n_clin_all": sum(r["clin"] for r in rows),
               "n_acc": len(acc_only), "n_clin_acc": sum(r["clin"] for r in acc_only)}
        for tag, sub in (("all substitutions", rows), ("1 nt accessible only", acc_only)):
            c = np.array([r["blosum"] for r in sub if r["clin"]])
            o = np.array([r["blosum"] for r in sub if not r["clin"]])
            if c.size < 5 or o.size < 5:
                w("%-10s %-26s  too few" % (name, tag))
                continue
            _, pv = mannwhitneyu(c, o, alternative="greater")
            star = "" if pv < 0.05 else "   <- NOT SIGNIFICANT"
            w("%-10s %-26s %+7.3f %+7.3f %10.2g%s"
              % (name, tag, c.mean(), o.mean(), pv, star))
            rec[tag] = dict(clin=float(c.mean()), other=float(o.mean()),
                            p=float(pv), n_clin=int(c.size), n_other=int(o.size))
        # how much of the gap closes once accessibility is held fixed
        a, b = rec.get("all substitutions"), rec.get("1 nt accessible only")
        if a and b:
            g1, g2 = a["clin"] - a["other"], b["clin"] - b["other"]
            rec["gap_all"], rec["gap_acc"] = g1, g2
            rec["gap_retained"] = g2 / g1 if g1 else float("nan")
            w("%-10s %-26s gap %+.3f -> %+.3f  (%.0f%% retained)"
              % ("", "", g1, g2, 100 * rec["gap_retained"]))
        w("")
        out[name] = rec

    if not os.path.isdir(os.path.dirname(OUT)):
        os.makedirs(os.path.dirname(OUT))
    json.dump(out, io.open(OUT, "w", encoding="utf-8"), indent=1)
    w("wrote %s" % OUT)


if __name__ == "__main__":
    main()
