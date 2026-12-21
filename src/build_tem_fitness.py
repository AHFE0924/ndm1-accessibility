"""Build data/proc/tem1_fitness.csv from the MaveDB-curated TEM-1 deep mutational scans.

Sources (downloaded by src/fetch_tem_data.sh into data/raw/tem/mavedb/):
  urn:mavedb:00000086-{a..g}-1  Stiffler, Poelwijk, Hayden & Ranganathan 2015,
      Cell 160:882-892, doi 10.1016/j.cell.2015.01.035. Seven selection
      conditions: ampicillin at 10/39/156/625/2500 ug/ml, cefotaxime at
      0.15 ug/ml, and an unselected control. Each is a COMPLETE single-missense
      scan of the mature protein: 263 positions x 19 substitutions = 4997.
      Scores are log-scale relative fitness; 0 = wild-type-like, negative =
      depleted. Increasing [amp] = stronger purifying selection.
  urn:mavedb:00000070-a-2       Firnberg, Labonte, Gray & Ostermeier 2014,
      Mol Biol Evol 31:1581-1592, doi 10.1093/molbev/msu081. Amino-acid-level
      relative fitness W on a LINEAR scale (1 = wild-type, 0 = null), with a
      standard error. Covers all 286 precursor positions plus the stop codon,
      and includes synonymous and nonsense variants.

NUMBERING: MaveDB `hgvs_pro` strings are sequential numbering of the 286-aa
TEM-1 precursor. We emit BOTH `pos` (ABLER/Ambler, the clinical convention) and
`pos_seq` (sequential precursor). See src/tem_common.py for the derivation and
src/tem_common.verify_numbering() for the proof; this script re-runs that check
before writing anything.
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tem_common import (AAS, SIGNAL_PEPTIDE_SEQ, parse_hgvs_pro, seq_to_ambler,
                        verify_numbering, wt_at_seq)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw", "tem", "mavedb")
OUT = os.path.join(ROOT, "data", "proc", "tem1_fitness.csv")

# column name -> (mavedb urn suffix, score field)
CONDITIONS = [
    ("stiffler_amp_10",      "00000086-a-1", "score"),
    ("stiffler_amp_39",      "00000086-b-1", "score"),
    ("stiffler_amp_156",     "00000086-c-1", "score"),
    ("stiffler_amp_625",     "00000086-d-1", "score"),
    ("stiffler_amp_2500",    "00000086-e-1", "score"),
    ("stiffler_ctx_0.15",    "00000086-f-1", "score"),
    ("stiffler_unselected",  "00000086-g-1", "score"),
    ("firnberg_fitness",     "00000070-a-2", "score"),
    ("firnberg_err",         "00000070-a-2", "err"),
]

HEADER_NOTE = [
    "# TEM-1 beta-lactamase deep mutational scan, tidy long format.",
    "# pos      = ABLER (Ambler) standard class A numbering - the clinical convention.",
    "# pos_seq  = sequential position in the 286-aa TEM-1 precursor (UniProt P62593).",
    "#            ambler = seq+2 (seq 1-236), +3 (seq 237-249), +4 (seq 250-287);",
    "#            ABL 239 and 253 do not exist in TEM. Verified: see data/proc/README_tem.md.",
    "# wt, mut  = one-letter; mut == wt is synonymous, mut == '*' is nonsense.",
    "# stiffler_* = log-scale relative fitness, 0 = wild-type-like (Cell 2015, via MaveDB 00000086).",
    "# firnberg_* = LINEAR relative fitness W, 1 = wild-type, 0 = null (MBE 2014, via MaveDB 00000070-a-2).",
    "# Blank = not measured in that condition.",
]


def load(urn, field):
    path = os.path.join(RAW, f"{urn}.scores.csv")
    out = {}
    with open(path, newline="", encoding="utf8") as fh:
        for row in csv.DictReader(fh):
            p = parse_hgvs_pro(row["hgvs_pro"])
            if not p:
                continue
            wt, pos, mut = p
            assert wt_at_seq(pos) == wt, f"{urn}: WT {wt} != {wt_at_seq(pos)} at seq {pos}"
            v = (row.get(field) or "").strip()
            out[(pos, wt, mut)] = "" if v in ("", "NA", "NaN", "None") else v
    return out


def main():
    verify_numbering(os.path.join(RAW, "00000070-a-2.scores.csv"))

    tables = {name: load(urn, field) for name, urn, field in CONDITIONS}
    keys = sorted(set().union(*[set(t) for t in tables.values()]))

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    cols = [name for name, _, _ in CONDITIONS]
    with open(OUT, "w", newline="", encoding="utf8") as fh:
        for line in HEADER_NOTE:
            fh.write(line + "\n")
        w = csv.writer(fh)
        w.writerow(["pos", "pos_seq", "wt", "mut", "region"] + cols)
        for pos, wt, mut in keys:
            region = ("stop_codon" if pos > 286 else
                      "signal_peptide" if pos <= SIGNAL_PEPTIDE_SEQ[1] else "mature")
            w.writerow([seq_to_ambler(pos), pos, wt, mut, region]
                       + [tables[c].get((pos, wt, mut), "") for c in cols])

    miss = [k for k in keys if k[1] in AAS and k[2] in AAS and k[1] != k[2]]
    print(f"wrote {OUT}")
    print(f"  {len(keys)} rows, {len(miss)} of them missense")
    print(f"  distinct ABL positions: {len({seq_to_ambler(k[0]) for k in keys})}")
    for c in cols:
        n = sum(1 for k in keys if tables[c].get(k, ""))
        print(f"  {c:22s} {n:5d} values")


if __name__ == "__main__":
    main()
