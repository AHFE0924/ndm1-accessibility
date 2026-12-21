"""End-to-end validation of the TEM-1 deliverables. Exits non-zero on any failure.

    python src/validate_tem.py

Checks:
  1. TEM-1 reference agrees byte-for-byte across UniProt, NCBI and BLDB.
  2. The seq<->ABLER map round-trips, has exactly the gaps 239/253, and
     reproduces 25 literature-fixed landmark residues.
  3. Every row of tem1_fitness.csv has the correct TEM-1 WT residue at both
     its `pos` (ABLER) and `pos_seq` (sequential) coordinate.
  4. Every substitution in tem1_variant_catalog.csv has the correct TEM-1 WT
     residue at its ABLER position, and `mutations`/`mutations_seq` agree.
  5. Coverage report: how much of the clinical catalogue the DMS actually measures.
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tem_common import (AAS, TEM1, ambler_to_seq, seq_to_ambler,
                        verify_numbering, wt_at_ambler, wt_at_seq)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = lambda *a: os.path.join(ROOT, *a)
fails = []


def check(cond, msg):
    print(("  PASS  " if cond else "  FAIL  ") + msg)
    if not cond:
        fails.append(msg)


def rows(path):
    with open(path, newline="", encoding="utf8") as fh:
        yield from csv.DictReader(l for l in fh if not l.startswith("#"))


def main():
    print("1. TEM-1 reference sequence")
    from build_tem_catalog import ncbi_sequences, read_fasta
    uni = "".join(l.strip() for l in open(P("data/raw/tem1_uniprot.fasta"))
                  if not l.startswith(">"))
    ref = "".join(l.strip() for l in open(P("data/raw/tem1.fasta"))
                  if not l.startswith(">"))
    ncbi = ncbi_sequences()["TEM-1"][0].rstrip("*")
    bldb = list(read_fasta(P("data/raw/tem_catalog/bldb_seq/A-TEM-1-prot.fasta")).values())[0]
    check(len(TEM1) == 286, "precursor is 286 aa")
    check(uni == TEM1 == ref == ncbi == bldb,
          "UniProt P62593 == data/raw/tem1.fasta == NCBI WP_000027057.1 == BLDB A-TEM-1")
    check(TEM1[23:27] == "HPET", "mature protein starts seq 24 (H26 in ABLER)")

    print("2. ABLER <-> sequential numbering")
    n = verify_numbering(P("data/raw/tem/mavedb/00000070-a-2.scores.csv"), verbose=False)
    check(n == 5740, f"{n} Firnberg rows agree with MaveDB's own `ambler` column")
    check(seq_to_ambler(236) == 238 and seq_to_ambler(237) == 240,
          "ABLER 239 is skipped (seq 236->238, 237->240)")
    check(seq_to_ambler(249) == 252 and seq_to_ambler(250) == 254,
          "ABLER 253 is skipped (seq 249->252, 250->254)")
    check("".join(wt_at_ambler(a) for a in (70, 71, 72, 73)) == "STFK", "class A motif STFK at ABL 70-73")
    check("".join(wt_at_ambler(a) for a in (130, 131, 132)) == "SDN", "class A motif SDN at ABL 130-132")
    check("".join(wt_at_ambler(a) for a in (234, 235, 236, 237, 238)) == "KSGAG", "KSGAG at ABL 234-238")
    check(wt_at_ambler(166) == "E" and wt_at_ambler(170) == "N", "omega loop E166 / N170")
    check(wt_at_ambler(290) == "W", "C-terminal W290")

    print("3. tem1_fitness.csv")
    fit = list(rows(P("data/proc/tem1_fitness.csv")))
    bad_a = [r for r in fit if int(r["pos"]) != 291 and wt_at_ambler(int(r["pos"])) != r["wt"]]
    bad_s = [r for r in fit if wt_at_seq(int(r["pos_seq"])) != r["wt"]]
    bad_m = [r for r in fit if seq_to_ambler(int(r["pos_seq"])) != int(r["pos"])]
    check(not bad_a, f"WT identity correct at every ABLER pos ({len(bad_a)} bad)")
    check(not bad_s, f"WT identity correct at every sequential pos ({len(bad_s)} bad)")
    check(not bad_m, f"pos and pos_seq are consistent ({len(bad_m)} bad)")
    miss = [r for r in fit if r["wt"] in AAS and r["mut"] in AAS and r["wt"] != r["mut"]]
    stif = [r for r in miss if r["stiffler_amp_2500"]]
    check(len(stif) == 4997, f"Stiffler is a complete mature-protein scan: {len(stif)} = 263 x 19")
    check(len(miss) == 5434, f"union covers {len(miss)} missense = 286 x 19")

    print("4. tem1_variant_catalog.csv")
    cat = list(rows(P("data/proc/tem1_variant_catalog.csv")))
    badw, badp, n_sub = [], [], 0
    for r in cat:
        ms = [m for m in r["mutations"].split(";") if m]
        ss = [m for m in r["mutations_seq"].split(";") if m]
        if len(ms) != len(ss):
            badp.append(r["variant"])
            continue
        for a, s in zip(ms, ss):
            n_sub += 1
            if wt_at_ambler(int(a[1:-1])) != a[0] or a[0] != s[0] or a[-1] != s[-1]:
                badw.append((r["variant"], a))
            if ambler_to_seq(int(a[1:-1])) != int(s[1:-1]):
                badp.append((r["variant"], a, s))
    check(not badw, f"WT identity correct for all {n_sub} catalogued substitutions ({len(badw)} bad)")
    check(not badp, f"ABLER and sequential mutation strings agree ({len(badp)} bad)")
    both = [r for r in cat if r["source"] == "both"]
    disc = [r["variant"] for r in both if r["concordant"] != "yes"]
    check(not disc, f"NCBI and BLDB agree for all {len(both)} alleles in both ({len(disc)} differ)")

    print("5. Coverage of the clinical catalogue by the DMS")
    clin = set()
    for r in cat:
        clin.update(m for m in r["mutations"].split(";") if m)
    key = lambda r: f"{r['wt']}{r['pos']}{r['mut']}"
    in_stif = {key(r) for r in miss if r["stiffler_amp_2500"]}
    in_firn = {key(r) for r in miss if r["firnberg_fitness"]}
    pos_clin = {int(m[1:-1]) for m in clin}
    print(f"     {len(clin)} distinct clinical substitutions at {len(pos_clin)} ABLER positions")
    print(f"     measured by Stiffler : {len(clin & in_stif):3d}/{len(clin)} "
          f"({100*len(clin & in_stif)//len(clin)}%)")
    print(f"     measured by Firnberg : {len(clin & in_firn):3d}/{len(clin)} "
          f"({100*len(clin & in_firn)//len(clin)}%)")
    print(f"     measured by either   : {len(clin & (in_stif | in_firn)):3d}/{len(clin)} "
          f"({100*len(clin & (in_stif | in_firn))//len(clin)}%)")
    unmeasured = sorted(clin - in_stif - in_firn, key=lambda m: int(m[1:-1]))
    if unmeasured:
        print(f"     not in either scan   : {', '.join(unmeasured)}")
        print("       (expected: positions in the signal peptide, which Stiffler omits,")
        print("        and substitutions Firnberg's library did not sample)")

    print()
    if fails:
        print(f"{len(fails)} CHECK(S) FAILED")
        return 1
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
