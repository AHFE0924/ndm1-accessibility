"""Shared TEM-1 constants: reference sequence, ABLER<->sequential numbering, HGVS parsing.

NUMBERING
---------
Two conventions are in play and they are NOT interchangeable.

  * "seq"    - sequential 1..286 numbering of the TEM-1 PRECURSOR (signal peptide
               residues 1-23 included). This is what UniProt P62593, the NCBI
               AMRFinderPlus protein FASTA, and MaveDB's HGVS `p.` strings use.
  * "ambler" - the Ambler/ABL standard numbering for class A beta-lactamases
               (Ambler et al. 1991, Biochem J 276:269-270). This is what the
               clinical literature and the TEM-N allele definitions use
               (S70, S130, E166, G238, E240, R244, M182T, ...).

For TEM the two differ by a piecewise offset, because ABL numbering reserves
numbers for residues that other class A enzymes have and TEM does not:

      seq   1 .. 236   ->  ambler   3 .. 238    (offset +2)
      [ambler 239 does not exist in TEM]
      seq 237 .. 249   ->  ambler 240 .. 252    (offset +3)
      [ambler 253 does not exist in TEM]
      seq 250 .. 286   ->  ambler 254 .. 290    (offset +4)

seq 287 / ambler 291 is the stop codon (present in the DMS libraries, not a residue).

This mapping is not assumed - it is *derived and verified* in two independent ways
by ``verify_numbering()`` below:
  1. Against the 5,740-row Firnberg/MaveDB score set, which carries both a
     sequential HGVS `p.` string and an explicit `ambler` column for every row.
  2. Against 25 catalytic/landmark residues whose ABL numbers are fixed in the
     class A literature (STFK 70-73, SDN 130-132, E166..N170, KSGAG 234-238,
     E240, R244, E104, M182, R275, N276, W290).
"""

# UniProt P62593 (BLAT_ECOLX), 286-aa TEM-1 precursor. Byte-identical to the
# NCBI AMRFinderPlus blaTEM-1 protein (WP_000027057.1) once its trailing '*' is cut.
TEM1 = (
    "MSIQHFRVALIPFFAAFCLPVFAHPETLVKVKDAEDQLGARVGYIELDLNSGKILESFRP"
    "EERFPMMSTFKVLLCGAVLSRVDAGQEQLGRRIHYSQNDLVEYSPVTEKHLTDGMTVREL"
    "CSAAITMSDNTAANLLLTTIGGPKELTAFLHNMGDHVTRLDRWEPELNEAIPNDERDTTM"
    "PAAMATTLRKLLTGELLTLASRQQLIDWMEADKVAGPLLRSALPAGWFIADKSGAGERGS"
    "RGIIAALGPDGKPSRIVVIYTTGSQATMDERNRQIAEIGASLIKHW"
)
assert len(TEM1) == 286

SIGNAL_PEPTIDE_SEQ = (1, 23)   # cleaved; mature protein starts at seq 24 = ambler 26
AAS = list("ACDEFGHIKLMNPQRSTVWY")

# ABL numbers that TEM simply does not have.
AMBLER_GAPS = (239, 253)

THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*",
}

# Landmark ABL positions with literature-fixed identities (class A consensus).
LANDMARKS = {
    21: "L", 26: "H", 39: "Q", 69: "M", 70: "S", 73: "K", 104: "E",
    130: "S", 131: "D", 132: "N", 164: "R", 166: "E", 170: "N", 182: "M",
    234: "K", 235: "S", 236: "G", 237: "A", 238: "G", 240: "E", 244: "R",
    265: "T", 275: "R", 276: "N", 290: "W",
}

# Catalytic / substrate-binding residues, in ABL numbering.
ACTIVE_SITE_AMBLER = [70, 73, 130, 132, 166, 170, 234, 235, 236]


def seq_to_ambler(pos):
    """Sequential precursor position (1..287) -> ABL number."""
    if pos <= 236:
        return pos + 2
    if pos <= 249:
        return pos + 3
    return pos + 4


def ambler_to_seq(pos):
    """ABL number -> sequential precursor position. Raises on a TEM gap."""
    if pos in AMBLER_GAPS:
        raise KeyError(f"ambler {pos} does not exist in TEM")
    if pos <= 238:
        return pos - 2
    if pos <= 252:
        return pos - 3
    return pos - 4


def wt_at_seq(pos):
    return TEM1[pos - 1] if pos <= 286 else "*"


def wt_at_ambler(pos):
    return wt_at_seq(ambler_to_seq(pos))


def parse_hgvs_pro(h):
    """'p.Lys284Leu' -> ('K', 284, 'L'). Returns None for anything else."""
    import re
    m = re.match(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=)$", h or "")
    if not m:
        return None
    wt = THREE_TO_ONE[m.group(1)]
    mut = wt if m.group(3) == "=" else THREE_TO_ONE[m.group(3)]
    return wt, int(m.group(2)), mut


def verify_numbering(firnberg_csv=None, verbose=True):
    """Prove the seq<->ambler map. Raises AssertionError on any disagreement."""
    import csv
    import os

    # (1) round-trip + gap structure
    amb = [seq_to_ambler(p) for p in range(1, 288)]
    assert amb == sorted(set(amb)), "ambler map is not strictly increasing"
    assert (min(amb), max(amb)) == (3, 291), (min(amb), max(amb))
    missing = sorted(set(range(3, 292)) - set(amb))
    assert tuple(missing) == AMBLER_GAPS, missing
    for p in range(1, 288):
        assert ambler_to_seq(seq_to_ambler(p)) == p, p

    # (2) landmark residue identities
    bad = [(a, aa, wt_at_ambler(a)) for a, aa in LANDMARKS.items() if wt_at_ambler(a) != aa]
    assert not bad, f"landmark mismatch: {bad}"
    assert "".join(wt_at_ambler(a) for a in (70, 71, 72, 73)) == "STFK"
    assert "".join(wt_at_ambler(a) for a in (130, 131, 132)) == "SDN"
    assert "".join(wt_at_ambler(a) for a in (234, 235, 236, 237, 238)) == "KSGAG"

    # (3) agreement with MaveDB's own curated `ambler` column, row by row
    n = 0
    if firnberg_csv and os.path.exists(firnberg_csv):
        with open(firnberg_csv, newline="", encoding="utf8") as fh:
            for row in csv.DictReader(fh):
                p = parse_hgvs_pro(row["hgvs_pro"])
                assert p, row["hgvs_pro"]
                wt, pos, _ = p
                assert wt_at_seq(pos) == wt, f"WT mismatch at seq {pos}: {wt} vs {wt_at_seq(pos)}"
                assert seq_to_ambler(pos) == int(row["ambler"]), (pos, row["ambler"])
                n += 1
    if verbose:
        print(f"numbering verified: {len(LANDMARKS)} landmarks, gaps {AMBLER_GAPS}, "
              f"{n} Firnberg rows cross-checked against MaveDB's ambler column")
    return n


if __name__ == "__main__":
    import os
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    verify_numbering(os.path.join(here, "data/raw/tem/mavedb/00000070-a-2.scores.csv"))
    print("TEM-1 precursor 286 aa; mature starts seq 24 = ambler 26 (H26)")
    print("seq 1->amb 3 | seq 236->amb 238 | seq 237->amb 240 | seq 250->amb 254 | seq 286->amb 290")
