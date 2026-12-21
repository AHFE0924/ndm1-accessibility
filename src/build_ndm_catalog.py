#!/usr/bin/env python3
"""Build NDM allelic variant catalogue from NCBI AMRFinderPlus Reference Gene Catalog.

Reads the AMRProt.fa protein FASTA + ReferenceGeneCatalog.txt, extracts every
blaNDM allele, and compares each 270-aa precursor to NDM-1 position by position.
"""
import csv
import os
import re
import sys
from collections import Counter

RAW = sys.argv[1]
PROC = sys.argv[2]

NDM1_REF = (
    "MELPNIMHPVAKLSTALAAALMLSGCMPGEIRPTIGQQMETGDQRFGDLVFRQLAPNVWQHTSYLDMPGFGAVASNG"
    "LIVRDGGRVLVVDTAWTDDQTAQILNWIKQEINLPVALAVVTHAHQDKMGGMDALHAAGIATYANALSNQLAPQEGM"
    "VAAQHSLTFAANGWVEPATAPNFGPLKVFYPGPGHTSDNITVGIDGTDIAFGGCLIKDSKAKSLGNLGDADTEHYAA"
    "SARAFGAAFPKASMIVMSHSAPDSRAAITHTARMADKLR"
)
assert len(NDM1_REF) == 270, len(NDM1_REF)


with open(os.path.join(RAW, "ncbi_version.txt")) as _fh:
    VER = _fh.read().strip()


def read_fasta(path):
    recs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    recs[name] = "".join(buf)
                name, buf = line[1:], []
            else:
                buf.append(line.strip())
    if name is not None:
        recs[name] = "".join(buf)
    # AMRProt.fa carries a trailing '*' stop-codon character
    return {k: v.rstrip("*") for k, v in recs.items()}


def align_mutations(ref, qry):
    """Gapped alignment -> list of substitutions + indels in ref (precursor) numbering."""
    from Bio import Align

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aln = aligner.align(ref, qry)[0]
    a_ref, a_qry = aln[0], aln[1]
    events, rpos = [], 0
    ins_buf, ins_after = [], None
    for r, q in zip(a_ref, a_qry):
        if r != "-":
            if ins_buf:
                events.append(f"ins{ins_after}_{''.join(ins_buf)}")
                ins_buf, ins_after = [], None
            rpos += 1
            if q == "-":
                events.append(f"{r}{rpos}del")
            elif r != q:
                events.append(f"{r}{rpos}{q}")
        else:
            ins_buf.append(q)
            ins_after = rpos
    if ins_buf:
        events.append(f"ins{ins_after}_{''.join(ins_buf)}")
    return events


# ---- 1. pull NDM records out of AMRProt.fa -------------------------------
fasta = read_fasta(os.path.join(RAW, "ncbi_AMRProt.fa"))
ndm = {}
for hdr, seq in fasta.items():
    f = hdr.split("|")
    if len(f) > 3 and f[3].startswith("blaNDM"):
        ndm[f[3]] = {"accession": f[0], "seq": seq}

# ---- 2. catalog metadata (pubmed refs, genbank accession) ----------------
meta = {}
with open(os.path.join(RAW, "ncbi_ReferenceGeneCatalog.txt")) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if row["allele"].startswith("blaNDM"):
            meta[row["allele"]] = row

print(f"FASTA NDM records: {len(ndm)}   catalog NDM rows: {len(meta)}")
only_cat = set(meta) - set(ndm)
only_fa = set(ndm) - set(meta)
if only_cat:
    print("  in catalog but not FASTA:", sorted(only_cat))
if only_fa:
    print("  in FASTA but not catalog:", sorted(only_fa))

# ---- 3. sanity: NDM-1 must equal the stated reference --------------------
n1 = ndm.get("blaNDM-1")
if n1 is None:
    sys.exit("blaNDM-1 missing from FASTA")
if n1["seq"] != NDM1_REF:
    print("WARNING: AMRProt blaNDM-1 differs from stated reference!")
    for i, (a, b) in enumerate(zip(NDM1_REF, n1["seq"]), 1):
        if a != b:
            print(f"   pos {i}: ref {a} vs ncbi {b}")
    print(f"   lengths ref={len(NDM1_REF)} ncbi={len(n1['seq'])}")
else:
    print("blaNDM-1 sequence matches the stated 270-aa reference exactly.")


def variant_sort_key(name):
    m = re.match(r"blaNDM-(\d+)([a-z]*)", name)
    if m:
        return (int(m.group(1)), m.group(2))
    return (10**6, name)


# ---- 4. position-by-position comparison ---------------------------------
rows, notes = [], []
pos_counter = Counter()
for allele in sorted(ndm, key=variant_sort_key):
    rec = ndm[allele]
    seq = rec["seq"]
    variant = allele.replace("bla", "")
    if len(seq) != 270:
        muts = align_mutations(NDM1_REF, seq)
        notes.append(f"{variant}: length {len(seq)} (not 270); gapped alignment -> {';'.join(muts)}")
        for m in muts:
            if not m.startswith("ins") and not m.endswith("del"):
                pos_counter[int(re.search(r"\d+", m).group())] += 1
        rows.append({
            "variant": variant,
            "accession": rec["accession"],
            "n_mutations": len(muts),
            "mutations": ";".join(muts),
            "source": f"NCBI AMRFinderPlus ReferenceGeneCatalog {VER} (protein AMRProt.fa); "
                      f"length {len(seq)} aa, gapped alignment (indel present)",
        })
        continue
    muts = [f"{r}{i}{q}" for i, (r, q) in enumerate(zip(NDM1_REF, seq), 1) if r != q]
    for m in muts:
        pos_counter[int(re.search(r"\d+", m).group())] += 1
    rows.append({
        "variant": variant,
        "accession": rec["accession"],
        "n_mutations": len(muts),
        "mutations": ";".join(muts),
        "source": f"NCBI AMRFinderPlus ReferenceGeneCatalog {VER} (protein AMRProt.fa)",
    })

# ---- 4b. BLDB cross-validation + BLDB-only designations ------------------
import glob
import json

bldb_meta_path = os.path.join(RAW, "bldb_ndm_meta.json")
bldb_agree = bldb_disagree = 0
if os.path.exists(bldb_meta_path):
    bldb_meta = json.load(open(bldb_meta_path))

    def _readseq(p):
        return "".join(l.strip() for l in open(p) if not l.startswith(">")).rstrip("*")

    bldb_seqs = {os.path.basename(p)[:-6]: _readseq(p)
                 for p in glob.glob(os.path.join(RAW, "bldb_seqs", "*.fasta"))}
    by_variant = {r["variant"]: r for r in rows}
    for v, s in sorted(bldb_seqs.items(), key=lambda kv: variant_sort_key("bla" + kv[0])):
        if v not in by_variant:
            continue
        exp = (";".join(align_mutations(NDM1_REF, s)) if len(s) != 270
               else ";".join(f"{a}{i}{b}" for i, (a, b) in enumerate(zip(NDM1_REF, s), 1) if a != b))
        if exp == by_variant[v]["mutations"]:
            bldb_agree += 1
        else:
            bldb_disagree += 1
            print(f"  BLDB/NCBI DISAGREE {v}: BLDB='{exp}' NCBI='{by_variant[v]['mutations']}'")
    print(f"\nBLDB cross-check: {len(bldb_seqs)} sequences, {bldb_agree} agree, "
          f"{bldb_disagree} disagree with NCBI-derived calls")

    # designations BLDB lists that NCBI's catalog does not carry
    for v in sorted(set(bldb_meta) - {r["variant"] for r in rows},
                    key=lambda x: variant_sort_key("bla" + x)):
        m = bldb_meta[v]
        has_any = any([m["genbank_protein"], m["nuccore"], m["pubmed"], m["seq_link"]])
        rows.append({
            "variant": v,
            "accession": "",
            "n_mutations": "",
            "mutations": "",
            "source": ("BLDB (bldb.eu) class B1 table lists this designation but provides no "
                       "sequence, accession or reference; absent from NCBI Reference Gene "
                       "Catalog - substitutions NOT determinable"
                       if not has_any else
                       "BLDB (bldb.eu) only; absent from NCBI Reference Gene Catalog"),
        })
        print(f"  added BLDB-only designation with no sequence: {v}")

rows.sort(key=lambda r: variant_sort_key("bla" + r["variant"]))

os.makedirs(PROC, exist_ok=True)
out = os.path.join(PROC, "ndm_variant_catalog.csv")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["variant", "accession", "n_mutations", "mutations", "source"])
    w.writeheader()
    w.writerows(rows)

# ---- 5. report ----------------------------------------------------------
print(f"\nWrote {out} with {len(rows)} variants")
if notes:
    print("\nNON-270-aa / not aligned:")
    for n in notes:
        print("  " + n)

positions = sorted(pos_counter)
print(f"\nDISTINCT substituted positions: {len(positions)}")
print("  " + ", ".join(str(p) for p in positions))
print("\nMost frequently substituted positions (position: n variants):")
for p, c in pos_counter.most_common(20):
    print(f"  {p}: {c}")

nm = [r["n_mutations"] for r in rows if r["n_mutations"] != ""]
print(f"\nMutation-count distribution: {dict(sorted(Counter(nm).items()))}")

# identical-sequence groups (distinct alleles with same protein)
byseq = {}
for allele, rec in ndm.items():
    byseq.setdefault(rec["seq"], []).append(allele.replace("bla", ""))
dups = {k: v for k, v in byseq.items() if len(v) > 1}
if dups:
    print("\nAlleles sharing an identical protein sequence:")
    for v in dups.values():
        print("  " + ", ".join(sorted(v, key=lambda x: variant_sort_key("bla" + x))))

# save pubmed map for the years step
with open(os.path.join(PROC, "_ndm_pubmed_map.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["variant", "refseq_protein", "genbank_protein", "genbank_nucleotide", "pubmed"])
    for allele in sorted(meta, key=variant_sort_key):
        m = meta[allele]
        w.writerow([allele.replace("bla", ""), m["refseq_protein_accession"],
                    m["genbank_protein_accession"], m["genbank_nucleotide_accession"],
                    m["pubmed_reference"]])
