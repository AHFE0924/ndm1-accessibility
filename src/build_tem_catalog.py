"""Build data/proc/tem1_variant_catalog.csv - the clinically observed TEM alleles.

Substitutions are NOT taken from any prose allele table. They are derived by
aligning each allele's PROTEIN SEQUENCE to TEM-1, independently from two
sources, and the two calls are then compared allele by allele:

  NCBI AMRFinderPlus Reference Gene Catalog + AMRProt.fa (live database/latest)
  BLDB (bldb.eu) class A table + one protein FASTA per allele

Positions are reported in BOTH conventions:
  `mutations`      ABLER/Ambler numbering - the clinical convention, and the
                   same `pos` convention as data/proc/tem1_fitness.csv
  `mutations_seq`  sequential numbering of the 286-aa TEM-1 precursor

Every substitution is self-validating: the WT letter is read off the TEM-1
reference at that position by construction, so a numbering error cannot produce
a plausible-looking row.
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tem_align import call_variants, fmt
from tem_common import TEM1

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw", "tem_catalog")
OUT = os.path.join(ROOT, "data", "proc", "tem1_variant_catalog.csv")

HEADER_NOTE = [
    "# Clinically observed TEM beta-lactamase alleles and their substitutions.",
    "# mutations     = ABLER (Ambler) class A numbering - same convention as tem1_fitness.csv `pos`.",
    "# mutations_seq = sequential numbering of the 286-aa TEM-1 precursor (UniProt P62593).",
    "#                 ambler = seq+2 (1-236), +3 (237-249), +4 (250-286); ABL 239/253 absent in TEM.",
    "# Substitutions derived by aligning each allele's protein sequence to TEM-1,",
    "# independently from NCBI AMRFinderPlus and from BLDB; `concordant` compares the two.",
    "# source: ncbi | bldb | both.  indels listed separately, not folded into n_mutations.",
]


def read_fasta(path):
    name, buf, out = None, [], {}
    with open(path, encoding="utf8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf)
                name, buf = line[1:], []
            else:
                buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def ncbi_sequences():
    """allele -> (sequence, refseq protein accession)"""
    seqs = {}
    for hdr, s in read_fasta(os.path.join(RAW, "AMRProt.fa")).items():
        parts = hdr.split("|")
        if len(parts) > 3 and parts[3].startswith("blaTEM-"):
            seqs[parts[3].replace("bla", "")] = (s, parts[0])
    return seqs


def ncbi_meta():
    meta = {}
    with open(os.path.join(RAW, "ReferenceGeneCatalog.txt"), encoding="utf8",
              errors="replace") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("gene_family") == "blaTEM" and row.get("allele", "").startswith("blaTEM-"):
                meta[row["allele"].replace("bla", "")] = row
    return meta


def bldb_sequences():
    seqs = {}
    d = os.path.join(RAW, "bldb_seq")
    if not os.path.isdir(d):
        return seqs
    for fn in os.listdir(d):
        for hdr, s in read_fasta(os.path.join(d, fn)).items():
            name = fn.replace("A-", "").replace("-prot.fasta", "")
            seqs[name] = (s, hdr.split("|")[3] if len(hdr.split("|")) > 3 else "")
    return seqs


def bldb_meta():
    p = os.path.join(RAW, "bldb_tem_index.csv")
    if not os.path.exists(p):
        return {}
    with open(p, newline="", encoding="utf8") as fh:
        return {r["variant"]: r for r in csv.DictReader(fh)}


def main():
    nseq, nmeta = ncbi_sequences(), ncbi_meta()
    bseq, bmeta = bldb_sequences(), bldb_meta()
    names = sorted(set(nseq) | set(bseq) | set(bmeta),
                   key=lambda v: int(v.split("-")[1]))

    rows, disagree, nonref = [], [], []
    for v in names:
        calls = {}
        for src, table in (("ncbi", nseq), ("bldb", bseq)):
            if v in table:
                subs, ind = call_variants(table[v][0])
                calls[src] = (fmt(subs), fmt(subs, "pos_seq"), ";".join(ind), subs)

        if not calls:                       # listed by BLDB but no sequence published
            nonref.append(v)
            rows.append({"variant": v, "accession": "", "n_mutations": "",
                         "mutations": "", "mutations_seq": "", "indels": "",
                         "source": "bldb_listed_no_sequence", "concordant": "",
                         "n_sources": 0})
        else:
            pick = calls.get("ncbi") or calls["bldb"]
            if len(calls) == 2:
                conc = "yes" if calls["ncbi"][0] == calls["bldb"][0] else "no"
                if conc == "no":
                    disagree.append((v, calls["ncbi"][0], calls["bldb"][0]))
            else:
                conc = "single_source"
            rows.append({
                "variant": v,
                "accession": (nseq.get(v) or bseq.get(v))[1],
                "n_mutations": len(pick[3]),
                "mutations": pick[0],
                "mutations_seq": pick[1],
                "indels": pick[2],
                "source": "both" if len(calls) == 2 else list(calls)[0],
                "concordant": conc,
                "n_sources": len(calls),
            })

        r = rows[-1]
        m, b = nmeta.get(v, {}), bmeta.get(v, {})
        r["product_name"] = m.get("product_name", "")
        r["subclass"] = m.get("subclass", "")
        r["bush_jacoby"] = b.get("bush_jacoby", "")
        r["phenotype"] = b.get("phenotype", "")
        r["synonyms"] = b.get("synonyms", "")
        r["pubmed"] = m.get("pubmed_reference", "")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    cols = ["variant", "accession", "n_mutations", "mutations", "mutations_seq",
            "indels", "source", "n_sources", "concordant", "bush_jacoby",
            "phenotype", "subclass", "synonyms", "product_name", "pubmed"]
    with open(OUT, "w", newline="", encoding="utf8") as fh:
        for line in HEADER_NOTE:
            fh.write(line + "\n")
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    seqd = [r for r in rows if r["n_sources"]]
    both = [r for r in seqd if r["source"] == "both"]
    subs = set()
    for r in seqd:
        subs.update(x for x in r["mutations"].split(";") if x)
    print(f"wrote {OUT}")
    print(f"  {len(rows)} alleles listed; {len(seqd)} with a published sequence")
    print(f"    NCBI only {sum(1 for r in seqd if r['source']=='ncbi')}, "
          f"BLDB only {sum(1 for r in seqd if r['source']=='bldb')}, both {len(both)}")
    print(f"    concordant where both: {sum(1 for r in both if r['concordant']=='yes')}/{len(both)}")
    print(f"  {len(subs)} distinct substitutions at "
          f"{len({int(s[1:-1]) for s in subs})} distinct ABL positions")
    print(f"  alleles carrying an indel: {[r['variant'] for r in seqd if r['indels']]}")
    print(f"  listed without a sequence ({len(nonref)}): {', '.join(nonref)}")
    if disagree:
        print(f"  NCBI/BLDB disagreements ({len(disagree)}):")
        for v, a, b in disagree:
            print(f"    {v}: ncbi={a}  bldb={b}")


if __name__ == "__main__":
    main()
