#!/usr/bin/env python3
"""First-report years for NDM alleles, from NCBI records (PubMed + GenBank) and BLDB PMIDs.

Never guesses. Every year emitted is traceable to a PMID publication date or a
GenBank reference/submission date that is quoted in the evidence column.
"""
import csv
import json
import os
import re
import sys
from collections import Counter

RAW, PROC = sys.argv[1], sys.argv[2]

# ---- PubMed publication years -------------------------------------------
pm_year, pm_src = {}, {}
res = json.load(open(os.path.join(RAW, "pubmed_summaries.json")))["result"]
for uid in res.get("uids", []):
    rec = res[uid]
    m = re.match(r"(\d{4})", rec.get("pubdate", "") or "")
    if m:
        pm_year[uid] = int(m.group(1))
        pm_src[uid] = rec.get("source", "")

# ---- variant -> PMIDs, from NCBI catalog and BLDB ------------------------
variant_pmids, accession_of = {}, {}
with open(os.path.join(RAW, "ncbi_ReferenceGeneCatalog.txt")) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if not row["allele"].startswith("blaNDM"):
            continue
        v = row["allele"].replace("bla", "")
        variant_pmids.setdefault(v, set()).update(
            x for x in row["pubmed_reference"].split(",") if x.strip().isdigit())
        accession_of[v] = row["genbank_protein_accession"]

bldb = json.load(open(os.path.join(RAW, "bldb_ndm_meta.json")))
for v, m in bldb.items():
    variant_pmids.setdefault(v, set()).update(m["pubmed"])

# ---- parse GenBank flatfile: journal years, submission dates, PMIDs ------
gb = {}
text = open(os.path.join(RAW, "ncbi_efetch_ndm_genbank.gp")).read()
for block in text.split("\nLOCUS ")[0:]:
    acc = re.search(r"^ACCESSION\s+(\S+)", block, re.M)
    if not acc:
        continue
    acc = acc.group(1)
    jyears = [int(y) for y in re.findall(r"^\s+JOURNAL\s+(?!Submitted)(?:.*?)\((\d{4})\)\s*$",
                                        block, re.M)]
    jyears += [int(y) for y in re.findall(r"\((\d{4})\)", " ".join(
        re.findall(r"^\s+JOURNAL\s+(?!Submitted).*$", block, re.M)))]
    sub = re.findall(r"Submitted \((\d{2})-([A-Z]{3})-(\d{4})\)", block)
    pmids = re.findall(r"^\s+PUBMED\s+(\d+)", block, re.M)
    entry = {
        "journal_years": sorted(set(jyears)),
        "submit_years": sorted({int(s[2]) for s in sub}),
        "pmids": pmids,
    }
    gb[acc] = entry
    ver = re.search(r"^VERSION\s+(\S+)", block, re.M)
    if ver:
        gb[ver.group(1)] = entry          # accession.version form
    gb[acc.split(".")[0]] = entry         # bare accession form


def vkey(name):
    m = re.match(r"NDM-(\d+)([a-z]*)", name)
    return (int(m.group(1)), m.group(2)) if m else (10**6, name)


rows = []
for v in sorted(variant_pmids, key=vkey):
    acc = accession_of.get(v, "")
    g = gb.get(acc) or gb.get(acc.split(".")[0]) or {}
    pmids = set(variant_pmids[v]) | set(g.get("pmids", []))

    cands = []  # (year, evidence string, rank) - rank 0 = literature, 1 = deposit
    for p in sorted(pmids):
        if p in pm_year:
            cands.append((pm_year[p], f"PMID {p} ({pm_src.get(p,'')} {pm_year[p]})", 0))
    for y in g.get("journal_years", []):
        cands.append((y, f"GenBank {acc} JOURNAL reference year {y}", 0))
    for y in g.get("submit_years", []):
        cands.append((y, f"GenBank {acc} direct submission {y} (deposit date, not publication)", 1))

    if not cands:
        rows.append({"variant": v, "first_year": "",
                     "evidence": ("no PubMed reference and no dated GenBank record available"
                                  if not acc else f"GenBank {acc}: no dated reference found")})
        continue

    lit = [c for c in cands if c[2] == 0]
    pool = lit if lit else cands
    year = min(c[0] for c in pool)
    ev = "; ".join(dict.fromkeys(c[1] for c in sorted(pool) if c[0] == year))
    if not lit:
        ev = "EARLIEST DEPOSIT ONLY - " + ev
    rows.append({"variant": v, "first_year": year, "evidence": ev})

out = os.path.join(PROC, "ndm_variant_years.csv")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["variant", "first_year", "evidence"])
    w.writeheader()
    w.writerows(rows)

have = [r for r in rows if r["first_year"] != ""]
litn = [r for r in have if not r["evidence"].startswith("EARLIEST DEPOSIT ONLY")]
print(f"Wrote {out}")
print(f"  variants listed:            {len(rows)}")
print(f"  with a year established:    {len(have)}")
print(f"    from literature (PMID/journal): {len(litn)}")
print(f"    from GenBank deposit date only: {len(have)-len(litn)}")
print(f"  no year obtainable:         {len(rows)-len(have)}")
print("\nYear distribution:", dict(sorted(Counter(r["first_year"] for r in have).items())))
print("\nSample:")
for r in rows[:6]:
    print(f"  {r['variant']:9s} {str(r['first_year']):6s} {r['evidence'][:88]}")
