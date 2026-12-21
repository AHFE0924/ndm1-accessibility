#!/usr/bin/env python3
"""Real-world ISOLATE COLLECTION DATES for NDM beta-lactamase alleles.

Deposit dates are upper bounds and useless for a temporal holdout. This script
builds the best available lower-bound-free estimate of when each allele was
actually *sampled*, from two independent primary sources:

  (A) GenBank /collection_date on the source feature of the record that defines
      the allele (the "type isolate" of the naming paper).  Protein flatfiles
      (.gp) carry the source qualifiers inherited from the parent nucleotide
      record; when the protein record lacks them we follow DBSOURCE to the
      nucleotide accession and read /collection_date there, and fall back to the
      linked BioSample's collection_date attribute.

  (B) NCBI Pathogen Detection.  Every organism group publishes a per-isolate
      metadata table on the FTP site carrying both `collection_date` and
      `AMR_genotypes` (AMRFinderPlus calls).  Streaming those tables and keeping
      only rows that mention blaNDM gives, for each allele, the earliest
      collection date and the isolate count across all of NCBI's surveillance
      corpus -- far more isolates than the naming paper alone.

The two are merged by taking the earliest *credible* date.  Nothing is ever
inferred from a deposit/submission date: a row whose only date is a deposit date
is emitted with an explicit "DEPOSIT ONLY - " prefix, and a row with no isolate
date at all is emitted with an empty date.

Usage
-----
    python src/build_collection_dates.py RAW PROC [stages]

    stages: comma-separated subset of {pd,gb,merge}; default "pd,gb,merge".
            `pd` streams ~10 GB from the NCBI FTP site (filtered on the fly,
            nothing that big is written to disk) and takes ~20-40 min.
            Re-running with the cache present skips the download.

Politeness: E-utilities calls are serialised at <=3 req/s with a tool= tag and
no personal contact details.  FTP streaming uses at most PD_WORKERS (4)
concurrent connections.
"""
from __future__ import annotations

import concurrent.futures as cf
import csv
import gzip
import io
import json
import os
import re
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter

TOOL = "ndm-collection-dates"          # NCBI tool tag; deliberately no e-mail
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
PD_FTP = "https://ftp.ncbi.nlm.nih.gov/pathogen/Results"
UA = f"{TOOL}/1.0 (python-urllib)"

# Earliest collection year that is biologically credible for any blaNDM allele.
# Literature-anchored: the blaNDM-1 index isolate (K. pneumoniae KP-05-506) was
# collected in Dec 2006 / Jan 2007 (Yong et al., AAC 2009, PMID 19770275), and no
# retrospective screen has credibly dated a blaNDM-positive isolate earlier.
# Pathogen Detection metadata carries obvious data-entry errors (1900, 1905, 1943,
# and ranges such as "2003/2009") which this floor removes. Every rejected record
# is counted and reported, never silently dropped.
DATE_FLOOR = 2006

# A Pathogen Detection "earliest" that sits this many years or more before the
# second-earliest isolate of the same allele rests on a single metadata entry and
# is flagged in the evidence column so downstream analysis can sensitivity-test
# it. It is NOT dropped: some of these are genuine retrospective detections.
LONE_EARLY_GAP_YEARS = 3

# Gram-positive / acid-fast / fungal groups: no blaNDM has ever been reported in
# these, and their tables are large. Skipped to keep the download honest-sized.
SKIP_PREFIX = (
    "Bacillus", "Candidozyma", "Clostridi", "Corynebacterium", "Enterococcus",
    "Listeria", "Mycobacter", "Mycoplasmoides", "Staphylococcus",
    "Streptococcus", "Treponema",
)

PD_WORKERS = 4
ALLELE_RE = re.compile(r"blaNDM-\d+[a-z]?")
_throttle = threading.Lock()
_last_call = [0.0]


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def vkey(name: str):
    m = re.match(r"NDM-(\d+)([a-z]*)$", name)
    return (int(m.group(1)), m.group(2)) if m else (10 ** 6, name)


def eutils(endpoint: str, **params) -> bytes:
    """One E-utilities call, globally rate-limited to <=3/s."""
    params.setdefault("tool", TOOL)
    url = f"{EUTILS}/{endpoint}?" + urllib.parse.urlencode(params)
    for attempt in range(4):
        with _throttle:
            gap = time.time() - _last_call[0]
            if gap < 0.34:
                time.sleep(0.34 - gap)
            _last_call[0] = time.time()
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=120) as fh:
                return fh.read()
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if attempt == 3:
                print(f"    ! {endpoint} failed: {exc}", file=sys.stderr)
                return b""
            time.sleep(2 ** attempt)
    return b""


def http_text(url: str, timeout: int = 120) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        return fh.read().decode("utf-8", "replace")


MONTHS = {m: i for i, m in enumerate(
    "JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC".split(), 1)}


def iso_date(raw: str) -> str:
    """Normalise a GenBank/BioSample collection_date to ISO.

    Accepts 2013, 2013-05, 2013-05-21, 09-Jan-2007, Jan-2007, 2013/2014 (range
    -> earliest end), 21-Jan-2007/23-Jan-2007. Returns "" if unparseable.
    """
    if not raw:
        return ""
    raw = raw.strip().strip('"')
    if raw.lower() in {"missing", "not collected", "not applicable", "unknown",
                       "na", "n/a", "null", "not provided", "restricted access"}:
        return ""
    if "/" in raw:                                   # date range
        parts = [iso_date(p) for p in raw.split("/")]
        parts = [p for p in parts if p]
        return min(parts) if parts else ""
    m = re.match(r"^(\d{4})-(\d{2})-(\d{2})", raw)
    if m:
        return f"{m.group(1)}-{m.group(2)}-{m.group(3)}"
    m = re.match(r"^(\d{4})-(\d{2})$", raw)
    if m:
        return raw
    m = re.match(r"^(\d{4})$", raw)
    if m:
        return raw
    m = re.match(r"^(\d{1,2})-([A-Za-z]{3})-(\d{4})$", raw)
    if m and m.group(2).upper() in MONTHS:
        return f"{m.group(3)}-{MONTHS[m.group(2).upper()]:02d}-{int(m.group(1)):02d}"
    m = re.match(r"^([A-Za-z]{3})-(\d{4})$", raw)
    if m and m.group(1).upper() in MONTHS:
        return f"{m.group(2)}-{MONTHS[m.group(1).upper()]:02d}"
    m = re.match(r"^(\d{4})-([A-Za-z]{3})$", raw)
    if m and m.group(2).upper() in MONTHS:
        return f"{m.group(1)}-{MONTHS[m.group(2).upper()]:02d}"
    return ""


def credible(iso: str) -> bool:
    return bool(iso) and int(iso[:4]) >= DATE_FLOOR


# --------------------------------------------------------------------------
# source A: GenBank records
# --------------------------------------------------------------------------
def parse_flatfile(path: str) -> dict:
    """accession -> {collection_date, geo, dbsource_nuc} from a .gp/.gb flatfile."""
    out = {}
    if not os.path.exists(path):
        return out
    text = open(path, encoding="utf-8", errors="replace").read()
    for block in text.split("\nLOCUS "):
        acc = re.search(r"^ACCESSION\s+(\S+)", block, re.M)
        if not acc:
            continue
        cd = re.search(r'/collection_date="([^"]+)"', block)
        geo = re.search(r'/(?:geo_loc_name|country)="([^"]+)"', block)
        dbs = re.search(r"^DBSOURCE\s+(?:\w+\s+)?accession\s+(\S+)", block, re.M)
        entry = {
            "collection_date": cd.group(1) if cd else "",
            "geo": geo.group(1) if geo else "",
            "nuc": dbs.group(1) if dbs else "",
        }
        for key in {acc.group(1), acc.group(1).split(".")[0]}:
            out[key] = entry
        ver = re.search(r"^VERSION\s+(\S+)", block, re.M)
        if ver:
            out[ver.group(1)] = entry
    return out


def nuc_collection_date(nuc_acc: str) -> tuple:
    """(iso_date, geo, how) for a nucleotide accession.

    Fetches only the first base of the record so a 5 Mb chromosome costs the same
    as a 3 kb plasmid; GenBank still emits the full header and source feature.
    Falls back to the linked BioSample.
    """
    raw = eutils("efetch.fcgi", db="nuccore", id=nuc_acc, rettype="gb",
                 retmode="text", seq_start=1, seq_stop=1).decode("utf-8", "replace")
    cd = re.search(r'/collection_date="([^"]+)"', raw)
    geo = re.search(r'/(?:geo_loc_name|country)="([^"]+)"', raw)
    if cd:
        return iso_date(cd.group(1)), (geo.group(1) if geo else ""), f"nuccore {nuc_acc}"
    bs = (re.search(r'/db_xref="BioSample:(\S+?)"', raw)
          or re.search(r"^\s*(?:DBLINK\s+)?BioSample:\s*(SAM\w+)", raw, re.M))
    if not bs:
        link = eutils("elink.fcgi", dbfrom="nuccore", db="biosample",
                      id=nuc_acc, retmode="json")
        try:
            sets = json.loads(link or b"{}")["linksets"][0].get("linksetdbs", [])
            ids = [i for s in sets if s.get("dbto") == "biosample" for i in s["links"]]
        except Exception:
            ids = []
        if not ids:
            return "", (geo.group(1) if geo else ""), ""
        bs_uid = ids[0]
    else:
        bs_uid = bs.group(1)
    xml = eutils("efetch.fcgi", db="biosample", id=bs_uid,
                 rettype="full", retmode="xml").decode("utf-8", "replace")
    acc = re.search(r'accession="(SAM[A-Z0-9]+)"', xml)
    bsa = acc.group(1) if acc else str(bs_uid)
    m = re.search(r'attribute_name="collection[_ ]date"[^>]*>([^<]+)<', xml, re.I)
    if not m:
        m = re.search(r'harmonized_name="collection_date"[^>]*>([^<]+)<', xml, re.I)
    if m:
        g = re.search(r'attribute_name="geo_loc_name"[^>]*>([^<]+)<', xml, re.I)
        return iso_date(m.group(1)), (g.group(1) if g else ""), f"BioSample {bsa}"
    return "", (geo.group(1) if geo else ""), ""


def bldb_nuccore(raw_dir: str) -> dict:
    """variant -> extra nucleotide accessions curated by BLDB (often a different,
    sometimes richer, deposit than the one NCBI picks as the allele reference)."""
    path = os.path.join(raw_dir, "ndm_catalog", "bldb_ndm_meta.json")
    if not os.path.exists(path):
        return {}
    meta = json.load(open(path))
    return {v: [a for a in m.get("nuccore", []) if a] for v, m in meta.items()}


def stage_genbank(raw_dir: str, variants: dict) -> dict:
    """variant -> {date, geo, evidence} from GenBank. Cached as JSON."""
    cache = os.path.join(raw_dir, "ndm_catalog", "ndm_genbank_collection_dates.json")
    cached = json.load(open(cache)) if os.path.exists(cache) else {}
    bldb = bldb_nuccore(raw_dir)

    flat = {}
    cat_dir = os.path.join(raw_dir, "ndm_catalog")
    for name in sorted(os.listdir(cat_dir)) if os.path.isdir(cat_dir) else []:
        if name.endswith((".gp", ".gb", ".gbk", ".genbank")):
            flat.update(parse_flatfile(os.path.join(cat_dir, name)))

    out, n_local, n_fetch = {}, 0, 0
    for v in sorted(variants, key=vkey):
        acc = variants[v]
        e = (flat.get(acc) or flat.get(acc.split(".")[0]) or {}) if acc else {}
        hits = []
        iso = iso_date(e.get("collection_date", ""))
        if iso:
            hits.append({"date": iso, "geo": e.get("geo", ""),
                         "evidence": f'GenBank {acc} '
                                     f'/collection_date="{e["collection_date"]}"'})
            n_local += 1

        # Other nucleotide deposits of the same allele worth checking: the one
        # the reference protein came from, and whatever BLDB curated. Both are
        # tried even when the flatfile already gave a date, because we want the
        # earliest isolate, not merely the first one NCBI happens to index.
        tries = []
        if e.get("nuc"):
            tries.append((e["nuc"], f"via reference protein {acc}"))
        for b in bldb.get(v, []):
            if b.split(".")[0] not in {t[0].split(".")[0] for t in tries}:
                tries.append((b, "BLDB-curated deposit"))

        for nuc, how_src in tries:
            key = f"{v}|{nuc}"
            if key in cached:                              # includes negatives
                rec = cached[key]
            else:
                d, geo, how = nuc_collection_date(nuc)
                n_fetch += 1
                rec = {"date": d, "geo": geo,
                       "evidence": (f"GenBank {how} /collection_date ({how_src})"
                                    if d else "")}
                cached[key] = rec
                if n_fetch % 10 == 0:
                    json.dump(cached, open(cache, "w"), indent=1, sort_keys=True)
                    print(f"    ... {n_fetch} nucleotide records fetched", flush=True)
            if rec["date"]:
                hits.append(rec)
        if hits:
            out[v] = min(hits, key=lambda r: r["date"])

    json.dump(cached, open(cache, "w"), indent=1, sort_keys=True)
    print(f"  GenBank: {n_local} from local flatfiles, {n_fetch} nuccore/BioSample fetches, "
          f"{len([1 for r in out.values() if r['date']])} dated")
    return {k: v for k, v in out.items() if v["date"]}


# --------------------------------------------------------------------------
# source B: NCBI Pathogen Detection
# --------------------------------------------------------------------------
def pd_organisms() -> list:
    html = http_text(PD_FTP + "/")
    orgs = sorted({m for m in re.findall(r'href="([A-Za-z_0-9]+)/"', html)})
    return [o for o in orgs
            if o != "BioProject_Hierarchy" and not o.startswith(SKIP_PREFIX)]


def pd_latest_snapshot(org: str) -> str:
    html = http_text(f"{PD_FTP}/{org}/", timeout=60)
    snaps = re.findall(r'href="(PDG\d+\.\d+)/"', html)
    if not snaps:
        return ""
    return max(snaps, key=lambda s: int(s.split(".")[1]))


def pd_scan_organism(org: str) -> tuple:
    """Stream one organism's metadata table, keep only blaNDM rows."""
    snap = pd_latest_snapshot(org)
    if not snap:
        return org, "", []
    url = f"{PD_FTP}/{org}/{snap}/Metadata/{snap}.metadata.tsv"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    rows, header = [], None
    with urllib.request.urlopen(req, timeout=1800) as resp:
        stream = io.TextIOWrapper(resp, encoding="utf-8", errors="replace",
                                  newline="")
        for line in stream:
            if header is None:
                header = line.rstrip("\r\n").split("\t")
                continue
            if "blaNDM" not in line:
                continue
            rows.append(line.rstrip("\r\n").split("\t"))
    if header is None:
        return org, snap, []
    ci = {n.lstrip("#"): i for i, n in enumerate(header)}
    keep = ("biosample_acc", "asm_acc", "target_acc", "collection_date",
            "geo_loc_name", "scientific_name", "AMR_genotypes")
    out = []
    for f in rows:
        if len(f) < len(header):
            continue
        rec = {k: f[ci[k]] for k in keep if k in ci}
        rec["organism_group"] = org
        rec["snapshot"] = snap
        out.append(rec)
    return org, snap, out


def stage_pathogen_detection(raw_dir: str) -> str:
    """Harvest blaNDM-carrying isolate rows. Returns path to the cached TSV.gz."""
    dest_dir = os.path.join(raw_dir, "ndm_pathogen_detection")
    os.makedirs(dest_dir, exist_ok=True)
    dest = os.path.join(dest_dir, "pd_ndm_isolates.tsv.gz")
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        print(f"  Pathogen Detection: reusing cache {dest}")
        return dest

    orgs = pd_organisms()
    print(f"  Pathogen Detection: scanning {len(orgs)} organism groups "
          f"({PD_WORKERS} concurrent streams)", flush=True)
    cols = ("organism_group", "snapshot", "biosample_acc", "asm_acc", "target_acc",
            "collection_date", "geo_loc_name", "scientific_name", "AMR_genotypes")
    done, total = 0, 0
    tmp = dest + ".part"
    with gzip.open(tmp, "wt", encoding="utf-8", newline="") as out:
        w = csv.DictWriter(out, fieldnames=cols, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        with cf.ThreadPoolExecutor(PD_WORKERS) as pool:
            futs = {pool.submit(pd_scan_organism, o): o for o in orgs}
            for fut in cf.as_completed(futs):
                org = futs[fut]
                done += 1
                try:
                    _, snap, rows = fut.result()
                except Exception as exc:
                    print(f"    ! {org}: {exc}", file=sys.stderr, flush=True)
                    continue
                w.writerows(rows)
                total += len(rows)
                print(f"    [{done:3d}/{len(orgs)}] {org:40s} {snap or '-':20s} "
                      f"{len(rows):6d} blaNDM isolates", flush=True)
    os.replace(tmp, dest)
    print(f"  Pathogen Detection: {total} blaNDM-carrying isolate rows -> {dest}")
    return dest


def pd_aggregate(path: str) -> tuple:
    """allele -> earliest credible date, count, exemplar. Plus QC counters."""
    best, counts, dated = {}, Counter(), Counter()
    rejected, undated = Counter(), Counter()
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            geno = row.get("AMR_genotypes") or ""
            alleles = set()
            for tok in geno.split(","):
                tok = tok.strip()
                if "=" in tok:            # PARTIAL / PARTIAL_END_OF_CONTIG etc.
                    continue
                if ALLELE_RE.fullmatch(tok):
                    alleles.add(tok)
            if not alleles:
                continue
            iso = iso_date(row.get("collection_date", ""))
            for a in alleles:
                v = a.replace("bla", "")
                counts[v] += 1
                if not iso:
                    undated[v] += 1
                    continue
                if not credible(iso):
                    rejected[v] += 1
                    continue
                dated[v] += 1
                cand = {
                    "date": iso,
                    "biosample": row.get("biosample_acc", ""),
                    "geo": row.get("geo_loc_name", ""),
                    "organism": row.get("scientific_name", ""),
                    "snapshot": row.get("snapshot", ""),
                }
                cur = best.get(v)
                if cur is None:
                    best[v] = cand
                elif iso < cur["date"]:
                    cand["second"] = cur["date"]       # old best becomes runner-up
                    best[v] = cand
                elif "second" not in cur or iso < cur["second"]:
                    cur["second"] = iso
    # How isolated is each allele's earliest record?
    for v, b in best.items():
        second = b.get("second", "")
        b["lone_early"] = bool(
            second and int(second[:4]) - int(b["date"][:4]) >= LONE_EARLY_GAP_YEARS)
    return best, counts, dated, rejected, undated


# --------------------------------------------------------------------------
# merge
# --------------------------------------------------------------------------
def read_catalog(proc_dir: str, raw_dir: str) -> tuple:
    cat = {}
    with open(os.path.join(proc_dir, "ndm_variant_catalog.csv"), newline="") as fh:
        for row in csv.DictReader(fh):
            cat[row["variant"]] = row["accession"]
    gb_acc = {}
    rg = os.path.join(raw_dir, "ndm_catalog", "ncbi_ReferenceGeneCatalog.txt")
    if os.path.exists(rg):
        with open(rg, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["allele"].startswith("blaNDM"):
                    gb_acc[row["allele"].replace("bla", "")] = \
                        row["genbank_protein_accession"]
    return cat, gb_acc


def read_deposit_years(proc_dir: str) -> dict:
    path = os.path.join(proc_dir, "ndm_variant_years.csv")
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            out[row["variant"]] = row
    return out


def main() -> None:
    raw_dir, proc_dir = sys.argv[1], sys.argv[2]
    stages = set((sys.argv[3] if len(sys.argv) > 3 else "pd,gb,merge").split(","))

    catalog, gb_acc = read_catalog(proc_dir, raw_dir)
    print(f"Catalog: {len(catalog)} NDM alleles")

    gb = {}
    if "gb" in stages:
        print("[A] GenBank type-isolate collection dates")
        gb = stage_genbank(raw_dir, {v: gb_acc.get(v, "") for v in catalog})

    pd_best, pd_counts, pd_dated, pd_rej, pd_undated = {}, Counter(), Counter(), Counter(), Counter()
    if "pd" in stages or "merge" in stages:
        print("[B] NCBI Pathogen Detection isolate metadata")
        pd_path = stage_pathogen_detection(raw_dir)
        pd_best, pd_counts, pd_dated, pd_rej, pd_undated = pd_aggregate(pd_path)
        print(f"  alleles seen in Pathogen Detection: {len(pd_counts)}; "
              f"with a credible date: {len(pd_best)}; "
              f"records rejected by the {DATE_FLOOR} floor: {sum(pd_rej.values())}; "
              f"records with no date: {sum(pd_undated.values())}")

    if "merge" not in stages:
        return

    print("[C] merge")
    deposits = read_deposit_years(proc_dir)
    rows, n_real, n_deposit, n_none, n_late = [], 0, 0, 0, 0
    for v in sorted(catalog, key=vkey):
        cands = []                      # (iso_date, evidence, source_accession)
        if v in gb:
            g = gb[v]
            cands.append((g["date"],
                          g["evidence"] + (f' [{g["geo"]}]' if g.get("geo") else ""),
                          gb_acc.get(v, catalog[v])))
        if v in pd_best:
            p = pd_best[v]
            where = ", ".join(x for x in (p["organism"],
                                          p["geo"] if p["geo"] != "NULL" else "") if x)
            cands.append((p["date"],
                          f"NCBI Pathogen Detection isolate table {p['snapshot']}: "
                          f"BioSample {p['biosample']} collection_date={p['date']}"
                          + (f" [{where}]" if where else "")
                          + f"; earliest of {pd_dated.get(v, 0)} dated / "
                            f"{pd_counts.get(v, 0)} total isolates with an exact "
                            f"bla{v} call"
                          + (f"; CAUTION lone early record, next-earliest isolate "
                             f"is {p.get('second', '?')}" if p.get("lone_early") else ""),
                          p["biosample"] or p["snapshot"]))

        n_iso = pd_counts.get(v, 0) or (1 if v in gb else 0)

        if cands:
            cands.sort(key=lambda c: c[0])
            date, ev, acc = cands[0]
            for other in cands[1:]:
                ev += f" || also {other[1]}"
            # Internal consistency: a genuine first-isolate date cannot postdate
            # the paper that named the allele. When it does, the surveillance
            # corpus simply never sequenced the original isolate, so this date is
            # a LATE lower bound on emergence, not the emergence date itself.
            lit = deposits.get(v, {}).get("first_year", "")
            if lit and str(lit).isdigit() and int(date[:4]) > int(lit):
                ev += (f" || NOTE date postdates the {lit} first report of this "
                       f"allele, so it is a late lower bound on emergence, not "
                       f"the emergence date")
                n_late += 1
            rows.append({"variant": v, "earliest_collection_date": date,
                         "n_isolates": n_iso, "source_accession": acc,
                         "evidence": ev})
            n_real += 1
            continue

        dep = deposits.get(v, {})
        dep_year = dep.get("first_year", "")
        dep_ev = dep.get("evidence", "").replace("EARLIEST DEPOSIT ONLY - ", "")
        base = (f"no /collection_date on any GenBank deposit for this allele and "
                f"no dated Pathogen Detection isolate "
                f"({pd_counts.get(v, 0)} PD isolates, "
                f"{pd_undated.get(v, 0)} of them undated)")
        if dep_year:
            rows.append({"variant": v, "earliest_collection_date": "",
                         "n_isolates": n_iso,
                         "source_accession": gb_acc.get(v, catalog[v]),
                         "evidence": f"DEPOSIT ONLY - {base}; first-report year "
                                     f"{dep_year} from {dep_ev}"})
            n_deposit += 1
        else:
            rows.append({"variant": v, "earliest_collection_date": "",
                         "n_isolates": n_iso,
                         "source_accession": gb_acc.get(v, catalog[v]),
                         "evidence": base})
            n_none += 1

    out = os.path.join(proc_dir, "ndm_collection_dates.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["variant", "earliest_collection_date",
                                           "n_isolates", "source_accession", "evidence"])
        w.writeheader()
        w.writerows(rows)

    years = Counter(r["earliest_collection_date"][:4]
                    for r in rows if r["earliest_collection_date"])
    print(f"\nWrote {out}")
    print(f"  alleles: {len(rows)}")
    print(f"  REAL isolate collection date:  {n_real}")
    print(f"  deposit-date fallback only:    {n_deposit}")
    print(f"  nothing at all:                {n_none}")
    print(f"  of the real dates, postdating the allele's own first report "
          f"(late lower bound, not an emergence date): {n_late}")
    print(f"  year range: {min(years) if years else '-'}..{max(years) if years else '-'}")
    print("  year histogram:", dict(sorted(years.items())))

    # Temporal-holdout feasibility: for each candidate freeze year, how many
    # alleles sit on each side of the cut. A usable split needs a decent count
    # both before (training) and after (held-out) the freeze.
    if years:
        dated_years = sorted(int(y) for y in years.elements())
        print("\n  Temporal-holdout feasibility (alleles with a real collection date):")
        print("    freeze   <=freeze   >freeze")
        for cut in range(min(dated_years), max(dated_years)):
            before = sum(1 for y in dated_years if y <= cut)
            after = len(dated_years) - before
            print(f"    {cut}       {before:4d}      {after:4d}")


if __name__ == "__main__":
    main()
