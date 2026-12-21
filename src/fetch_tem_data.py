"""Download every raw TEM-1 input. Idempotent: existing files are skipped.

    python src/fetch_tem_data.py [--force]

Sources, and why each one:
  UniProt P62593            TEM-1 precursor reference sequence (286 aa).
  NCBI AMRFinderPlus        ReferenceGeneCatalog.txt + AMRProt.fa from
      .../AMRFinderPlus/database/latest/ - the LIVE path. Do NOT use
      .../Antimicrobial_resistance/data/latest/, which is frozen at 2019.
  BLDB (bldb.eu)            class A table + one protein FASTA per TEM allele.
      http only; https does not answer.
  MaveDB API                curated score sets for the Stiffler 2015 (00000086)
      and Firnberg 2014 (00000070) deep mutational scans. Used in place of the
      publisher supplements: Cell is paywalled and PMC's file endpoint is behind
      a proof-of-work bot check, which we do not attempt to defeat.

No personal details are sent; requests identify as a generic client.
"""
import os
import re
import sys
import time
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
UA = "research-data-client"
FORCE = "--force" in sys.argv

NCBI = ("https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/"
        "AMRFinderPlus/database/latest/")
MAVEDB = [
    "00000086-a-1", "00000086-b-1", "00000086-c-1", "00000086-d-1",
    "00000086-e-1", "00000086-f-1", "00000086-g-1",
    "00000070-a-2", "00000070-a-4",
]


def get(url, path, pause=0.0):
    if os.path.exists(path) and os.path.getsize(path) > 0 and not FORCE:
        return False
    os.makedirs(os.path.dirname(path), exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=300) as r:
        data = r.read()
    if not data:
        raise RuntimeError(f"empty response: {url}")
    with open(path, "wb") as fh:
        fh.write(data)
    if pause:
        time.sleep(pause)
    print(f"  fetched {os.path.relpath(path, ROOT)} ({len(data)} B)")
    return True


def bldb_index():
    """Parse the saved class A table into (variant, fasta_path, row fields)."""
    html = open(os.path.join(RAW, "tem_catalog", "bldb_classA.html"),
                encoding="utf8", errors="replace").read()
    strip = lambda s: re.sub(r"\s+", " ", re.sub(r"<[^>]*>", " ", s)).strip()
    rows = []
    for chunk in re.split(r"<tr>", html):
        cells = re.findall(r"<td>(.*?)</td>", chunk, re.S)
        if len(cells) < 12:
            continue
        name = strip(cells[1])
        if not re.match(r"^TEM-\d+$", name):
            continue
        fa = re.search(r'href="(seq_prot/[^"]+)"', cells[7])
        rows.append({
            "variant": name,
            "synonyms": ";".join(strip(cells[2]).split()),
            "protein_accession": strip(cells[4]),
            "nucleotide_accession": strip(cells[5]),
            "bush_jacoby": strip(cells[10]),
            "phenotype": strip(cells[11]),
            "fasta": fa.group(1) if fa else "",
        })
    return rows


def main():
    print("UniProt reference")
    get("https://rest.uniprot.org/uniprotkb/P62593.fasta",
        os.path.join(RAW, "tem1_uniprot.fasta"))

    print("NCBI AMRFinderPlus (live database/latest)")
    for f in ("ReferenceGeneCatalog.txt", "AMRProt.fa", "version.txt"):
        get(NCBI + f, os.path.join(RAW, "tem_catalog", f))

    print("BLDB class A table")
    get("http://bldb.eu/BLDB.php?prot=A",
        os.path.join(RAW, "tem_catalog", "bldb_classA.html"))

    rows = bldb_index()
    import csv
    with open(os.path.join(RAW, "tem_catalog", "bldb_tem_index.csv"), "w",
              newline="", encoding="utf8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"  {len(rows)} TEM rows, {sum(1 for r in rows if r['fasta'])} with a FASTA")

    print("BLDB per-allele protein FASTA")
    n = 0
    for r in rows:
        if not r["fasta"]:
            continue
        dest = os.path.join(RAW, "tem_catalog", "bldb_seq",
                            os.path.basename(r["fasta"]))
        try:
            n += get("http://bldb.eu/" + r["fasta"], dest, pause=0.15)
        except Exception as e:                                   # noqa: BLE001
            print(f"  WARN {r['variant']}: {e}")
    print(f"  {n} newly fetched")

    print("MaveDB score sets")
    for urn in MAVEDB:
        get(f"https://api.mavedb.org/api/v1/score-sets/urn:mavedb:{urn}/scores",
            os.path.join(RAW, "tem", "mavedb", f"{urn}.scores.csv"), pause=0.2)

    print("done")


if __name__ == "__main__":
    main()
