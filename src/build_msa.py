"""Locate NDM-1 inside the Pfam PF00753 (Lactamase_B) full alignment and carve out
a focused metallo-beta-lactamase sub-alignment for profile / DCA modelling.

Pass 1: stream the Stockholm file, ungap every row, find rows containing NDM-1
        signature peptides, and score every row's 4-mer similarity to NDM-1.
Pass 2: re-stream and keep the rows above a similarity cutoff.
"""
import gzip
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from common import NDM1  # noqa: E402

STOCK = "data/raw/pf00753_full.gz"
OUT = "data/proc"
SIG = ["SHSAPDS", "GGCLIKD", "AHQDKMGG"]  # distinctive NDM-1 peptides
K = 4


def kmers(s, k=K):
    return {s[i : i + k] for i in range(len(s) - k + 1)}


def rows():
    with gzip.open(STOCK, "rt", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("#", "//")) or not line.strip():
                continue
            p = line.rstrip("\n").split(None, 1)
            if len(p) == 2:
                yield p[0], p[1]


def main():
    ref_k = kmers(NDM1)
    exact, sims, names = [], [], []
    n = 0
    for name, aln in rows():
        un = aln.replace("-", "").replace(".", "").upper()
        n += 1
        if any(sig in un for sig in SIG):
            exact.append((name, un, sum(1 for s in SIG if s in un)))
        inter = len(ref_k & kmers(un))
        sims.append(inter / max(len(ref_k | kmers(un)), 1))
        names.append(name)
        if n % 50000 == 0:
            print(f"  scanned {n}", flush=True)
    sims = np.array(sims)
    print(f"scanned {n} rows")
    print(f"rows containing an NDM signature peptide: {len(exact)}")
    for nm, un, c in sorted(exact, key=lambda x: -x[2])[:5]:
        print(f"   {nm}  sigs={c}  len={len(un)}")

    order = np.argsort(-sims)
    print("\ntop 10 by 4-mer Jaccard to NDM-1:")
    for i in order[:10]:
        print(f"   {names[i]:35s} {sims[i]:.3f}")

    os.makedirs(OUT, exist_ok=True)
    np.save(f"{OUT}/pfam_sims.npy", sims)
    with open(f"{OUT}/pfam_names.json", "w") as fh:
        json.dump(names, fh)
    with open(f"{OUT}/pfam_ndm_hits.json", "w") as fh:
        json.dump([{"name": nm, "seq": un, "nsig": c} for nm, un, c in exact], fh)
    print(f"\nsaved similarity vector and {len(exact)} signature hits")


if __name__ == "__main__":
    main()
