"""Pass 2: project the whole PF00753 alignment onto the columns occupied by NDM-1,
then filter to a usable metallo-beta-lactamase MSA.

Output
  data/proc/msa.npy        uint8 (N, 181) alignment, 0=gap, 1..20 = AAS index+1
  data/proc/msa_meta.json  column -> NDM-1 position (1-indexed) mapping, row names
"""
import gzip
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1  # noqa: E402

STOCK = "data/raw/pf00753_full.gz"
REF_ROW = "A0AAE4DS29_9ENTR/70-250"
DOM_START = 70  # NDM-1 1-indexed position of first aligned residue
AA2I = {a: i + 1 for i, a in enumerate(AAS)}


def rows():
    with gzip.open(STOCK, "rt", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("#", "//")) or not line.strip():
                continue
            p = line.rstrip("\n").split(None, 1)
            if len(p) == 2:
                yield p[0], p[1]


def main():
    ref = None
    for name, aln in rows():
        if name == REF_ROW:
            ref = aln
            break
    assert ref is not None, "reference row not found"

    cols = np.array(
        [c for c, ch in enumerate(ref) if ch not in "-." and not ch.islower()]
    )
    recon = "".join(ref[c] for c in cols).upper()
    # Pfam row labels use that accession's own numbering; derive the true offset.
    off = NDM1.find(recon)
    assert off >= 0, f"reference row not a substring of NDM-1:\n{recon}"
    dom_start = off + 1
    ndmpos = list(range(dom_start, dom_start + len(cols)))
    print(
        f"reference row -> {len(cols)} match columns, "
        f"NDM-1 positions {ndmpos[0]}..{ndmpos[-1]} (label said {DOM_START})"
    )
    expect = NDM1[dom_start - 1 : ndmpos[-1]]
    assert recon == expect
    print("reference row reconstructs the NDM-1 domain exactly")

    names, mat = [], []
    n = 0
    for name, aln in rows():
        sub = [aln[c] for c in cols]
        row = np.fromiter((AA2I.get(ch.upper(), 0) for ch in sub), dtype=np.uint8, count=len(cols))
        names.append(name)
        mat.append(row)
        n += 1
        if n % 50000 == 0:
            print(f"  projected {n}", flush=True)
    mat = np.vstack(mat)
    print("raw projected alignment:", mat.shape)

    refvec = np.fromiter((AA2I[c] for c in expect), dtype=np.uint8, count=len(cols))
    cov = (mat > 0).mean(axis=1)
    ident = np.array([(r[(r > 0) & (refvec > 0)] == refvec[(r > 0) & (refvec > 0)]).mean()
                      if ((r > 0) & (refvec > 0)).sum() else 0.0 for r in mat])

    keep = (cov >= 0.8) & (ident >= 0.20)
    print(f"coverage>=0.8 & identity>=0.20 -> {keep.sum()} sequences")
    for lo in [0.2, 0.3, 0.4, 0.5, 0.7, 0.9]:
        print(f"   identity>={lo}: {((cov >= 0.8) & (ident >= lo)).sum()}")

    msa = mat[keep]
    kept_names = [names[i] for i in np.where(keep)[0]]
    os.makedirs("data/proc", exist_ok=True)
    np.save("data/proc/msa.npy", msa)
    np.save("data/proc/msa_ref.npy", refvec)
    with open("data/proc/msa_meta.json", "w") as fh:
        json.dump(
            {
                "ndm_positions": ndmpos,
                "n_seqs": int(keep.sum()),
                "names": kept_names[:2000],
                "identity_to_ndm": [float(x) for x in ident[keep]][:2000],
            },
            fh,
        )
    print(f"saved MSA {msa.shape} -> data/proc/msa.npy")


if __name__ == "__main__":
    main()
