"""Convert ProteinMPNN log-probability outputs into per-substitution scores."""
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1  # noqa: E402

MPNN_AA = "ACDEFGHIKLMNPQRSTVWYX"
ROOT = r"C:/Users/Kitchie Espanto/AppData/Local/Temp/claude/s/978830409875/scratchpad/pmpnn"


def main():
    frames = {}
    for d in sorted(glob.glob(f"{ROOT}/out_*")):
        tag = os.path.basename(d).replace("out_", "")
        f = glob.glob(f"{d}/**/*.npz", recursive=True)
        if not f:
            continue
        z = np.load(f[0])
        lp = z["log_p"][0]  # (238, 21)
        S = z["S"]
        pdbseq = "".join(MPNN_AA[i] for i in S)
        off = NDM1.find(pdbseq)
        assert off >= 0, f"{tag}: chain sequence not found in NDM-1"
        lp = lp - lp[:, : len(AAS)].max(axis=1, keepdims=True)  # stabilise
        rows = []
        for k, aa in enumerate(pdbseq):
            p = off + 1 + k
            wi = MPNN_AA.index(aa)
            for mut in AAS:
                if mut == aa:
                    continue
                rows.append(
                    {"pos": p, "wt": aa, "mut": mut,
                     "score": float(lp[k, MPNN_AA.index(mut)] - lp[k, wi])}
                )
        frames[tag] = pd.DataFrame(rows)
        print(f"{tag:28s} {len(rows)} subs, NDM-1 positions {off+1}..{off+len(pdbseq)}")

    out = None
    for tag, df in frames.items():
        c = df.rename(columns={"score": f"mpnn_{tag}"})
        out = c if out is None else out.merge(c, on=["pos", "wt", "mut"])
    os.makedirs("results/mpnn", exist_ok=True)
    out.to_csv("results/mpnn/mpnn_subs.csv", index=False)
    print(f"\nwrote results/mpnn/mpnn_subs.csv  {out.shape}")
    print(out.drop(columns=["pos", "wt", "mut"]).corr(method="spearman").round(3).to_string())


if __name__ == "__main__":
    main()
