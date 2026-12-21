"""Substitution-matrix, biophysical and structural baselines, plus a faithful
reimplementation of the original NDMGNN biophysical propensity score."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1  # noqa: E402

KD = {  # Kyte-Doolittle hydropathy
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
VOL = {  # residue volume, Angstrom^3
    "A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5, "Q": 143.8,
    "E": 138.4, "G": 60.1, "H": 153.2, "I": 166.7, "L": 166.7, "K": 168.6,
    "M": 162.9, "F": 189.9, "P": 112.7, "S": 89.0, "T": 116.1, "W": 227.8,
    "Y": 193.6, "V": 140.0,
}
CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1, "H": 0.1}

# --- original NDMGNN biophysics tables (verbatim from jupnb) -----------------
FLEX = {
    "A": 0.360, "R": 0.530, "N": 0.460, "D": 0.510, "C": 0.350, "Q": 0.490,
    "E": 0.500, "G": 0.540, "H": 0.320, "I": 0.460, "L": 0.370, "K": 0.470,
    "M": 0.300, "F": 0.310, "P": 0.510, "S": 0.510, "T": 0.440, "W": 0.310,
    "Y": 0.420, "V": 0.390,
}
SURF = {
    "R": 1.0, "K": 1.0, "D": 0.9, "E": 0.9, "N": 0.8, "Q": 0.8, "H": 0.7,
    "S": 0.7, "T": 0.7, "P": 0.6, "G": 0.5, "A": 0.4, "V": 0.3, "L": 0.3,
    "I": 0.2, "M": 0.3, "F": 0.2, "Y": 0.4, "W": 0.2, "C": 0.1,
}
LOOP = {
    "P": 1.0, "G": 0.9, "N": 0.8, "D": 0.7, "S": 0.7, "K": 0.6, "R": 0.5,
    "E": 0.5, "Q": 0.5, "H": 0.5, "T": 0.4, "A": 0.3, "M": 0.3, "C": 0.3,
    "V": 0.2, "I": 0.2, "L": 0.2, "F": 0.2, "Y": 0.3, "W": 0.2,
}


def ndmgnn_biophysics(seq=NDM1):
    """Exact reproduction of compute_unsupervised_mutation_propensity()."""
    L = len(seq)
    flex = np.array([FLEX.get(a, 0.4) for a in seq])
    sm = np.array([flex[max(0, i - 2): min(L, i + 3)].mean() for i in range(L)])
    surf = np.array([SURF.get(a, 0.5) for a in seq])
    loop = np.array([LOOP.get(a, 0.4) for a in seq])
    term = np.ones(L)
    for i in range(min(30, L)):
        term[i] = 1.0 + 0.3 * (1 - i / 30)
        term[L - 1 - i] = 1.0 + 0.2 * (1 - i / 30)
    term /= term.max()
    p = 0.40 * sm + 0.25 * surf + 0.25 * loop + 0.10 * term
    return (p - p.min()) / (p.max() - p.min() + 1e-8)


def blosum62():
    from Bio.Align import substitution_matrices

    return substitution_matrices.load("BLOSUM62")


def main():
    bl = blosum62()
    struct = pd.read_csv("results/struct/struct_pos.csv").set_index("pos")
    bio = ndmgnn_biophysics()

    rows = []
    for i, wt in enumerate(NDM1):
        p = i + 1
        s = struct.loc[p] if p in struct.index else None
        for mut in AAS:
            if mut == wt:
                continue
            rows.append(
                {
                    "pos": p,
                    "wt": wt,
                    "mut": mut,
                    "blosum62": float(bl[wt, mut]),
                    "d_hydropathy": -abs(KD[mut] - KD[wt]),
                    "d_volume": -abs(VOL[mut] - VOL[wt]),
                    "d_charge": -abs(CHARGE.get(mut, 0) - CHARGE.get(wt, 0)),
                    "to_proline": -1.0 if mut == "P" else 0.0,
                    "from_glycine": -1.0 if wt == "G" else 0.0,
                    "rsa": float(s["rsa"]) if s is not None else np.nan,
                    "neg_wcn": -float(s["wcn"]) if s is not None else np.nan,
                    "dist_zn": float(s["dist_zn"]) if s is not None else np.nan,
                    "bfactor": float(s["bfactor"]) if s is not None else np.nan,
                    "ndmgnn_biophysics": bio[i],
                }
            )
    df = pd.DataFrame(rows)
    os.makedirs("results/baselines", exist_ok=True)
    df.to_csv("results/baselines/baseline_subs.csv", index=False)
    print(f"wrote {len(df)} rows, {df.shape[1]} columns -> results/baselines/baseline_subs.csv")
    print(df.isna().sum()[lambda x: x > 0].to_dict())


if __name__ == "__main__":
    main()
