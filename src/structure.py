"""Structural features for NDM-1 from PDB 3SPU, mapped onto precursor numbering.

Produces per-position: relative solvent accessibility, weighted contact number,
distance to the nearest catalytic zinc, crystallographic B-factor, and the
Cbeta-Cbeta contact graph used by the original NDMGNN propagation step.
"""
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import three_to_index, index_to_one
from Bio.PDB.SASA import ShrakeRupley

sys.path.insert(0, os.path.dirname(__file__))
from common import ACTIVE_SITE_1IDX, NDM1  # noqa: E402

warnings.filterwarnings("ignore")

# Tien et al. 2013 theoretical maximum accessible surface area (Angstrom^2)
MAXASA = {
    "A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "Q": 225, "E": 223,
    "G": 104, "H": 224, "I": 197, "L": 201, "K": 236, "M": 224, "F": 240,
    "P": 159, "S": 155, "T": 172, "W": 285, "Y": 263, "V": 174,
}


def main():
    st = PDBParser(QUIET=True).get_structure("ndm", "data/raw/3spu.pdb")
    model = st[0]
    chains = {c.id: sum(1 for r in c if r.id[0] == " ") for c in model}
    print("chains (standard residues):", chains)
    cid = max(chains, key=chains.get)
    chain = model[cid]
    print(f"using chain {cid}")

    ShrakeRupley().compute(model, level="R")

    res, zn = [], []
    for r in chain:
        het = r.id[0]
        if het.strip() and "ZN" in r.get_resname().upper():
            zn.append(r.child_list[0].coord)
        if het != " ":
            continue
        try:
            aa = index_to_one(three_to_index(r.get_resname()))
        except Exception:
            continue
        cb = r["CB"].coord if "CB" in r else (r["CA"].coord if "CA" in r else None)
        if cb is None:
            continue
        bf = np.mean([a.bfactor for a in r])
        res.append({"pdbnum": r.id[1], "aa": aa, "cb": cb, "sasa": r.sasa, "bfac": bf})
    for r2 in model.get_residues():
        if "ZN" in r2.get_resname().upper() and r2.id[0].strip():
            zn.append(r2.child_list[0].coord)
    zn = np.array(zn) if zn else np.zeros((0, 3))
    print(f"{len(res)} residues, {len(zn)} zinc atoms")

    pdbseq = "".join(r["aa"] for r in res)
    off = NDM1.find(pdbseq)
    if off >= 0:
        print(f"PDB sequence is a contiguous substring of NDM-1 at offset {off+1}")
        for i, r in enumerate(res):
            r["pos"] = off + 1 + i
    else:
        # numbering may already be precursor-based, with gaps
        ok = sum(1 for r in res if 1 <= r["pdbnum"] <= 270 and NDM1[r["pdbnum"] - 1] == r["aa"])
        print(f"direct pdbnum match: {ok}/{len(res)}")
        best, bestoff = ok, 0
        for d in range(-40, 41):
            m = sum(
                1
                for r in res
                if 1 <= r["pdbnum"] + d <= 270 and NDM1[r["pdbnum"] + d - 1] == r["aa"]
            )
            if m > best:
                best, bestoff = m, d
        print(f"best offset {bestoff} -> {best}/{len(res)} matched")
        for r in res:
            r["pos"] = r["pdbnum"] + bestoff
        res = [r for r in res if 1 <= r["pos"] <= 270 and NDM1[r["pos"] - 1] == r["aa"]]

    res = [r for r in res if 1 <= r.get("pos", 0) <= 270]
    print(f"{len(res)} residues mapped onto precursor numbering "
          f"({min(r['pos'] for r in res)}..{max(r['pos'] for r in res)})")

    cb = np.array([r["cb"] for r in res])
    D = np.linalg.norm(cb[:, None] - cb[None, :], axis=2)
    contact = (D < 8.0) & (D > 0)
    wcn = (1.0 / (D + np.eye(len(D)) * 1e9) ** 2).sum(axis=1)
    dzn = (
        np.linalg.norm(cb[:, None] - zn[None, :], axis=2).min(axis=1)
        if len(zn)
        else np.full(len(res), np.nan)
    )

    df = pd.DataFrame(
        {
            "pos": [r["pos"] for r in res],
            "wt": [r["aa"] for r in res],
            "rsa": [min(r["sasa"] / MAXASA.get(r["aa"], 200), 1.5) for r in res],
            "wcn": wcn,
            "n_contacts": contact.sum(axis=1),
            "dist_zn": dzn,
            "bfactor": [r["bfac"] for r in res],
        }
    ).sort_values("pos")

    os.makedirs("results/struct", exist_ok=True)
    df.to_csv("results/struct/struct_pos.csv", index=False)

    # contact graph in precursor numbering, as used by NDMGNN
    pos = np.array([r["pos"] for r in res])
    edges = [[int(pos[i]), int(pos[j])] for i, j in zip(*np.where(contact)) if i < j]
    with open("results/struct/contacts.json", "w") as fh:
        json.dump({"edges": edges, "positions": pos.tolist()}, fh)

    act = df[df.pos.isin(ACTIVE_SITE_1IDX)]
    print("\nactive-site residues (expect H,H,D,H,C,H):")
    print(act[["pos", "wt", "rsa", "dist_zn"]].to_string(index=False))
    print(f"\n{len(edges)} contact edges, mean degree {2*len(edges)/len(df):.1f}")
    print(f"wrote results/struct/struct_pos.csv ({len(df)} positions)")


if __name__ == "__main__":
    main()
