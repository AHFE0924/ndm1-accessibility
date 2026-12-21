"""Reshape Mehlhoff & Ostermeier 2023 (MBE msad038) wide DMS sheets into tidy long CSVs.

Each data sheet is laid out as:
  row 0  : WT amino acid per position (cols 2..)
  row 1  : 'Amino acid','Codon', then position numbers
  rows 2..65 : 64 codon rows (codon-level values)
  row 66 : '', 'WT',  then WT amino acid per position
  row 67 : '', 'Amino Acid', then position numbers
  rows 68..88 : '', <one-letter aa or 'STOP'>, then amino-acid-level values

We emit the amino-acid-level block (rows 68..88) in long form.
"""
import csv
import os
import sys

AA_BLOCK_START = 68
AA_BLOCK_END = 89  # exclusive

METRIC_SHEETS = {
    "fitness_weighted_mean": 2,
    "ci99_weighted_mean": 3,
    "fitness_rep1": 6,
    "ci99_rep1": 7,
    "variance_rep1": 8,
    "pvalue_rep1": 9,
    "fitness_rep2": 12,
    "ci99_rep2": 13,
    "variance_rep2": 14,
    "pvalue_rep2": 15,
    "counts_initial_rep1": 4,
    "counts_final_rep1": 5,
    "counts_initial_rep2": 10,
    "counts_final_rep2": 11,
}


def load(directory, prefix, idx):
    for fn in sorted(os.listdir(directory)):
        if fn.startswith(f"{prefix}__{idx:02d}_") and fn.endswith(".csv"):
            with open(os.path.join(directory, fn), encoding="utf8") as fh:
                return list(csv.reader(fh))
    raise SystemExit(f"missing sheet {prefix} #{idx} in {directory}")


def main(directory, prefix, out_path):
    sheets = {k: load(directory, prefix, i) for k, i in METRIC_SHEETS.items()}
    ref = sheets["fitness_weighted_mean"]
    positions = ref[AA_BLOCK_START - 1][2:]
    wt = ref[AA_BLOCK_START - 2][2:]
    muts = [ref[r][1].strip() for r in range(AA_BLOCK_START, AA_BLOCK_END)]

    cols = list(METRIC_SHEETS)
    with open(out_path, "w", newline="", encoding="utf8") as fh:
        w = csv.writer(fh)
        w.writerow(["position", "wt_aa", "mut_aa", "mutation", "is_wt", "is_stop"] + cols)
        for ci, pos in enumerate(positions):
            wt_aa = wt[ci].strip()
            for ri, mut in enumerate(muts):
                r = AA_BLOCK_START + ri
                vals = []
                for k in cols:
                    row = sheets[k][r]
                    vals.append(row[2 + ci].strip() if 2 + ci < len(row) else "")
                mut_code = "*" if mut == "STOP" else mut
                w.writerow([
                    pos, wt_aa, mut_code, f"{wt_aa}{pos}{mut_code}",
                    int(mut_code == wt_aa), int(mut_code == "*"),
                ] + vals)
    print(out_path, "wrote", len(positions) * len(muts), "rows")
    print("  wt sequence:", "".join(x.strip() for x in wt))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
