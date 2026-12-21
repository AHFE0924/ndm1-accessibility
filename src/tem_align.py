"""Exact Needleman-Wunsch global alignment + substitution calling against TEM-1.

Nearly every TEM allele is 286 aa and differs from TEM-1 only by substitutions,
so a positional diff would do. A handful carry an indel (TEM-239 has an extra
residue in the signal peptide; a few are one residue short), so we align rather
than assume, and report indels explicitly instead of silently frame-shifting the
substitution calls.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tem_common import TEM1, seq_to_ambler

MATCH, MISMATCH, GAP = 2, -1, -6   # gap cost high: these sequences are ~99% identical


def align(a, b):
    """Global align a (reference) to b. Returns two gapped strings."""
    n, m = len(a), len(b)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        score[i][0] = score[i - 1][0] + GAP
    for j in range(1, m + 1):
        score[0][j] = score[0][j - 1] + GAP
    for i in range(1, n + 1):
        ai = a[i - 1]
        row, prev = score[i], score[i - 1]
        for j in range(1, m + 1):
            row[j] = max(prev[j - 1] + (MATCH if ai == b[j - 1] else MISMATCH),
                         prev[j] + GAP, row[j - 1] + GAP)
    i, j, ga, gb = n, m, [], []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and score[i][j] == score[i - 1][j - 1] + (
                MATCH if a[i - 1] == b[j - 1] else MISMATCH):
            ga.append(a[i - 1]); gb.append(b[j - 1]); i -= 1; j -= 1
        elif i > 0 and score[i][j] == score[i - 1][j] + GAP:
            ga.append(a[i - 1]); gb.append("-"); i -= 1
        else:
            ga.append("-"); gb.append(b[j - 1]); j -= 1
    return "".join(reversed(ga)), "".join(reversed(gb))


def call_variants(seq, ref=TEM1):
    """Compare an allele to TEM-1.

    Returns (substitutions, indels) where each substitution is a dict with the
    reference position in BOTH conventions. Positions are reference (TEM-1)
    coordinates, so an allele with an insertion still reports clinically
    comparable numbers.
    """
    seq = seq.rstrip("*")
    subs, indels = [], []
    if len(seq) == len(ref):
        pairs = enumerate(zip(ref, seq), start=1)
        for pos, (r, q) in pairs:
            if r != q:
                subs.append({"pos_seq": pos, "wt": r, "mut": q})
    else:
        ga, gb = align(ref, seq)
        pos = 0
        for r, q in zip(ga, gb):
            if r != "-":
                pos += 1
            if r == q:
                continue
            if r == "-":
                indels.append(f"ins{q}@{seq_to_ambler(pos) if pos else 0}")
            elif q == "-":
                indels.append(f"del{r}{seq_to_ambler(pos)}")
            else:
                subs.append({"pos_seq": pos, "wt": r, "mut": q})
    for s in subs:
        s["pos"] = seq_to_ambler(s["pos_seq"])
    subs.sort(key=lambda s: s["pos_seq"])
    return subs, indels


def fmt(subs, key="pos"):
    return ";".join(f"{s['wt']}{s[key]}{s['mut']}" for s in subs)
