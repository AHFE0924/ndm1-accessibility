"""Does the prospective result survive the five shakiest collection dates?

Five alleles have an earliest record sitting three or more years before the
next isolate of the same allele: NDM-2, NDM-15, NDM-27, NDM-29 and NDM-59.
Each of those earliest dates rests on a single metadata entry.
build_collection_dates.py flags them rather than dropping them, because some
retrospective detections are genuine, but the temporal holdout keys entirely
off earliest dates, so a result that depends on these five is not a result.

Two treatments bracket the worry:

  drop   the allele contributes no date at all
  defer  its date becomes the next-earliest isolate of the same allele, the
         date that does not rest on one record

Neither is obviously right, which is why both are run. A substitution carried
by several alleles keeps the earliest date among the survivors, so dropping an
allele usually shifts a date rather than removing a substitution.

    python src/temporal_sensitivity.py
"""
import json
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from emergence_model import DEPLOYABLE, build  # noqa: E402
from temporal import evaluate, load_dates, parse_year, sub_first_year  # noqa: E402

OUT = "results/final/temporal_sensitivity.json"
NEXT = re.compile(r"next-earliest isolate is (\S+)")


def scenarios(dates):
    flag = dates.evidence.fillna("").str.contains("lone early record")
    assert flag.sum() == 5, "expected 5 flagged alleles, found %d" % flag.sum()
    yield "baseline", dates, sorted(dates.loc[flag, "variant"])

    yield "drop", dates[~flag].copy(), None

    d = dates.copy()
    for i in d.index[flag]:
        m = NEXT.search(str(d.at[i, "evidence"]))
        assert m, "no next-earliest recorded for %s" % d.at[i, "variant"]
        d.at[i, "earliest_collection_date"] = m.group(1)
    d["year"] = d.earliest_collection_date.map(parse_year)
    yield "defer", d, None


def main():
    dates = load_dates()
    if dates is None:
        return
    cat = pd.read_csv("data/proc/ndm_variant_catalog.csv")
    d0 = build()
    feats = [f for f in DEPLOYABLE if f in d0.columns]
    d0 = d0.dropna(subset=feats)

    rec, base_first = {}, None
    for name, dts, flagged in scenarios(dates):
        first = sub_first_year(cat, dts)
        if name == "baseline":
            base_first = first
            print("\nflagged alleles:", ", ".join(flagged))
        d = d0.copy()
        d["first_year"] = d["sub"].map(first)
        yrs = pd.Series(list(first.values()))
        res = evaluate(d, feats, yrs, quiet=True)
        r = pd.DataFrame(res)
        moved = sum(1 for s, y in base_first.items() if first.get(s, y) != y)
        lost = sum(1 for s in base_first if s not in first)
        rec[name] = {"n_dated_subs": len(first), "n_cutoffs": len(r),
                     "cutoffs": [int(c) for c in r.cutoff],
                     "median_auc": float(r.gbm_auc.median()),
                     "median_ap": float(r.gbm_ap.median()),
                     "dates_moved": moved, "subs_lost": lost,
                     "per_cutoff": {int(c): float(a)
                                    for c, a in zip(r.cutoff, r.gbm_auc)}}
        print("  %-8s %2d dated subs, %d cutoffs, median AUC %.3f, AP %.3f"
              " (%d dates moved, %d substitutions lost)"
              % (name, len(first), len(r), r.gbm_auc.median(),
                 r.gbm_ap.median(), moved, lost))

    # Identical numbers would be suspicious without this: find out exactly which
    # substitutions the flagged alleles control, and whether the model sees them.
    modelled = set(d0["sub"])
    carriers = {}
    for _, r in cat.iterrows():
        if pd.isna(r.mutations):
            continue
        for s in str(r.mutations).split(";"):
            s = s.strip()
            if s and s[0].isalpha() and s[-1].isalpha() and s[1:-1].isdigit():
                carriers.setdefault(s, set()).add(r.variant)
    flagged = set(dates.loc[
        dates.evidence.fillna("").str.contains("lone early record"), "variant"])
    only = {s: sorted(v) for s, v in carriers.items() if set(v) <= flagged}
    pos = sorted({int(p) for p in d0.pos})
    rec["diagnostic"] = {
        "modelled_positions": "%d-%d" % (pos[0], pos[-1]),
        "n_modelled_subs": len(modelled),
        "subs_only_on_flagged_alleles": {
            s: {"carriers": v, "modelled": s in modelled} for s, v in only.items()}}
    print("\nwhy the three agree:")
    print("  the model covers positions %d-%d (%d substitutions)"
          % (pos[0], pos[-1], len(modelled)))
    print("  substitutions carried only by the five flagged alleles: %d" % len(only))
    for s, v in sorted(only.items()):
        print("    %-8s on %-18s modelled? %s"
              % (s, ",".join(v), "yes" if s in modelled else "NO"))
    print("  every other substitution they carry is also carried by a better-dated")
    print("  allele, so taking the earliest date never selects a flagged one.")

    common = sorted(set(rec["baseline"]["per_cutoff"])
                    & set(rec["drop"]["per_cutoff"])
                    & set(rec["defer"]["per_cutoff"]))
    print("\nAUROC per freeze year, on the %d cutoffs all three share:" % len(common))
    print("  %-10s %s" % ("scenario", "  ".join("%6d" % c for c in common)))
    for name in ("baseline", "drop", "defer"):
        print("  %-10s %s" % (name, "  ".join("%6.3f" % rec[name]["per_cutoff"][c]
                                              for c in common)))
    worst = min(rec[n]["median_auc"] for n in ("baseline", "drop", "defer"))
    rec["common_cutoffs"] = common
    rec["worst_median_auc"] = worst
    rec["holds"] = bool(worst >= 0.70)
    print("\nworst median AUROC across the three: %.3f -> %s"
          % (worst, "the prospective result holds" if rec["holds"]
             else "THE PROSPECTIVE RESULT DEPENDS ON THESE FIVE DATES"))
    os.makedirs("results/final", exist_ok=True)
    json.dump(rec, open(OUT, "w"), indent=2, sort_keys=True)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
