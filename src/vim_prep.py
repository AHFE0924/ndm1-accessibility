"""Build VIM-2 fitness table and VIM-2-clade clinical substitution catalogue."""
import csv, re, sys, collections

RAW = "data/raw/vim2"
AA = set("ACDEFGHIKLMNPQRSTVWY")


def rows(p):
    return list(csv.reader(open(p, encoding="utf8")))


def build_fitness():
    r = rows(f"{RAW}/SF2A_fitness.csv")
    hdr = r[1]
    cols = {n: i for i, n in enumerate(hdr) if n}
    score_cols = [n for n in hdr if n and ("ug/mL" in n) and not n.endswith("_SD")]
    out = []
    for row in r[2:]:
        if len(row) < 6 or not row[2]:
            continue
        wt, pos, mut = row[1], row[2], row[3]
        if wt not in AA or mut not in AA:          # drop stops/synonymous
            continue
        if not pos.isdigit():                      # the inserted Gly, labelled "G2"
            continue
        rec = {"pos": int(pos), "wt": wt, "mut": mut}
        for c in score_cols:
            v = row[cols[c]]
            rec[c] = float(v) if v not in ("", "NA") else ""
        out.append(rec)
    w = csv.DictWriter(open("data/proc/vim2_fitness.csv", "w", newline="", encoding="utf8"),
                       fieldnames=["pos", "wt", "mut"] + score_cols)
    w.writeheader()
    w.writerows(out)
    sys.stdout.write("vim2_fitness.csv: %d missense at %d positions, %d conditions\n"
                     % (len(out), len({o['pos'] for o in out}), len(score_cols)))
    sys.stdout.write("  conditions: %s\n" % ", ".join(score_cols))
    return out


def acc_of(tok):
    """Second pipe-field, minus any trailing footnote letter and version suffix."""
    parts = [x for x in tok.split("|") if x]
    a = parts[1] if len(parts) > 1 else parts[0]
    return re.sub(r"[a-z]+$", "", a.split(".")[0])


def build_catalog():
    nat = rows(f"{RAW}/SF2J_natural.csv")
    cl_by_acc, name_by_acc = {}, {}
    for row in nat[3:]:
        if len(row) > 4 and row[0]:
            a = acc_of(row[0])
            cl_by_acc[a] = row[4]
            name_by_acc[a] = row[1]

    mut = rows(f"{RAW}/SF2K_natmuts.csv")
    subs = collections.defaultdict(set)
    skipped = collections.Counter()
    unmatched_names = set()
    for row in mut[1:]:
        if len(row) < 4 or not row[1]:
            continue
        wt, pos, mu, name = row[0], row[1], row[2], row[3]
        a = acc_of(name)
        cl = cl_by_acc.get(a)
        if cl is None:
            skipped["unmatched"] += 1
            unmatched_names.add(name)
            continue
        if cl != "VIM-2":
            skipped[cl] += 1
            continue
        if wt not in AA or mu not in AA or not pos.isdigit():
            continue
        subs[(int(pos), wt, mu)].add(name)
    sys.stdout.write("clinical subs kept (VIM-2 clade): %d distinct at %d positions\n"
                     % (len(subs), len({k[0] for k in subs})))
    sys.stdout.write("  skipped rows by clade: %s\n" % dict(skipped))
    if unmatched_names:
        sys.stdout.write("  UNMATCHED names (%d): %s\n"
                         % (len(unmatched_names), sorted(unmatched_names)[:5]))
    n_alleles = len({n for v in subs.values() for n in v})
    sys.stdout.write("  from %d VIM-2-clade sequences\n" % n_alleles)
    w = csv.writer(open("data/proc/vim2_clinical_subs.csv", "w", newline="", encoding="utf8"))
    w.writerow(["pos", "wt", "mut", "n_variants"])
    for (p, a, b), names in sorted(subs.items()):
        w.writerow([p, a, b, len(names)])
    return subs


if __name__ == "__main__":
    f = build_fitness()
    c = build_catalog()
    ref = {}
    for r in f:
        ref.setdefault(r["pos"], r["wt"])
    bad = [(p, a) for (p, a, b) in c if ref.get(p) and ref[p] != a]
    sys.stdout.write("\nWT AGREEMENT catalogue vs DMS: %d mismatches of %d\n" % (len(bad), len(c)))
    if bad:
        sys.stdout.write("  examples: %s\n" % bad[:10])
