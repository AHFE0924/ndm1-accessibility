"""CTX-M-9-cluster clinical catalogue, built around the CTX-M-14 DMS reference.

CTX-M is five divergent clusters. Distances from CTX-M-14 are cleanly bimodal
(0-5, then a gap to 18+), so alleles within 5 substitutions are the CTX-M-9
cluster and everything beyond is a different cluster -- divergence, not point
evolution, exactly as for the VIM clades.
"""
import collections, csv, re, sys

SRC = "data/raw/tem_catalog/AMRProt.fa"
REF = "blaCTX-M-14"
MAX_D = 5


def load():
    seqs, cur = {}, None
    for line in open(SRC):
        if line.startswith(">"):
            cur = None
            m = re.search(r"\|(blaCTX-M-[0-9A-Za-z]+)\|", line)
            if m:
                cur = m.group(1)
                seqs[cur] = ""
        elif cur:
            seqs[cur] += line.strip()
    return {k: v.rstrip("*") for k, v in seqs.items()}


def main():
    seqs = load()
    ref = seqs[REF]
    kept, subs = {}, collections.defaultdict(set)
    for k, s in seqs.items():
        if len(s) != len(ref):
            continue
        diff = [(i + 1, ref[i], s[i]) for i in range(len(ref)) if s[i] != ref[i]]
        if len(diff) > MAX_D:
            continue
        kept[k] = diff
        for p, a, b in diff:
            subs[(p, a, b)].add(k)
    sys.stdout.write(
        f"CTX-M-9 cluster: {len(kept)} alleles within {MAX_D} substitutions of {REF}\n")
    sys.stdout.write(
        f"distinct substitutions: {len(subs)} at {len({p for p,_,_ in subs})} positions\n")
    with open("data/proc/ctxm_variant_catalog.csv", "w", newline="", encoding="utf8") as fh:
        w = csv.writer(fh)
        w.writerow(["variant", "n_mutations", "mutations"])
        for k, d in sorted(kept.items()):
            w.writerow([k, len(d), ";".join(f"{a}{p}{b}" for p, a, b in d)])
    with open("data/proc/ctxm_clinical_subs.csv", "w", newline="", encoding="utf8") as fh:
        w = csv.writer(fh)
        w.writerow(["pos", "wt", "mut", "n_alleles"])
        for (p, a, b), v in sorted(subs.items()):
            w.writerow([p, a, b, len(v)])
    open("data/proc/ctxm14_ref.faa", "w").write(f">{REF}\n{ref}\n")
    sys.stdout.write(f"reference {REF}: {len(ref)} aa (precursor)\n")
    top = sorted(subs.items(), key=lambda x: -len(x[1]))[:8]
    sys.stdout.write("most reused: " +
                     ", ".join(f"{a}{p}{b}({len(v)})" for (p, a, b), v in top) + "\n")


if __name__ == "__main__":
    main()
