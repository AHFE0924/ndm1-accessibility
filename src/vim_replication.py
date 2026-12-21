"""VIM-2 replication of the NDM-1 clinical-substitution findings.

Third enzyme. Like NDM-1 it is a class B1 metallo-beta-lactamase, so the
meropenem readout is the direct analogue of the NDM-1 headline condition.
Clinical set is restricted to the VIM-2 clade: VIM-1/7/13 clade members differ
from VIM-2 by 26-28 substitutions, which is divergence, not point evolution.
"""
import json, os, sys
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, fisher_exact
from sklearn.metrics import roc_auc_score
from tem_replication import one_nt_reachable, boot_auc

PRIMARY = "0.031ug/mL_MEM_37C"
OUT = "results/vim"


def blosum():
    from Bio.Align import substitution_matrices
    return substitution_matrices.load("BLOSUM62")


def main():
    f = pd.read_csv("data/proc/vim2_fitness.csv")
    cl = pd.read_csv("data/proc/vim2_clinical_subs.csv")
    cds = open("data/proc/vim2_cds.txt").read().strip().upper()
    os.makedirs(OUT, exist_ok=True)

    d = f.dropna(subset=[PRIMARY]).copy()
    ref = d.groupby("pos").wt.first().to_dict()
    bad = [(r.pos, r.wt) for r in cl.itertuples() if ref.get(r.pos) != r.wt]
    assert not bad, f"wild-type disagreement: {bad}"
    sys.stdout.write(f"VIM-2: {len(d)} measured substitutions at {d.pos.nunique()} positions\n")
    sys.stdout.write(f"clinical: {len(cl)} substitutions at {cl.pos.nunique()} positions "
                     f"(VIM-2 clade only)\n")

    key = set(zip(cl.pos, cl.mut))
    d["is_clinical"] = [(p, m) in key for p, m in zip(d.pos, d.mut)]
    sys.stdout.write(f"clinical substitutions with a measurement: {int(d.is_clinical.sum())}\n\n")
    out = {"readout": PRIMARY, "n_measured": len(d),
           "n_clinical_subs": int(len(cl)), "n_clinical_pos": int(cl.pos.nunique()),
           "n_clinical_measured": int(d.is_clinical.sum())}

    # 1. position level
    pos = d.groupby("pos")[PRIMARY].mean().rename("pm").reset_index()
    pos["clin"] = pos.pos.isin(set(cl.pos))
    a, b = pos[pos.clin].pm, pos[~pos.clin].pm
    _, p1 = mannwhitneyu(a, b, alternative="greater")
    auc1 = roc_auc_score(pos.clin, pos.pm)
    ci1 = boot_auc(pos.clin.values.astype(int), pos.pm.values)
    sys.stdout.write(f"1. POSITION level: clinical {a.mean():+.3f} vs {b.mean():+.3f}, "
                     f"p = {p1:.4f}, AUROC {auc1:.3f} [{ci1[0]:.3f}, {ci1[1]:.3f}] "
                     f"(n={len(a)} vs {len(b)})\n")
    out["position"] = {"n_clin": int(len(a)), "mean_clin": float(a.mean()),
                       "mean_other": float(b.mean()), "p": float(p1),
                       "auc": float(auc1), "auc_ci": list(ci1)}

    # 2. substitution level
    d["pct"] = d[PRIMARY].rank(pct=True) * 100
    sc, so = d[d.is_clinical], d[~d.is_clinical]
    _, p2 = mannwhitneyu(sc[PRIMARY], so[PRIMARY], alternative="greater")
    auc2 = roc_auc_score(d.is_clinical, d[PRIMARY])
    ci2 = boot_auc(d.is_clinical.values.astype(int), d[PRIMARY].values)
    sys.stdout.write(f"2. SUBSTITUTION level: median percentile {sc.pct.median():.1f}, "
                     f"p = {p2:.2e}, AUROC {auc2:.3f} [{ci2[0]:.3f}, {ci2[1]:.3f}]\n")
    out["substitution"] = {"median_pctile": float(sc.pct.median()), "p": float(p2),
                           "auc": float(auc2), "auc_ci": list(ci2)}

    # 3. conservatism + 5. constraint gradient
    BL = blosum()
    d["blosum62"] = [float(BL[w, m]) if (w, m) in BL else float(BL[m, w])
                     for w, m in zip(d.wt, d.mut)]
    ca, co = d[d.is_clinical].blosum62, d[~d.is_clinical].blosum62
    _, p3 = mannwhitneyu(ca, co, alternative="greater")
    sys.stdout.write(f"3. CONSERVATISM: BLOSUM62 {ca.mean():+.3f} vs {co.mean():+.3f}, "
                     f"p = {p3:.2e}\n")
    pp = pos.set_index("pos").pm.rank(pct=True) * 100
    d["pos_pct"] = d.pos.map(pp)
    r = spearmanr(d[d.is_clinical].pos_pct, d[d.is_clinical].blosum62)
    sys.stdout.write(f"5. CONSTRAINT x CONSERVATISM: rho = {r.correlation:+.3f}, "
                     f"p = {r.pvalue:.4f} (n={int(d.is_clinical.sum())})\n")
    out["mechanism"] = {"blosum_clin": float(ca.mean()), "blosum_other": float(co.mean()),
                        "p": float(p3), "constraint_rho": float(r.correlation),
                        "constraint_p": float(r.pvalue)}

    # 4. codon accessibility
    reach = one_nt_reachable(cds)
    d["acc"] = [m in reach.get(p, set()) for p, m in zip(d.pos, d.mut)]
    fc, fa = d[d.is_clinical].acc.mean(), d.acc.mean()
    tab = [[int((d.is_clinical & d.acc).sum()), int((d.is_clinical & ~d.acc).sum())],
           [int((~d.is_clinical & d.acc).sum()), int((~d.is_clinical & ~d.acc).sum())]]
    orr, p4 = fisher_exact(tab, alternative="greater")
    sys.stdout.write(f"4. ACCESSIBILITY: {fc:.1%} of clinical vs {fa:.1%} of all "
                     f"(OR {orr:.2f}, p = {p4:.2e})\n")
    thr = d[PRIMARY].quantile(0.75)
    funnel = [("all measured", len(d), int(d.is_clinical.sum())),
              ("1-nt accessible", int(d.acc.sum()), int((d.is_clinical & d.acc).sum())),
              ("accessible AND fit", int((d.acc & (d[PRIMARY] >= thr)).sum()),
               int((d.is_clinical & d.acc & (d[PRIMARY] >= thr)).sum()))]
    sys.stdout.write("   funnel: " + " -> ".join(
        f"1 in {p/c:.0f}" for _, p, c in funnel) + "\n")
    out["accessibility"] = {"frac_clin": float(fc), "frac_all": float(fa),
                            "or": float(orr), "p": float(p4),
                            "funnel": [{"stage": s, "pool": p, "clinical": c}
                                       for s, p, c in funnel]}

    json.dump(out, open(f"{OUT}/vim2_replication.json", "w"), indent=2)
    d.to_csv(f"{OUT}/vim2_merged.csv", index=False)
    sys.stdout.write(f"\nwrote {OUT}/vim2_replication.json\n")


if __name__ == "__main__":
    sys.path.insert(0, "src")
    main()
