"""Publication figures. Static light-mode PNGs."""
import json
import os
import struct
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(__file__))
from common import AAS, NDM1, known_mutations, known_positions_1idx  # noqa: E402

SURFACE, INK, INK2 = "#ffffff", "#191919", "#666666"
GRID, BASE = "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, AQUA, RED = "#257de0", "#f47230", "#00b894", "#ec4647"
GREY = "#9c9c9c"
HEADLINE = "0.25_MEM_score"
FIG = "figs"

# ASM column widths in inches. Every figure must fit COL2 or production
# rescales it and the axis labels stop being readable.
COL1, COL2 = 3.4, 6.9

plt.rcParams.update({
    "font.family": ["DejaVu Sans"], "font.size": 9,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "axes.edgecolor": BASE, "axes.labelcolor": INK, "axes.titlecolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 600, "legend.frameon": False,
    "figure.constrained_layout.use": True,
})

DIVERGING = LinearSegmentedColormap.from_list(
    "bl_rd", ["#0e3d7e", "#257de0", "#9dc8f7", "#efefef", "#f6a3a3", "#ec4647", "#8f1f20"][::-1]
)


def category(name):
    if name.startswith("NDMGNN"):
        return "original pipeline"
    if name.startswith(("esm2", "esm1v")):
        return "language model"
    if name.startswith("msa"):
        return "evolutionary (MSA)"
    if name.startswith("struct") or name.split("/")[-1] in (
        "neg_wcn", "rsa", "dist_zn", "bfactor"):
        return "structure"
    return "simple baseline"


COLOR = {"language model": BLUE, "evolutionary (MSA)": ORANGE,
         "structure": AQUA, "simple baseline": GREY, "original pipeline": RED}


def fig_benchmark():
    b = pd.read_csv("results/final/benchmark_substitution.csv")
    b = b.sort_values(HEADLINE)
    b["cat"] = b.predictor.map(category)
    fig, ax = plt.subplots(figsize=(COL2, 0.21 * len(b) + 1.1))
    y = np.arange(len(b))
    ax.barh(y, b[HEADLINE], color=[COLOR[c] for c in b.cat], height=0.66)
    err = np.vstack([b[HEADLINE] - b.ci_lo, b.ci_hi - b[HEADLINE]])
    ax.errorbar(b[HEADLINE], y, xerr=np.abs(err), fmt="none",
                ecolor=INK2, elinewidth=0.9, capsize=2)
    ax.set_yticks(y)
    ax.set_yticklabels(b.predictor, fontsize=6.5)
    for yi, v, lo, hi in zip(y, b[HEADLINE], b.ci_lo, b.ci_hi):
        ax.text(hi + 0.014 if v >= 0 else lo - 0.014, yi, f"{v:.2f}",
                va="center", ha="left" if v >= 0 else "right",
                fontsize=7, color=INK2)
    ax.axvline(0, color=BASE, lw=0.9)
    ax.set_xlabel("Spearman ρ against measured meropenem fitness")
    ax.set_title("Zero-shot prediction of the NDM-1 mutational landscape",
                 fontsize=11, loc="left", pad=10)
    ax.set_xlim(min(-0.10, b.ci_lo.min() - 0.08), b.ci_hi.max() + 0.10)
    ax.grid(axis="y", visible=False)
    seen = [c for c in COLOR if c in set(b.cat)]
    ax.legend(handles=[Line2D([], [], marker="s", ls="", ms=7, color=COLOR[c], label=c)
                       for c in seen], loc="lower right", fontsize=8)
    fig.savefig(f"{FIG}/fig1_benchmark.png")
    plt.close(fig)


def fig_leakage():
    p = "results/ndmgnn/ndmgnn_scores.csv"
    if not os.path.exists(p):
        return
    d = pd.read_csv(p)
    known = known_positions_1idx()
    fig, axes = plt.subplots(1, 2, figsize=(COL2, 3.1),
                             gridspec_kw={"width_ratios": [2.3, 1]})
    ax = axes[0]
    col = [RED if pp in known else GREY for pp in d.pos]
    ax.bar(d.pos, d.esm_var, color=col, width=1.0)
    for pp in known:
        ax.annotate(str(pp), (pp, d.loc[d.pos == pp, "esm_var"].iloc[0]),
                    textcoords="offset points", xytext=(0, 3),
                    ha="center", fontsize=6.5, color=RED)
    ax.set_xlabel("NDM-1 residue position")
    ax.set_ylabel("cross-variant embedding variance")
    ax.set_xlim(0, 272)
    ax.set_ylim(0, d.esm_var.max() * 1.16)
    ax.set_title("The original 'signal' is non-zero only where the labels are",
                 fontsize=10, loc="left")
    ax.legend(handles=[
        Line2D([], [], marker="s", ls="", ms=7, color=RED,
               label="clinically mutated position (the label)"),
        Line2D([], [], marker="s", ls="", ms=7, color=GREY, label="all other positions")],
        fontsize=8, loc="upper right")

    ax = axes[1]
    s = json.load(open("results/ndmgnn/control.json"))
    names = ["real clinical\nlabels", "random invented\nlabel sets"]
    vals = [s["auc_real"], s["auc_fake_mean"]]
    ax.bar(names, vals, color=[RED, GREY], width=0.55)
    ax.errorbar([1], [s["auc_fake_mean"]], yerr=[s["auc_fake_sd"]], fmt="none",
                ecolor=INK2, elinewidth=1, capsize=3)
    ax.axhline(0.5, color=BASE, ls="--", lw=1)
    ax.text(1.42, 0.515, "chance", fontsize=7.5, color=INK2, ha="right")
    for i, v in enumerate(vals):
        ax.text(i, v + 0.025, f"{v:.3f}", ha="center", fontsize=8.5, color=INK)
    ax.set_ylim(0, 1.2)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_ylabel("AUC reported by the pipeline")
    ax.set_title("Invented labels score as well", fontsize=9, loc="left")
    ax.grid(axis="x", visible=False)
    fig.savefig(f"{FIG}/fig2_leakage.png")
    plt.close(fig)


def fig_clinical_full():
    """Full catalogue: 100 NDM variants, 89 measured substitutions, 68 positions."""
    tol = pd.read_csv("results/final/position_tolerance_full.csv")
    cs = pd.read_csv("results/final/clinical_sub_vs_pos.csv")
    s = json.load(open("results/final/clinical_full_summary.json"))
    fn = {d["stage"]: d for d in s["funnel"]}

    fig = plt.figure(figsize=(COL2, 6.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.12])
    axes = [fig.add_subplot(gs[0, 0]),   # a, by position
            fig.add_subplot(gs[:, 1]),   # b, by substitution, spans both rows
            fig.add_subplot(gs[1, 0])]   # c, the funnel

    # (a) position level - weak separation
    ax = axes[0]
    rng = np.random.default_rng(1)
    for i, (sel, c) in enumerate([(~tol.is_clinical, GREY), (tol.is_clinical, RED)]):
        v = tol.loc[sel, "tolerance"].dropna()
        ax.scatter(np.full(len(v), i) + rng.normal(0, 0.075, len(v)), v,
                   s=14, color=c, alpha=0.6, edgecolor=SURFACE, linewidth=0.4, zorder=3)
        ax.hlines(v.median(), i - 0.28, i + 0.28, color=INK, lw=1.8, zorder=4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"never mutated\n(n={(~tol.is_clinical).sum()})",
                        f"clinically mutated\n(n={tol.is_clinical.sum()})"])
    ax.set_ylabel("position tolerance (mean fitness)")
    ax.set_ylim(tol.tolerance.min() - 0.4, tol.tolerance.max() + 1.5)
    ax.set_title("a  By position: weak", fontsize=9, loc="left")
    ax.text(0.03, 0.97, f"p = {s['mw_p_pos']:.3f}   AUC = {s['auc_tolerance_pos']:.2f}",
            transform=ax.transAxes, fontsize=8, color=INK2, va="top")
    ax.grid(axis="x", visible=False)

    # (b) the real story - fit substitutions at intolerant positions
    ax = axes[1]
    sz = 18 + 5.5 * np.sqrt(cs.n_variants)
    ax.scatter(cs.pos_pct, cs.sub_pct, s=sz, color=BLUE, alpha=0.55,
               edgecolor=SURFACE, linewidth=0.6, zorder=3)
    ax.axhline(50, color=BASE, lw=0.9, ls="--")
    ax.axvline(50, color=BASE, lw=0.9, ls="--")
    ax.add_patch(plt.Rectangle((0, 50), 50, 50, color=RED, alpha=0.07, zorder=1))
    ax.text(3, 95, "fit substitution at an\nintolerant position",
            fontsize=8, color=RED, va="top")
    for lbl in ["M154L", "V88L", "D130G", "A233V"]:
        r = cs[cs["sub"] == lbl]
        if len(r):
            x0 = r.pos_pct.iloc[0]
            right = x0 > 80  # otherwise the label runs past the axes
            ax.annotate(lbl, (x0, r.sub_pct.iloc[0]),
                        textcoords="offset points",
                        xytext=(-7 if right else 7, -2),
                        ha="right" if right else "left",
                        fontsize=8, color=INK)
    ax.set_xlabel("percentile of the POSITION's tolerance")
    ax.set_ylabel("percentile of the SUBSTITUTION's fitness")
    ax.set_xlim(-2, 102)
    ax.set_ylim(-2, 104)
    ax.set_title("b  By substitution: the missed signal",
                 fontsize=9, loc="left")
    ax.text(0.97, 0.04, "marker size = variants carrying it",
            transform=ax.transAxes, fontsize=7.5, color=INK2, ha="right")

    # (c) funnel
    ax = axes[2]
    stages = ["all\nmeasured", "single-nt\naccessible", "accessible\nAND fit"]
    keys = ["all measured", "1-nt accessible", "1-nt accessible AND fit"]
    pools = [fn[k]["pool"] for k in keys]
    clin = [fn[k]["clinical"] for k in keys]
    ramp = ["#9dc8f7", "#519ced", "#1b64be"]
    ax.bar(stages, pools, color=ramp, width=0.6)
    ax.set_ylim(0, max(pools) * 1.18)
    for i, (p_, c_) in enumerate(zip(pools, clin)):
        note = f"1 in {p_//max(c_,1)}"
        if p_ > max(pools) * 0.25:
            ax.text(i, p_ + max(pools) * 0.015, f"{p_:,}", ha="center",
                    fontsize=9, color=INK)
            ax.text(i, p_ / 2, note, ha="center", va="center",
                    fontsize=9.5, color="#ffffff", weight="bold")
        else:
            ax.text(i, p_ + max(pools) * 0.015, f"{p_:,}\n{note}", ha="center",
                    fontsize=8.5, color=INK, linespacing=1.4)
    ax.set_ylabel("candidate substitutions")
    ax.set_title("c  Narrowing the pool", fontsize=9, loc="left")
    ax.grid(axis="x", visible=False)

    fig.savefig(f"{FIG}/fig3_clinical_premise.png")
    plt.close(fig)


def fig_clinical_old():
    tol = pd.read_csv("results/final/position_tolerance.csv")
    acc = json.load(open("results/final/accessibility_summary.json"))
    fig, axes = plt.subplots(1, 2, figsize=(COL2, 3.5),
                             gridspec_kw={"width_ratios": [1.15, 1]})
    ax = axes[0]
    rng = np.random.default_rng(1)
    for i, (lbl, sel, c) in enumerate([
        ("other positions\n(n=261)", ~tol.is_clinical, GREY),
        ("clinically mutated\n(n=9)", tol.is_clinical, RED)]):
        v = tol.loc[sel, HEADLINE].dropna()
        ax.scatter(np.full(len(v), i) + rng.normal(0, 0.065, len(v)), v,
                   s=16 if i else 9, color=c, alpha=0.75 if i else 0.45,
                   edgecolor=SURFACE, linewidth=0.4, zorder=3)
        ax.hlines(v.median(), i - 0.26, i + 0.26, color=INK, lw=1.8, zorder=4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["other positions\n(n=261)", "clinically mutated\n(n=9)"])
    ax.set_ylabel("measured tolerance (mean meropenem fitness)")
    ax.set_title("Clinically mutated positions are not unusually tolerant",
                 fontsize=10, loc="left")
    ax.grid(axis="x", visible=False)
    s = json.load(open("results/final/summary.json"))
    ax.set_ylim(tol[HEADLINE].min() - 0.5, tol[HEADLINE].max() + 1.6)
    ax.text(0.02, 0.97, f"Mann–Whitney p = {s['mw_p']:.2f}    AUC = "
            f"{s['auc_measured_tolerance']:.3f}",
            transform=ax.transAxes, fontsize=8, color=INK2, va="top")

    ax = axes[1]
    stages = ["all\nsubstitutions", "single-nucleotide\naccessible",
              "accessible\nAND fit"]
    pools = [acc["n_total_measured"], acc["pool_1nt"], acc["pool_fit_accessible"]]
    clin = [acc["clin_all"], acc["clin_1nt"], acc["clin_fit_accessible"]]
    ramp = ["#9dc8f7", "#519ced", "#1b64be"]
    ax.bar(stages, pools, color=ramp, width=0.6)
    ax.set_ylim(0, max(pools) * 1.16)
    for i, (p_, c_) in enumerate(zip(pools, clin)):
        note = f"{c_} clinical\n1 in {p_//max(c_,1)}"
        if p_ > max(pools) * 0.25:  # fits inside the bar
            ax.text(i, p_ + max(pools) * 0.015, f"{p_:,}", ha="center",
                    fontsize=9, color=INK)
            ax.text(i, p_ / 2, note, ha="center", va="center",
                    fontsize=8.5, color="#ffffff", weight="bold")
        else:  # bar too short - stack both labels above it
            ax.text(i, p_ + max(pools) * 0.015, f"{p_:,}\n{note}", ha="center",
                    fontsize=8.5, color=INK, linespacing=1.4)
    ax.set_ylabel("candidate substitutions")
    ax.set_title("Narrowing the candidate pool", fontsize=10, loc="left")
    ax.grid(axis="x", visible=False)
    fig.savefig(f"{FIG}/fig3_clinical_premise.png")
    plt.close(fig)


def fig_landscape():
    d = pd.read_csv("results/final/merged_all.csv")
    M = np.full((len(AAS), 270), np.nan)
    for _, r in d.iterrows():
        if r.mut in AAS:
            M[AAS.index(r.mut), int(r.pos) - 1] = r[HEADLINE]
    cat = pd.read_csv("data/proc/ndm_variant_catalog.csv")
    allsub = sorted({s.strip() for m in cat.mutations.dropna()
                     for s in str(m).split(";")
                     if s.strip() and s.strip()[0].isalpha()
                     and s.strip()[-1].isalpha() and s.strip()[1:-1].isdigit()})

    # 270 positions across one 6.9 in row would give each cell 0.026 in, which
    # prints as a smear. Two tiers of 135 double the cell width at the cost of
    # height, and the protein reads left-to-right in both.
    HALF = 135
    fig, axes = plt.subplots(2, 1, figsize=(COL2, 5.2))
    norm = TwoSlopeNorm(vcenter=0, vmin=np.nanmin(M), vmax=np.nanmax(M))
    for tier, ax in enumerate(axes):
        lo, hi = tier * HALF, tier * HALF + HALF
        # extent puts the x axis in 1-indexed residue numbering, so the boxes
        # below can be placed at the residue number itself.
        im = ax.imshow(M[:, lo:hi], aspect="auto", cmap=DIVERGING, norm=norm,
                       interpolation="nearest",
                       extent=(lo + 0.5, hi + 0.5, len(AAS) - 0.5, -0.5))
        ax.set_yticks(range(len(AAS)))
        ax.set_yticklabels(AAS, fontsize=5.5)
        ticks = np.arange(lo + 10, hi + 1, 20)
        ax.set_xticks(ticks)
        ax.set_xticklabels(ticks, fontsize=7)
        ax.set_ylabel("substituted residue", fontsize=8)
        ax.grid(False)
        for m in allsub:
            p1, nw = int(m[1:-1]), m[-1]
            if nw in AAS and lo < p1 <= hi:
                ax.add_patch(plt.Rectangle((p1 - 0.5, AAS.index(nw) - 0.5), 1, 1,
                                           fill=False, edgecolor="#000000", lw=1.0))
    axes[1].set_xlabel("NDM-1 residue position")
    axes[0].set_title("Measured NDM-1 fitness landscape under meropenem  \u2014  boxes mark "
                      "the %d substitutions\ncarried by clinical NDM variants" % len(allsub),
                      fontsize=9, loc="left", pad=6)
    cb = fig.colorbar(im, ax=axes, pad=0.012, fraction=0.030)
    cb.set_label("fitness score", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    cb.outline.set_visible(False)
    fig.savefig(f"{FIG}/fig4_landscape.png")
    plt.close(fig)

def fig_supervised():
    f = "results/final/oof_gradient_boosting.csv"
    if not os.path.exists(f):
        return
    oof = pd.read_csv(f)
    d = pd.read_csv("results/final/merged_all.csv")
    m = oof.merge(d[["pos", "wt", "mut", HEADLINE]], on=["pos", "wt", "mut"])
    fig, ax = plt.subplots(figsize=(4.9, 4.4))
    hb = ax.hexbin(m[HEADLINE], m.oof_gradient_boosting, gridsize=42,
                   cmap=LinearSegmentedColormap.from_list(
                       "b", ["#f2f7fe", "#9dc8f7", "#338ced", "#1757ac", "#0e3d7e"]),
                   mincnt=1, linewidths=0)
    lo = min(m[HEADLINE].min(), m.oof_gradient_boosting.min())
    hi = max(m[HEADLINE].max(), m.oof_gradient_boosting.max())
    ax.plot([lo, hi], [lo, hi], color=BASE, lw=1, ls="--")
    r = spearmanr(m[HEADLINE], m.oof_gradient_boosting).correlation
    ax.text(0.04, 0.94, f"ρ = {r:.3f}\npositions held out", transform=ax.transAxes,
            fontsize=9.5, va="top", color=INK)
    ax.set_xlabel("measured meropenem fitness")
    ax.set_ylabel("predicted (out-of-fold)")
    ax.set_title("Supervised model, 10-fold CV grouped by position",
                 fontsize=10, loc="left")
    cb = fig.colorbar(hb, ax=ax, pad=0.015, fraction=0.045)
    cb.set_label("substitutions", fontsize=8)
    cb.outline.set_visible(False)
    fig.savefig(f"{FIG}/fig5_supervised.png")
    plt.close(fig)


def fig_scaling():
    b = pd.read_csv("results/final/benchmark_substitution.csv")
    sizes = {"esm2_t6_8M": 8, "esm2_t12_35M": 35, "esm2_t30_150M": 150,
             "esm2_t33_650M": 650}
    pts = [(v, b.loc[b.predictor == f"{k}/masked", HEADLINE].iloc[0])
           for k, v in sizes.items() if (b.predictor == f"{k}/masked").any()]
    if len(pts) < 3:
        return
    fig, ax = plt.subplots(figsize=(4.9, 3.6))
    x, y = zip(*pts)
    ax.plot(x, y, "-o", color=BLUE, lw=2, ms=7)
    for xi, yi in pts:
        ax.annotate(f"{yi:.2f}", (xi, yi), textcoords="offset points",
                    xytext=(0, 8), ha="center", fontsize=8, color=INK2)
    best = b[~b.predictor.str.startswith(("esm", "NDMGNN"))].iloc[0]
    ax.axhline(best[HEADLINE], color=AQUA, ls="--", lw=1.4)
    ax.text(10, best[HEADLINE] + 0.012, f"best non-PLM predictor "
            f"({best.predictor})", fontsize=7.5, color=AQUA)
    ax.set_xscale("log")
    ax.set_xlabel("ESM-2 parameters (millions)")
    ax.set_ylabel("Spearman ρ vs measured fitness")
    ax.set_title("ESM-2 scaling on NDM-1", fontsize=10, loc="left")
    fig.savefig(f"{FIG}/fig6_scaling.png")
    plt.close(fig)


def fig_temporal():
    f = "results/final/temporal.csv"
    if not os.path.exists(f):
        return
    r = pd.read_csv(f).sort_values("cutoff")
    fig, axes = plt.subplots(1, 2, figsize=(COL2, 3.5),
                             gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axes[0]
    ax.plot(r.cutoff, r.gbm_auc, "-o", color=BLUE, lw=2.2, ms=7,
            label="all held-out substitutions", zorder=4)
    if "new_pos_auc" in r:
        s = r.dropna(subset=["new_pos_auc"])
        ax.plot(s.cutoff, s.new_pos_auc, "--s", color=ORANGE, lw=1.8, ms=6,
                label="at positions never previously mutated", zorder=3)
    if "seen_pos_auc" in r:
        s = r.dropna(subset=["seen_pos_auc"])
        ax.plot(s.cutoff, s.seen_pos_auc, ":^", color=AQUA, lw=1.8, ms=6,
                label="at already-mutated positions", zorder=3)
    ax.axhline(0.5, color=BASE, ls="--", lw=1)
    ax.text(r.cutoff.max(), 0.513, "chance", fontsize=7.5, color=INK2, ha="right")
    ax.set_ylim(0.45, 1.0)
    ax.set_xlabel("freeze year (model sees nothing collected after this)")
    ax.set_ylabel("AUROC on substitutions that emerged later")
    ax.set_title("a  Prospective prediction of NDM substitutions",
                 fontsize=10, loc="left")
    ax.legend(fontsize=7.5, loc="lower left")

    ax = axes[1]
    w = 0.38
    x = np.arange(len(r))
    ax.bar(x - w/2, r.n_train_pos, w, color="#9dc8f7", label="known by freeze year")
    ax.bar(x + w/2, r.n_test_pos, w, color=BLUE, label="emerged later (held out)")
    ax.set_xticks(x)
    ax.set_xticklabels(r.cutoff, fontsize=8)
    ax.set_xlabel("freeze year")
    ax.set_ylabel("substitutions")
    ax.set_title("b  How the split shrinks", fontsize=10, loc="left")
    ax.legend(fontsize=7.5)
    ax.grid(axis="x", visible=False)
    fig.savefig(f"{FIG}/fig7_temporal.png")
    plt.close(fig)


def fig_enzymes():
    f = "results/final/gradient_across_enzymes.json"
    if not os.path.exists(f):
        return
    g = json.load(open(f))
    order = ["NDM-1", "VIM-2", "TEM-1"]
    cols = {"NDM-1": BLUE, "VIM-2": AQUA, "TEM-1": ORANGE}
    fig, axes = plt.subplots(1, 2, figsize=(COL2, 3.7),
                             gridspec_kw={"width_ratios": [1.15, 1]})

    ax = axes[0]
    for i, e in enumerate(order):
        rs = [r["rho"] for r in g[e]["readouts"]]
        ps = [r["p"] for r in g[e]["readouts"]]
        x = np.random.default_rng(0).normal(i, 0.055, len(rs))
        for xi, r, pv in zip(x, rs, ps):
            ax.scatter(xi, r, s=58, color=cols[e], zorder=3,
                       edgecolor="white", linewidth=1.4,
                       alpha=1.0 if pv < 0.05 else 0.45)
        ax.plot([i - 0.26, i + 0.26], [np.median(rs)] * 2,
                color=INK, lw=2.4, zorder=4)
    ax.axhline(0, color=BASE, ls="--", lw=1.1)
    ax.set_xticks(range(3))
    ax.set_xticklabels([f"{e}\n{g[e]['class']}" for e in order], fontsize=8.5)
    ax.set_ylabel("Spearman(position tolerance, BLOSUM62)\namong clinical substitutions")
    ax.set_title("a  Conservatism scales with constraint in the\n    metallo-enzymes only (CTX-M not testable)",
                 fontsize=9, loc="left")
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo - 0.07, hi)
    ax.text(0.02, 0.02, "solid = p < 0.05;  bar = median across readouts",
            transform=ax.transAxes, fontsize=7.5, color=INK2)

    ax = axes[1]
    acc = {"NDM-1": (97.8, 31.8), "VIM-2": (100.0, 34.4),
           "TEM-1": (93.6, 30.9), "CTX-M": (95.3, 31.0)}
    order = order + ["CTX-M"]
    x = np.arange(4); w = 0.37
    ax.bar(x - w/2, [acc[e][0] for e in order], w, color=BLUE, label="clinical")
    ax.bar(x + w/2, [acc[e][1] for e in order], w, color="#c9c9c9", label="all possible")
    for i, e in enumerate(order):
        ax.text(i - w/2, acc[e][0] + 2, f"{acc[e][0]:.0f}%", ha="center", fontsize=8)
        ax.text(i + w/2, acc[e][1] + 2, f"{acc[e][1]:.0f}%", ha="center", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(order, fontsize=8.5)
    ax.set_ylim(0, 118); ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("single-nucleotide accessible (%)")
    ax.set_title("b  Accessibility replicates in all four",
                 fontsize=9, loc="left")
    ax.legend(fontsize=8, loc="upper center", ncol=2, frameon=False,
              bbox_to_anchor=(0.5, 1.0))
    ax.grid(axis="x", visible=False)
    fig.savefig(f"{FIG}/fig8_enzymes.png")
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    for fn in [fig_benchmark, fig_leakage, fig_clinical_full, fig_landscape,
               fig_supervised, fig_scaling, fig_temporal, fig_enzymes]:
        try:
            fn()
            print(f"  ok  {fn.__name__}")
        except Exception as e:
            print(f"  FAIL {fn.__name__}: {type(e).__name__}: {e}")
    bad = []
    for f in sorted(os.listdir(FIG)):
        if not f.endswith(".png"):
            continue
        with open(os.path.join(FIG, f), "rb") as fh:
            w = struct.unpack(">I", fh.read(20)[16:20])[0]
        inches = w / 600.0
        flag = "" if inches <= COL2 + 0.02 else "  TOO WIDE for ASM"
        print("  %-28s %5.2f in%s" % (f, inches, flag))
        if flag:
            bad.append((f, inches))
    print("figures in", FIG)
    if bad:
        raise SystemExit("%d figure(s) exceed the %.1f in column: %s"
                         % (len(bad), COL2, ", ".join(n for n, _ in bad)))
