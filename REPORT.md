# NDM-1 mutational tolerance: a diagnosis of NDMGNN and a rebuilt benchmark

*Analysis date: 2026-12-20. All numbers below were computed in this workspace; every script is in `src/`.*

---

## Summary

The original study (`AHFE0924/NDMGNN`, Research Square preprint rs-9186498) reports that an
unsupervised ESM-2 + graph pipeline recovers known NDM-1 mutation hotspots at AUC 0.792 and
predicts novel ones. **That result is label leakage.** The score is computed from the variance
of ESM-2 embeddings across a set of NDM variant sequences that were themselves constructed by
applying the evaluation labels to NDM-1. The signal is non-zero only where the labels are.
Reproducing the described pipeline gives AUC 0.999, and the same pipeline scores **randomly
invented label sets at AUC 1.000**.

The premise was also out of date: the paper argues supervised learning is impossible for NDM-1
because only ~10 clinical mutations are known. Two deep mutational scans of NDM-1 have been
published, and the full clinical variant catalogue now holds 100 designations, not 15.

Rebuilt honestly on 5,041 measured substitutions, the picture is different and more interesting:

| | |
|---|---|
| Best zero-shot predictor | ESM-2 650M masked marginals, **ρ = 0.647** |
| Nearly as good, and free | weighted contact number (burial alone), **ρ = 0.640** |
| The two together, though | largely independent — **ρ = 0.743** from just those two features |
| Published NDMGNN score | **ρ = 0.117**; its core component **ρ = −0.239** (wrong sign) |
| Supervised, position-grouped CV | **ρ = 0.818** — supervision is not impossible, it just needed labels |
| Clinical positions, by position | AUC 0.619, p = 0.003 — weak but real |
| Clinical substitutions, by substitution | **AUC 0.718, p = 1.7 × 10⁻¹²** — the right unit |
| Single-nucleotide accessible | **98% of clinical substitutions vs 32% of all** |
| Replicates in other enzymes? | Conservatism and accessibility hold in all four (NDM-1, VIM-2, TEM-1, CTX-M: 98/100/94/95% accessible vs ~31%). Positional tests hold in the three with whole-protein scans. The constraint gradient splits by class: present in both metallo-enzymes, absent in the serine one |
| **Prospective test** (freeze at year Y, predict later) | **median AUROC 0.780**; 0.765 at positions never previously implicated |

The last two rows are the salvageable scientific contribution, and they point the opposite way
from the original framing.

---

## 1. What went wrong

### 1.1 The mechanism

From `jupnb:2629-2642`:

```python
# STEP 1: ESM EMBEDDING VARIANCE (Primary Signal)
# Positions that DIFFER between NDM variants have HIGH variance.
emb_stack = np.stack(all_embs, axis=0)     # (n_variants, n_residues, 1280)
esm_variance = np.var(emb_stack, axis=0).mean(axis=1)
```

and the evaluation labels, from `jupnb:1352`:

```python
known_positions = set(m['position'] for m in KNOWN_NDM1_MUTATIONS.values())
```

The variant sequences fed to ESM are built by applying `KNOWN_NDM1_MUTATIONS` to NDM-1. A
position where no variant differs has identical embeddings across the stack, so its variance is
near zero. The "primary signal" is therefore a smoothed indicator function of the label set. It
is not a prediction; it is a readout.

### 1.2 Quantitative reproduction

`src/ndmgnn_repro.py` reimplements the pipeline faithfully (α = 0.6, 2 propagation iterations,
adjacency = |i−j| ≤ 5 or Cβ–Cβ < 8 Å, 80:20 combination with the biophysical term):

```
cross-variant ESM-2 embedding variance
  at the 9 clinically mutated positions : mean 0.001425   min 6.17e-04
  at the 261 other positions            : mean 6.01e-05   max 7.23e-04
  ratio of means: 23.7x
  rank of each clinical position: {28:9, 74:4, 88:1, 95:7, 130:6, 152:5, 154:2, 222:3, 233:10}

  ESM variance only                 AUC 0.999
  after graph propagation           AUC 0.999
  combined 80/20 (published score)  AUC 0.994
  biophysics only                   AUC 0.580
```

The nine label positions occupy ranks 1–10 out of 270.

### 1.3 The control that settles it

Invent a fake set of "clinical" mutations at random positions, build variant sequences from
them, and run the identical code:

```
AUC against the fake labels: 1.000 (sd 0.000, n = 20 draws)
```

A pipeline with genuine predictive signal cannot score a random label set. This is the decisive
test and it costs about a minute to run.

### 1.4 Two further problems

- **The "novel predictions" are smoothing artifacts.** Table 5 lists 67, 85, 91, 73, 96. Real
  sites are 74, 88, 95. Two iterations of propagation over |i−j| ≤ 5 edges bleed label signal
  into neighbours 1–10 residues away. Every novel prediction sits in that window.
- **The reported numbers are internally inconsistent.** The paper reports AUC 0.792 for the
  combined score, but the described pipeline yields 0.994–0.999; and the paper's own Figure S1
  reports L2 = 0.221 and GNN = 0.208, both *below* chance. I could not reconstruct a
  configuration producing 0.792, and `mutation_scores.csv`, cited in Table S2, is absent from
  the repository. Something other than the described pipeline generated the published figures.

`compute_conservation_scores` has the same circularity, and the 80:20 weight was chosen on the
evaluation set. The "GNN" has no trainable parameters — it is fixed-weight averaging over a
graph, not a learned model.

![leakage](figs/fig2_leakage.png)

---

## 2. Ground truth that now exists

**Chen et al. 2024**, *Nat Commun* **15**:8441, [10.1038/s41467-024-52614-w](https://doi.org/10.1038/s41467-024-52614-w)
— deep mutational scan of NDM-1 across three antibiotics (ampicillin, cefotaxime, meropenem) at
three concentrations each. After tidying: **5,041 missense substitutions over all 270 positions**,
`data/proc/chen_ndm_fitness.csv`. Numbering is 1-indexed on the 270-aa precursor and matches
UniProt C7C422 at 270/271 positions. This is the benchmark used throughout.

**Mehlhoff & Ostermeier 2023**, *Mol Biol Evol* **40**(3), [10.1093/molbev/msad038](https://doi.org/10.1093/molbev/msad038)
— also an NDM-1 scan, but measured **in the absence of the antibiotic**: it reports collateral
fitness cost, not resistance. Only 0.2% of mutants were deleterious, so the landscape is nearly
flat. It is *not* a replication set for resistance and is not used as one here.

**Variant catalogue.** NCBI AMRFinderPlus Reference Gene Catalog 2026-10-29.1, cross-checked
against BLDB and CARD: **100 NDM designations, 98 with sequences, 96 with point substitutions,
90 distinct substitutions at 68 distinct positions** (`data/proc/ndm_variant_catalog.csv`). All
218 substitution calls match the NDM-1 reference residue — zero mismatches. The original study
used 15 variants and 9 positions.

> According to PubMed, the Chen et al. record is PMID 39349467 / PMC11442494.

---

## 3. Honest benchmark

31 predictors scored against measured meropenem fitness (0.25 µg/mL), Spearman ρ with
bootstrap 95% CIs. Full table in `results/final/benchmark_substitution.csv`.

![benchmark](figs/fig1_benchmark.png)

```
predictor                            n     rho           95% CI   common subset
esm2_t33_650M/masked              5041   0.647 [0.632, 0.663]        0.646
baseline/neg_wcn                  4472   0.640 [0.625, 0.658]        0.630
msa/msa_transformer               4075   0.629 [0.608, 0.646]        0.647
esm2_t33_650M/wtmarg              5041   0.629 [0.613, 0.645]        0.619
msa/chen_cde (published)          4075   0.620 [0.600, 0.636]        0.619
msa/chen_dca                      4075   0.576 [0.558, 0.594]        0.586
baseline/rsa                      4472   0.568 [0.549, 0.586]        0.549
esm1v_t33_650M/masked             5041   0.536 [0.517, 0.556]        0.527
struct/mpnn-v_48_020_conditional  4472   0.501 [0.478, 0.523]        0.530
msa/dca (Pfam, Meff/L = 13.6)     3363   0.474 [0.447, 0.500]        0.487
msa/eve_style_vae                 4075   0.360 [0.335, 0.386]        0.367
baseline/blosum62                 5041   0.260 [0.236, 0.283]        0.316
baseline/ndmgnn_biophysics        5041   0.219 [0.191, 0.248]        0.210
NDMGNN/ndmgnn_combined            5041   0.117 [0.089, 0.146]        0.146
NDMGNN/esm_var_norm               5041  -0.239 [-0.265, -0.211]     -0.130
```

**MSA Transformer ties ESM-2 650M.** On the 4,075 substitutions where both are defined it scores
0.629, and on the common subset where every predictor is defined it reaches **0.647 against
ESM-2's 0.646** — a dead heat. It is also highly redundant with ESM-2 (ρ = 0.885 between the two
scores), so it adds little on top. It was scored with grouped masking (16 forward passes rather
than 217), validated against exact one-at-a-time masking at Spearman **0.9994**, mean absolute
difference 0.094 — the approximation is not a meaningful source of error.

**ESM-1v underperforms ESM-2 here** (0.536 vs 0.647), which is the opposite of the usual
expectation for a variant-effect-specialised model. Caveat: only model 1 of the recommended
five-model ensemble was run, so this is a single member, not the published protocol.

**The EVE-style VAE result should not be read as an EVE benchmark.** At 0.360 it falls below
plain DCA (0.576) on the same alignment, whereas published EVE normally beats DCA. The
implementation here uses a plain Gaussian decoder rather than EVE's Bayesian sparse decoder, and
training was stopped at 4,000 steps with the loss still falling (−ELBO 662 → 169 → 76 → 44).
This number measures my shortcut, not the method. Run real EVE before citing anything here.

Three things worth noting.

**The published score ranks 25th of 31, and its core component has the wrong sign.** A predictor
that scores AUC 0.994 on the labels it was derived from correlates at ρ = 0.117 with measured
reality. That gap is the size of the leak.

**A single structural number nearly matches a 650M-parameter language model.** Weighted contact
number — how buried a residue is, computable from the PDB in seconds — reaches ρ = 0.640 against
ESM-2 650M's 0.647. Any NDM-1 method that does not beat burial is not doing useful work.
The original pipeline's biophysical term reaches 0.219.

**ESM-2 scales cleanly on this protein** (8M → 0.291, 35M → 0.391, 150M → 0.559, 650M → 0.647),
so the original study's use of 650M embeddings was reasonable; it was the construction around
them that failed.

![scaling](figs/fig6_scaling.png)

### 3.1 ESM-2 is not just a burial detector

Burial nearly matching a 650M-parameter model invites the obvious worry. It does not hold up
(`src/complementarity.py`, n = 4,075 substitutions where all three are defined):

| | ρ between predictors |
|---|---|
| ESM-2 650M vs weighted contact number | **+0.400** |
| ESM-2 650M vs Chen CDE | +0.556 |
| weighted contact number vs Chen CDE | +0.646 |

Out-of-fold Spearman, ridge, 10-fold CV grouped by position:

| features | ρ |
|---|---|
| ESM-2 650M alone | 0.626 |
| weighted contact number alone | 0.610 |
| Chen CDE alone | 0.615 |
| **ESM-2 + weighted contact number** | **0.743** |
| ESM-2 + CDE | 0.710 |
| CDE + weighted contact number | 0.673 |
| all three | 0.755 |

The language model and the structure carry substantially independent information: combining
them gains +0.117 over the best single predictor. The practical consequence is that **two
features — one PLM score and one number from the PDB — reach ρ = 0.743**, which is most of the
way to the full 31-feature model's 0.818. That is a cheap, reproducible baseline anyone working
on a β-lactamase can adopt.

### 3.2 Supervision is not impossible

The paper's central methodological claim is that supervised learning cannot work here because
labels are too few. With 5,041 labels and 10-fold cross-validation **grouped by residue
position** (so no position appears in both train and test):

| model | out-of-fold Spearman |
|---|---|
| RidgeCV | **0.818** [0.808, 0.828] |
| HistGradientBoosting | 0.814 [0.802, 0.825] |
| best single zero-shot predictor | 0.646 |

![supervised](figs/fig5_supervised.png)

Supervision was impossible with 10 labels, not in principle.

---

## 4. The clinical question, properly tested

The original study's claim is that clinically mutated positions are unusually tolerant. With the
full catalogue this can be tested at n = 68 instead of n = 9.

![clinical](figs/fig3_clinical_premise.png)

**By position (the paper's framing): weak.** Clinical positions mean tolerance −1.765 vs −2.692,
Mann–Whitney p = 0.0032, AUC = 0.619 [0.542, 0.692]. Real, but a coin-flip-and-a-half. With the
9 positions the original study used, the same test gives p = 0.49, AUC = 0.568 — nothing.

**By substitution: much stronger.** The 89 measured clinical substitutions sit at a median 74th
percentile of fitness, p = 1.7 × 10⁻¹², AUC = 0.718 [0.675, 0.762].

**Why the difference, and why it matters.** The two most reused positions in the entire catalogue
are the *least* tolerant:

| substitution | variants carrying it | substitution percentile | position percentile |
|---|---|---|---|
| M154L / M154V | 56 | 84 / 81 | **39** |
| V88L | 45 | 78 | **37** |
| A233V | 7 | 65 | **37** |
| D130G / D130N | 14 | 93 / 86 | 92 |

Position 154 is intolerant on average (mean fitness −3.14) yet M154L is at the 84th percentile.
Clinical evolution is not finding tolerant *positions* — it is finding the one or two
chemically conservative substitutions that a constrained position will accept. Every entry in
the "fit substitution at an intolerant position" quadrant is a conservative swap: M→L, M→V,
V→L, A→V, L→I, I→L, G→A.

**This means the original study's unit of analysis was wrong.** Scoring positions discards the
information that matters. It is also why position-level prediction is hard for every predictor
tested — the best AUC for recovering the 68 clinical positions is 0.633 (B-factor), and
*measured DMS tolerance itself* only reaches 0.619. The ceiling on the paper's task is low
because the task is mis-specified.

### 4.1 The mechanism, quantified

The pattern above is not an artifact of four hand-picked examples (`src/conservatism.py`):

| | clinical | all others | p |
|---|---|---|---|
| BLOSUM62 | **−0.21** | −1.41 | 5.3 × 10⁻¹³ |
| −\|Δ hydropathy\| | −2.63 | −3.50 | 2.8 × 10⁻⁴ |
| −\|Δ volume\| | −30.3 | −49.3 | 1.0 × 10⁻⁷ |

Clinical substitutions are chemically conservative by every measure. And conservatism tracks
constraint:

- At **intolerant** positions (bottom half), clinical substitutions have BLOSUM62 **+0.22** vs
  −1.45 for everything else (p = 6.1 × 10⁻⁸), and sit at only the 59th fitness percentile.
- At **tolerant** positions, clinical substitutions are less conservative (BLOSUM62 −0.46) and
  reach the 82nd percentile.
- Across all 89 clinical substitutions, **Spearman(position tolerance, BLOSUM62) = −0.274,
  p = 0.0095** — the more constrained the position, the more conservative the substitution that
  actually emerged.

This is a coherent mechanism rather than a correlation: at a tolerant position almost anything
works, so clinical variants use a broad range of substitutions; at a constrained position only a
near-isosteric swap preserves function, and that is precisely what is observed.

**This gradient turns out to track enzyme class** (§5a). It is absent in TEM-1 (ρ = +0.052,
p = 0.52) but present in VIM-2 (ρ = −0.389, p = 0.050), the other B1 metallo-β-lactamase tested.
Across every available readout both metallo-enzymes are negative (median ρ −0.26 and −0.22)
while the serine enzyme sits at zero with mixed signs — and TEM-1 has the largest clinical set
of the three, so this is not a power artefact. Two metallo-enzymes do not establish a class
property, but it is no longer an NDM-1 idiosyncrasy.

---

## 5. Codon accessibility — the factor the original study omitted

A substitution that needs two nucleotide changes is far less likely to appear clinically,
regardless of fitness. Using the real 813-bp *bla*<sub>NDM-1</sub> CDS (verified to translate
exactly to NDM-1):

- **98% of clinical substitutions (87/89) are single-nucleotide accessible, versus 32% of all
  measured substitutions.**
- Among accessible substitutions, clinical ones are enriched for high fitness: OR 2.56,
  Fisher p = 3.6 × 10⁻⁵.

Candidate pool narrowing:

| filter | pool | clinical | density |
|---|---|---|---|
| all measured substitutions | 5,041 | 89 | 1 in 57 |
| single-nucleotide accessible | 1,601 | 87 | 1 in 18 |
| accessible **and** top-quartile fitness | 446 | 42 | 1 in 11 |

Accessibility alone is a stronger filter than fitness alone. Combining them concentrates clinical
substitutions six-fold. This is a genuinely useful surveillance prior and the original study did
not consider it at all.

Note the honest ceiling: 446 substitutions remain as plausible as the ones that actually emerged.
This narrows a watchlist; it does not predict the next variant.

---

## 5a. Does it replicate? TEM-1, VIM-2 and CTX-M as independent tests

The strongest objection to §4–§5 is that it is one enzyme. So the whole analysis was repeated in
**TEM-1**, a class A serine β-lactamase — different fold family, different catalytic mechanism,
different DMS, different variant catalogue (`src/tem_replication.py`).

Data: Stiffler et al. 2015 DMS (4,997 substitutions, ampicillin 2500 µg/mL, the strongest
selection, as the analogue of meropenem 0.25) and the NCBI/BLDB TEM catalogue (253 alleles kept
after dropping sequence-less entries and alleles with more than 7 substitutions, which the
curators' own notes flag as probably misassigned). 158 distinct clinical substitutions at 109
positions, all with a DMS measurement, wild-type identity verified at every position in both
Ambler and sequential numbering.

Since then a **third enzyme** has been added: **VIM-2**, like NDM-1 a class B1
metallo-β-lactamase, using the Chen 2020 scan (5,246 substitutions at 266 positions) and the
natural-variant catalogue published with it. The clinical set was restricted to the VIM-2 clade
— VIM-1/7/13 clade members differ from VIM-2 by 25–33 substitutions (VIM-7 itself by 70),
against 1–6 within the VIM-2 clade, which is divergence, not
point evolution — leaving 27 substitutions at 23 positions from 29 sequences. That is a much
smaller set than NDM-1 or TEM-1, so VIM-2 is the least powered of the three.

| test | NDM-1 (B1 metallo) | VIM-2 (B1 metallo) | TEM-1 (A serine) |
|---|---|---|---|
| Clinical substitutions measured | 89 | 26 | 141 |
| Position level: clinical positions more tolerant | AUC 0.619, p = 0.003 | AUC 0.604, p = 0.049 | AUC 0.581, p = 0.028 |
| Substitution level beats position level | AUC 0.718, p = 2×10⁻¹² | AUC 0.753, p = 4×10⁻⁶ | AUC 0.629, p = 2×10⁻⁷ |
| Clinical substitutions are conservative | −0.21 vs −1.41, p = 5×10⁻¹³ | +0.08 vs −1.10, p = 2×10⁻⁵ | −0.28 vs −1.42, p = 2×10⁻¹⁷ |
| Single-nucleotide accessible | 98% vs 32% | **100% vs 34%** | **94% vs 31%** |
| Conservatism increases with constraint | ρ = −0.274, p = 0.0095 | **ρ = −0.389, p = 0.050** | **ρ = +0.052, p = 0.52** |

**The first four hold in all three enzymes.** The fifth splits them by class, which is the
interesting part. Because VIM-2's result is borderline at n = 26, the gradient was recomputed
across every available readout of each enzyme rather than the pre-specified one alone:

| enzyme | class | readouts | median ρ | all negative | p < 0.05 |
|---|---|---|---|---|---|
| NDM-1 | B1 metallo | 9 | −0.263 | yes | 7 |
| VIM-2 | B1 metallo | 9 | −0.219 | yes | 1 |
| TEM-1 | A serine | 7 | −0.015 | no | 0 |

Both metallo-enzymes are negative under every readout with closely similar medians; the serine
enzyme sits at zero with mixed signs, despite having the **largest** clinical set and therefore
the tightest interval around its null. The split follows enzyme class, not sample size. With two
metallo-enzymes and one serine enzyme this is a hypothesis about class, not an established
generalisation — and VIM-2 on its own would not support it. Readouts within an enzyme share
substitutions and are correlated, so the sign consistency is descriptive, not a combined test.

### A fourth enzyme: CTX-M, and what it cannot do

CTX-M-14 is a second class A serine enzyme and would be the natural test of whether the TEM-1
null generalises across class A. **It cannot serve that role.** The only published CTX-M scans
randomise **17 active-site positions**, not the whole protein (Judge et al. 2023 *Commun Biol*
6:35; Judge et al. 2024 *PNAS* 121:e2313513121). Those positions were chosen precisely because
they are catalytically critical, so positional tolerance among them is range-restricted by
construction, and only **8 of the 53 clinical positions (13 of 64 substitutions)** fall inside
the scanned set. A correlation computed on a deliberately restricted predictor is attenuated
toward zero regardless of the truth, so a null here would be uninformative — it would look
exactly like the TEM-1 result whether or not the hypothesis is right. I did not run it.

I checked whether another class A enzyme could substitute: there is no published whole-protein
resistance DMS for KPC, SHV or any other class A β-lactamase. **TEM-1 is the only one.** So the
class claim rests at two metallo-enzymes versus one serine enzyme, and strengthening it needs a
new experiment, not a reanalysis.

What CTX-M *can* test are the two findings that need no fitness data. Using the 75 alleles of
the CTX-M-9 cluster (same clade logic as VIM-2: distances from CTX-M-14 are cleanly bimodal,
0–5 then a gap to 18+), 64 substitutions at 53 positions, wild-type agreement 64/64:

| test | CTX-M-14 result |
|---|---|
| Clinical substitutions are conservative | BLOSUM62 −0.17 vs −1.36, p = 2.6×10⁻¹¹ |
| Single-nucleotide accessible | **95.3% vs 31.0%**, OR 46.9, p = 6.4×10⁻²⁸ |

Both hold. That puts the two most robust findings in **four enzymes across two classes**, with
the accessible-fraction baseline landing at 31–34% every time — the genetic code's own value.

The accessibility funnel replicates in direction in all three with full scans — 1 in 35 → 12 → 9 for TEM-1,
1 in 202 → 69 → 33 for VIM-2 (sparser because its clinical set is so much smaller), against
1 in 57 → 18 → 11 for NDM-1. VIM-2's 100% accessible is 26 of 26, which leaves the odds ratio
undefined; the proportion is the honest statistic there.

Two caveats inherited from the TEM data. NCBI and BLDB agree on 234/234 alleles but frequently
cite the same GenBank record, so this is faithful transcription rather than independent
confirmation; and some deposited TEM sequences appear mislabelled, which is why high-substitution
alleles were excluded. Both are documented in `data/proc/README_tem.md`.

## 6. The measured landscape

![landscape](figs/fig4_landscape.png)

The honest version of the original Figure S3 — measured, not inferred. Boxes mark substitutions
observed in clinical NDM variants. The active-site residues (H120, H122, D124, H189, C208, H250,
all with RSA ≈ 0 and Cβ–Zn 3.2–5.7 Å in 3SPU) are uniformly intolerant, as expected, and carry no
clinical substitutions.

---

## 6a. A validated emergence model

The association tests above say clinical substitutions are *different*. The harder question is
whether that difference is usable for prediction. `src/emergence_model.py` builds a classifier
for "is this substitution observed in a clinical NDM variant", evaluated by 10-fold CV **grouped
by position**, so the model never sees M154V in training and then scores itself on M154L.
Positives are 1.6% of the data, so average precision (AP) is the headline, not AUROC.

Both estimators are shown for every row. Quoting one per row (as an earlier draft of this
report did) mixes logistic and gradient-boosted numbers and overstates the ablation effect.

| model | features | AP logistic | AP gbm | AUROC logistic | AUROC gbm |
|---|---|---|---|---|---|
| **deployable** | sequence + structure only, no DMS | 0.104 (6.5×) | 0.096 (6.0×) | 0.876 | 0.833 |
| **oracle** | adds measured DMS fitness | 0.113 (7.1×) | **0.151 (9.4×)** | 0.877 | 0.835 |
| ablation | deployable minus codon accessibility | 0.071 (4.5×) | 0.060 (3.7×) | 0.770 | 0.742 |

Two things follow.

**Codon accessibility is not one feature among many — it is most of the model.** Permutation
importance (on the gradient-boosted deployable model): `min_nt` drops AP by **0.274**; the next
feature (Δ volume) drops it by 0.023, a more than tenfold gap. Removing accessibility costs
about a third of AP in both estimators (0.104 → 0.071 logistic; 0.096 → 0.060 gbm). No single
feature on its own does much (measured fitness AP 0.040, codon distance 0.054, ESM-2 0.043) —
the signal is in the combination, with accessibility as the backbone.

**But be honest about the absolute numbers.** AP 0.10–0.15 means that of the top 50 ranked
candidates, 7–8 are real (precision@50 = 0.14 gbm, 0.16 logistic), and the top 100 captures
17–22% of known
clinical substitutions. That is a genuinely useful prioritisation tool for surveillance — 6–9×
better than chance — and it is not a predictor of the next variant. Any claim stronger than
"ranked watchlist" would be overselling it.

A visible failure mode worth reporting rather than hiding: the deployable model's top-ranked
candidates include H120N, H120Q and H250Q — zinc-coordinating active-site residues whose
measured fitness is −5.0, −4.3 and −3.5. They rank highly because they are single-nucleotide
accessible, and without a DMS the deployable model has no way to know they are catalytically
dead. This is exactly why the oracle model outperforms it, and it argues that a deployable
surveillance tool needs a trustworthy *computational* fitness estimate, not just accessibility
and conservation. `results/final/watchlist.csv` holds the ranked list.

## 6b. The prospective test

Everything above is retrospective. The question that actually matters for surveillance is
whether the model, knowing only what was known in year Y, ranks the substitutions that emerge
*after* Y. `src/temporal.py` runs that test.

**Dates.** Isolate collection dates were assembled for the catalogue
(`src/build_collection_dates.py`): **79 of 100 alleles have a real collection date** — 43 from
GenBank `/collection_date`, 36 from NCBI Pathogen Detection over 40,774 blaNDM-carrying isolate
rows — spanning **2007–2026** with no year holding more than 10 alleles. 19 have only a deposit
date (left blank, not substituted) and 2 have nothing. Pathogen Detection metadata contains
impossible years (1900, 1943), so a floor of 2006 was applied, anchored on the documented index
isolate; 60 records were rejected by it and counted rather than silently dropped. With that
floor NDM-1 lands on 2007, independently matching its GenBank type isolate's
`/collection_date="09-Jan-2007"`. Median (collection year − first report year) = **−2**, and
73/79 are ≤ 0 — collection precedes publication, which is what genuine isolate dates look like
and what deposit dates would not.

**Design.** For each cutoff year, the model is fitted using *only* substitutions already
collected by that year, then ranks everything not yet seen. Post-cutoff substitutions are the
held-out positives. No post-cutoff information enters training, and the features are purely
sequence- and structure-derived — no allele identity or numbering, which correlates strongly
with date and would otherwise hand the model the answer.

| freeze year | train positives | held-out positives | AUROC | AP | vs chance |
|---|---|---|---|---|---|
| 2016 | 15 | 36 | 0.685 | 0.029 | 3.3× |
| 2017 | 18 | 33 | 0.770 | 0.038 | 4.7× |
| **2018** | 21 | 30 | **0.830** | 0.059 | 7.9× |
| 2019 | 26 | 25 | 0.790 | 0.037 | 6.0× |
| 2020 | 34 | 17 | 0.812 | 0.040 | 9.6× |
| 2021 | 42 | 9 | 0.780 | 0.048 | 21.5× |
| 2022 | 43 | 8 | 0.713 | 0.020 | 10.3× |
| **median** | | | **0.780** | **0.038** | |

![temporal](figs/fig7_temporal.png)

**It is not just re-finding known hotspots.** Splitting the held-out positives by whether their
position already carried a pre-cutoff substitution:

| | median AUROC |
|---|---|
| substitutions at an already-mutated position | 0.876 |
| **substitutions at a genuinely new position** | **0.765** |

The easier case is easier, as expected — but the great majority of held-out positives (26 of 30
at the 2018 freeze) are at new positions, and performance there holds at 0.765. The model has
prospective signal for substitutions at positions never previously implicated, which is the
case surveillance actually needs.

**Four caveats that belong in the methods.**

1. **The held-out set is incomplete, and the gap is where it hurts.** 16 of the 21 undated
   alleles were first reported in 2020 or later, so they would mostly fall in the post-freeze
   set. The post-2019 positive set covers roughly 40 of a true ~56. Report this as *recall over
   the datable subset*, not recall; the true value is an underestimate.
2. **Detection date is not emergence date.** For five alleles the collection date provably
   postdates the paper naming them — surveillance never sequenced the original isolate. More
   broadly, routine WGS scaled up only after ~2015, so Pathogen Detection dates for pre-2015
   alleles are biased late.
3. **Five alleles rest on a single early metadata record** (NDM-2, -15, -27, -29, -59), each at
   least three years before the next isolate of that allele. These are flagged in the data and
   the split should be sensitivity-tested with them moved to their second-earliest date.
4. **AP is low in absolute terms** (0.02–0.06). As with §6a, this is a prioritisation signal,
   not a forecast. The honest headline is AUROC ~0.78, not the eye-catching 21.5× enrichment at
   the 2021 freeze, which reflects a tiny positive set.

## 7. What to do with this

The leakage finding alone is not a paper. The combination below is.

**Reframe as:** *"Clinical NDM variants exploit conservative substitutions at constrained
positions, not tolerant positions: a codon-aware analysis of 100 variants against the measured
fitness landscape."*

That paper has four real contributions:

1. **The unit-of-analysis result** (§4), **replicated in a second enzyme** (§5a) — position-level
   tolerance is the wrong frame; the substitution is the right unit, in all three enzymes.
   This reframes how resistance-variant emergence is modelled.
2. **Codon accessibility as the dominant filter** (§5) — 98% vs 32% in NDM-1, 94% vs 31% in
   TEM-1 and VIM-2, with a usable funnel in all three. This is the most robust finding in the study.
3. **An honest zero-shot benchmark for a β-lactamase** (§3), with two results worth having on
   record: burial alone matches a 650M-parameter PLM, yet the two are largely independent and
   combine to ρ = 0.743 (§3.1). A two-feature baseline that cheap is useful to the field.
4. **A reproducible leakage control** (§1.3) — the fake-label test generalises to any
   variance-across-known-variants method, and that family of methods is not rare.
5. **A prospective validation** (§6b) — freezing at a year and predicting what emerges later,
   at median AUROC 0.780 and 0.765 at previously unimplicated positions. Most variant-emergence
   papers never attempt this; it is what separates a surveillance claim from a correlation.

The leakage analysis belongs in the paper as a short methods-level cautionary note, or as a
standalone comment — not as the headline. It is more useful as a worked example of a control
everyone should run than as a takedown.

### Before submitting

- ~~The temporal test~~ — **done** (§6b). Real isolate collection dates were obtained for 79 of
  100 alleles; the prospective test gives median AUROC 0.780. The three data caveats in §6b must
  travel with the result.
- ~~Cross-enzyme validation~~ — **done** (§5a) in **TEM-1 and VIM-2**. The VIM-2 fitness table
  was not in the Chen 2024 supplement, as I first thought; it is Supplementary file 2A of Chen,
  Fowler & Tokuriki 2020 (eLife 9:e56707), which also publishes its own natural-variant
  catalogue. The constraint×conservatism gradient now looks class-specific rather than
  NDM-specific: present in both B1 metallo-enzymes, absent in the class A serine enzyme.
  **The remaining weak link is VIM-2's n = 26.** CTX-M was tried as the second class A enzyme
  and cannot serve (§5a: active-site-only scan); no other class A β-lactamase has a
  whole-protein resistance DMS. Turning the two-vs-one pattern into a real class claim now
  needs a new scan — a full class A enzyme, or a third metallo-enzyme such as IMP.
- **Sensitivity-test the five lone-early-record alleles** (§6b caveat 3) by moving them to their
  second-earliest collection date and re-running `src/temporal.py`. Cheap, and a reviewer will
  ask.
- **Run the real EVE**, and the full five-model ESM-1v ensemble. The VAE here is a shortcut that
  underperforms DCA (§3) and the ESM-1v figure is one model of five. Neither is likely to change
  the headline — MSA Transformer, the strongest candidate to beat ESM-2, only tied it — but both
  are loose ends a reviewer will pull.
- **Try a structure-aware PLM** (SaProt, ESM-3 or ESM-C). Given that burial alone reaches 0.640
  and is largely independent of ESM-2 (§3.1), a model that sees structure and sequence jointly is
  the most promising untried direction, and none was run here (SaProt needs Foldseek 3Di tokens,
  which would not install cleanly on this machine).
- **Chen's DMS is an *E. coli* MIC-style selection.** It is the best available proxy for clinical
  resistance, not clinical resistance itself. Say so explicitly.

---

## Reproducing

```
python src/common.py              # sequence, variants, label-set proof
python src/esm_scores.py          # ESM-2 8M/35M/150M/650M + ESM-1v
python src/msa_transformer.py --rows 128 --groups 16 --validate
python src/eve_vae.py             # EVE-style VAE (see caveat in section 3)
python src/build_msa.py           # Pfam PF00753 pass 1
python src/extract_msa.py         # pass 2 -> positions 72-250
python src/msa_models.py          # profile + mean-field DCA
python src/chen_msa.py            # Chen's curated B1 alignment + published CDE
python src/structure.py           # 3SPU: RSA, WCN, contacts, Zn distances
python src/mpnn_scores.py         # ProteinMPNN x4
python src/baselines.py           # BLOSUM62, biophysics, NDMGNN's own term
python src/ndmgnn_repro.py        # reproduction + fake-label control
python src/accessibility.py       # codon reachability from the real CDS
python src/evaluate.py            # the benchmark
python src/clinical_expanded.py   # full 100-variant catalogue analysis
python src/conservatism.py        # the constraint/conservatism mechanism
python src/complementarity.py     # is ESM-2 just burial?
python src/emergence_model.py     # the validated ranking model + watchlist
python src/tem_replication.py     # does it replicate in TEM-1?
python src/vim_prep.py            # VIM-2 fitness + VIM-2-clade catalogue
python src/vim_replication.py     # does it replicate in VIM-2?
python src/ctxm_prep.py           # CTX-M-9 cluster catalogue from the NCBI AMR catalogue
python src/ctxm_replication.py    # the two DMS-free tests in CTX-M
python src/gradient_across_enzymes.py  # the gradient, all readouts, all 3 scanned enzymes
python src/build_collection_dates.py  # isolate collection dates
python src/temporal.py            # the prospective freeze-and-predict test
python src/figures.py             # figures
```

### Validation performed

| check | result |
|---|---|
| Variant construction vs label set | varying positions == label set exactly |
| DMS wild-type vs UniProt C7C422 | 270/271 match, 1-indexed |
| Pfam reference row reconstructs NDM-1 | exact, positions 72–250, 179 columns |
| Catalogue substitutions vs reference | 218/218 wild-type residues match |
| 3SPU active site | H120/H122/D124/H189/C208/H250, RSA ≈ 0 |
| 3SPU contact graph mean degree | 10.7 (paper claimed 8–12) |
| *bla*<sub>NDM-1</sub> CDS translation | 5/5 NCBI records → exact NDM-1 |
| Pfam MSA depth | Meff 2425.9, Meff/L 13.6 |
| ProteinMPNN inter-model agreement | ρ 0.757–0.904 |

### Limitations

- Single DMS source for resistance; Mehlhoff measures a different quantity and cannot replicate it.
- Deposit years are upper bounds on emergence, so no temporal forecast is attempted here.
- The clinical "positives" are 68 positions out of 270 — the negative set certainly contains
  substitutions that are viable but simply have not been sampled yet.
- No cross-enzyme (VIM/IMP) validation.
