# Clinically observed NDM-1 substitutions are codon-accessible: a prospectively validated model of resistance-variant emergence

**Author.** Amir Hezekiah Espanto

**Affiliation.** Independent researcher, Philippines

**Correspondence.** Amir Hezekiah Espanto — amirhezekiah.espanto@gmail.com

**Running title.** Codon accessibility predicts β-lactamase variants

**ORCID.** [optional but recommended — free to register at orcid.org]

---

## ABSTRACT

Carbapenem resistance mediated by the New Delhi metallo-beta-lactamase (NDM) is a
leading antimicrobial-resistance threat, with more than one hundred named alleles since 2009.
Which substitution appears next is usually approached by asking which positions tolerate
mutation. That framing is wrong.
Combining a published deep mutational scan of NDM-1 (5,041 missense substitutions) with a
curated catalogue of 100 NDM designations, we find that clinically mutated positions are only
weakly more tolerant than others (AUROC 0.619), whereas the substitutions that occur
clinically are strongly enriched for high fitness (AUROC 0.718). Positions 154 and 88 rank in
the bottom 40% for tolerance, yet M154L and V88L reach the 84th and 78th fitness percentile.
The resolving factor is mutational accessibility: 98% of clinical substitutions are reachable
by a single nucleotide change, against 32% of all possible substitutions. They are also
conservative (BLOSUM62 -0.21 versus -1.41), but conditioning on accessibility retains only 35%
of that gap, so conservatism is largely a consequence of the genetic code.
In a classifier using only sequence and structure features, codon accessibility dominates
every other predictor in permutation importance. We validate the model prospectively: using
isolate collection dates recovered for 79 alleles, a model frozen at a given year ranks
substitutions that emerge subsequently at median AUROC 0.780, and 0.765 when restricted to
positions never previously implicated. The principal findings replicate in TEM-1, CTX-M-14 and
VIM-2. We provide a ranked watchlist of unobserved substitutions; its six- to ninefold
enrichment over chance makes it a surveillance triage tool, not a forecast.

## IMPORTANCE

Knowing which resistance mutations will appear before they spread would let
surveillance watch for them deliberately instead of cataloguing them afterwards. Attempts to do
this have concentrated on working out which positions in a resistance enzyme can tolerate
change. We show that this is the wrong question to ask. Across four beta-lactamases, the
positions that mutate in clinical isolates are barely more tolerant than average, while the
particular amino-acid changes that occur are strongly non-random: they are overwhelmingly
reachable by a single DNA base change, and chemically conservative mostly in consequence. What
the genetic code can reach, rather than what the protein will tolerate, is the dominant
constraint. A model built on that principle and frozen at a past year ranks the substitutions
that emerged afterwards, including at positions with no previous clinical history. The work
reframes resistance prediction around mutational accessibility and supplies a ranked watchlist
for genomic surveillance.

**Keywords.** antimicrobial resistance; NDM-1; β-lactamase; deep mutational scanning; mutational
accessibility; protein language models; molecular surveillance

---

## INTRODUCTION

Antimicrobial resistance is among the largest contributors to global mortality attributable to
infectious disease (1), with forecasts projecting a continued rise to 2050
(2); carbapenem-resistant Enterobacterales sit in the highest-priority tier of the
WHO bacterial priority pathogens list (3). Carbapenems are a last-line therapy for
serious Gram-negative infection, and carbapenemases — β-lactamases capable of hydrolysing them —
are therefore of particular concern. The New Delhi metallo-β-lactamase, first described in 2009
from a *Klebsiella pneumoniae* isolate (4), is a zinc-dependent class B1 enzyme
(5, 6) that hydrolyses nearly all β-lactams except the
monobactams, is typically plasmid-borne. Within a year of its description it was reported as an emerging
international problem (7), and it has since disseminated worldwide
(8, 9, 10), with carbapenemase epidemiology reviewed
in (11). Its zinc centre and catalytic mechanism have been characterised
structurally and by mass spectrometry (6, 12).

Since its description the NDM family has diversified: the NCBI Reference Gene Catalog
(13) currently lists on the order of one hundred named alleles, most
differing from NDM-1 by one to three amino-acid substitutions. Several of these substitutions
have measurable phenotypic consequences — M154L and V88L in particular recur across many alleles
and have been associated with altered zinc affinity and carbapenem hydrolysis
(14, 15, 16) — and new designations continue to be assigned. Anticipating which
substitutions will appear next would be useful for diagnostic assay design and for prioritising
variants in genomic surveillance.

### Prior framings and their limits

The question is commonly posed at the level of residue *position*: which positions in the enzyme
are "hotspots", or are tolerant enough to accept mutation without loss of function. This framing
is natural when the available data are a handful of known clinical mutations, and it underlies
both sequence-conservation and structure-flexibility approaches. It has two weaknesses. First,
tolerance at a position is a property of the average over nineteen substitutions, most of which
never occur; second, and more seriously, with only a few known mutations the framing invites
circular evaluation, in which a score derived from the set of known variants is then assessed on
its ability to recover those same variants. We quantify one instance of this failure mode in
“A classifier for clinical emergence, and a leakage control” and supply a control that detects it.

A second line of work predicts the functional effect of substitutions directly. Unsupervised
variant-effect predictors have improved rapidly: Potts-model and direct-coupling approaches
infer epistatic constraints from multiple sequence alignments (17, 18),
variational models such as EVE learn a generative distribution over homologues
(19), and protein language models score substitutions zero-shot from sequence alone
(20, 21, 22, 23). Hybrid and
structure-aware successors combine these signals: GEMME couples evolutionary conservation with
a fitness model (24), Tranception and TranceptEVE blend autoregressive prediction
with alignment retrieval (25, 26), and SaProt tokenises
structure alongside sequence (27). Structure-conditioned inverse-folding
models provide an orthogonal signal (28). These are now systematically
benchmarked (29). However, predicting that a substitution is *tolerated* is not
the same as predicting that it will be *observed*: the latter additionally requires that the
substitution be reachable by mutation and that it confer or preserve an advantage under
selection.

### Mutational accessibility

That reachability constrains adaptation is well established, and in this very enzyme family.
Weinreich and colleagues showed that of the 120 mutational orders by which five TEM-1
substitutions could accumulate, only a small minority are accessible under strong selection
(30). Firnberg and Ostermeier went further and asked directly how the
architecture of the genetic code shapes adaptation, using TEM-1 together with two influenza
hemagglutinin-inhibitor genes: they report that a codon can reach only about six of the
nineteen possible amino-acid substitutions by a point mutation — roughly 32% of substitution
space — and that the code is nonetheless biased such that adaptive substitutions are enriched
among the accessible ones by up to 40% (39.6% for TEM-1 cefotaxime resistance; meta-analysis
across their four selections p = 0.0027) (31). Salverda and colleagues reviewed natural versus laboratory TEM evolution
and explicitly anticipated substitutions not yet seen in nature (32).

We therefore do not claim that codon accessibility matters, or that it constrains β-lactamase
evolution; that is known, and our own accessible fraction of all substitutions (32%) reproduces
the published baseline. Our contribution is different in three respects. First, the prior
quantitative work measures *laboratory-selected* adaptive mutations drawn from comprehensive
codon libraries, which by construction contain multi-nucleotide codon substitutions; we measure
*clinically observed* substitutions, where the mutational supply is natural. Second, we compare
accessibility directly against measured fitness as a filter on the same substitution space, and
find it the stronger of the two. Third, we ask whether it supports prospective ranking. The
filter itself is already applied this way outside this enzyme family: a recent deep mutational
scan of the EGFR kinase domain restricted its candidate resistance mutations to those reachable
by a single nucleotide, on the stated grounds that complex codon changes are less likely to
arise in patients, and one surviving candidate was later observed in two treated patients
(33). What has not been tested, to our knowledge, is whether reachability ranks
substitutions quantitatively rather than only admitting or excluding them.

We are explicit about what is and is not surprising in the headline number. That 98% of clinical
substitutions are single-nucleotide accessible is close to what one should expect a priori, since
clinical variants arise predominantly by point mutation; read as a discovery it would be nearly
tautological. Its value is as a quantitative filter: it means roughly two-thirds of the
substitution space that a fitness-based model would otherwise weigh is effectively unreachable,
and that excluding it concentrates the candidate pool threefold (“Codon accessibility dominates”).

### Ground truth

The decisive change since earlier work on NDM variant prediction is the availability of
measured fitness landscapes. Deep mutational scanning (34) now provides near-complete
substitution-level phenotypes for several β-lactamases; results are increasingly deposited in
MaveDB (35, 36). For NDM-1, Chen and colleagues measured 5,041 missense
substitutions across three antibiotics at three concentrations each (37); a second
NDM-1 scan measures collateral fitness in the absence of antibiotic and is not a resistance
readout (38). For TEM-1, two independent scans exist
(39, 40); scans also exist for the metallo-enzyme VIM-2
(41, 42) and for the CTX-M active site (43). Together these allow the question "which
substitutions become clinical" to be asked against measurement rather than inference.

### This work

We (i) benchmark 35 zero-shot predictors against the NDM-1 landscape and establish how much
headroom supervision provides; (ii) show that the clinical signal lives at the level of the
substitution, not the position, and identify codon accessibility as the resolving factor — with
chemical conservatism shown to be largely a consequence of it rather than an independent one; (iii) build a classifier for clinical emergence and validate it
prospectively using recovered isolate collection dates; and (iv) test whether the findings replicate in
two further β-lactamases, one of the same class and one of a different one.

---

## RESULTS

### The measured landscape and a zero-shot benchmark

We assembled 35 predictors spanning protein language models (ESM-2 at four scales, ESM-1v, MSA
Transformer), alignment-based models (profile, mean-field DCA on both Pfam PF00753 and a curated
B1 alignment, and a variational autoencoder of our own), structure-conditioned models (ProteinMPNN
in four configurations), and biophysical baselines, and scored them against measured meropenem
fitness (Table 1, Figure 1).

**Table 1.** Zero-shot performance against measured meropenem fitness (0.25 µg/mL). ρ is
Spearman's rank correlation with bootstrap 95% confidence intervals; "common" is the subset of
3,287 substitutions where every predictor is defined.

| Predictor | n | ρ | 95% CI | common |
|---|---|---|---|---|
| ESM-2 650M, masked marginals | 5041 | 0.647 | 0.632–0.663 | 0.646 |
| Weighted contact number (burial) | 4472 | 0.640 | 0.625–0.658 | 0.630 |
| MSA Transformer | 4075 | 0.629 | 0.608–0.646 | **0.647** |
| ESM-2 650M, wt marginals | 5041 | 0.629 | 0.613–0.645 | 0.619 |
| Context-dependent entropy (published) | 4075 | 0.620 | 0.600–0.636 | 0.619 |
| DCA, curated B1 alignment | 4075 | 0.576 | 0.558–0.594 | 0.586 |
| Relative solvent accessibility | 4472 | 0.568 | 0.549–0.586 | 0.549 |
| ESM-1v (single model) | 5041 | 0.536 | 0.517–0.556 | 0.527 |
| ProteinMPNN v_48_020, conditional | 4472 | 0.501 | 0.478–0.523 | 0.530 |
| DCA, Pfam PF00753 | 3363 | 0.474 | 0.447–0.500 | 0.487 |
| BLOSUM62 | 5041 | 0.260 | 0.236–0.283 | 0.316 |

Two results are worth drawing out. First, **a single structural scalar is competitive with a
650M-parameter language model**: weighted contact number, computable from the crystal structure
in seconds, reaches ρ = 0.640 against ESM-2's 0.647. Any method proposed for this protein should
be required to beat burial. Second, ESM-1v — the model specialised for variant effects —
underperforms ESM-2 here (0.536); we ran one member of the recommended five-model ensemble, so
this is a single-model comparison.

A note on one predictor, to prevent a misreading. Among the 35 but below the rows shown
above, a variational autoencoder we implemented reaches ρ = 0.360, below DCA on the same
alignment. Earlier drafts of this work labelled it “EVE-style”; that label was wrong and has
been removed. **This is not EVE and is not evidence about
EVE.** It substitutes a plain Gaussian decoder for EVE's Bayesian sparse decoder, and it was
trained for 4,000 steps with the ELBO still falling, against the far larger budget EVE uses. The
number characterises an under-trained approximation we ran, nothing more. We record it because it is one of the 35 predictors entering the
supervised analysis of “Supervision is not limited by principle, only by labels” and silently dropping it would misstate that feature set; we draw
no conclusion from it, and no claim in this paper depends on it. Readers wanting EVE's performance on β-lactamases should consult ProteinGym
(29), not this row.

### Language-model and structural signals are complementary

Because burial nearly matches ESM-2, we asked whether the language model is effectively a burial
detector. It is not. On the 4,075 substitutions where all three signals are defined the two correlate at
only ρ = 0.400 (ρ = 0.451 on the larger subset where both alone are defined), and combining them
in a ridge model (10-fold cross-validation grouped by position) reaches ρ = 0.743, against 0.626
and 0.610 alone; adding context-dependent entropy gives 0.755. **Two features — one language-model score and one
number from the PDB — recover most of the achievable signal.**

### Supervision is not limited by principle, only by labels

With all 35 predictors as features and 10-fold cross-validation grouped by residue position, so
that no position appears in both training and test folds, ridge regression reaches out-of-fold
ρ = 0.818 (95% CI 0.808–0.828) and gradient boosting 0.814, against 0.646 for the best single
zero-shot predictor (Figure 5). Claims that supervised modelling is infeasible for this target
reflect label scarcity in earlier work, not a property of the problem.

### The clinical signal is at the substitution, not the position

From the NCBI Reference Gene Catalog, cross-checked against BLDB (44) and CARD
(45), we assembled 100 NDM designations; 98 carry a deposited sequence and 96 a
point substitution, yielding 90 distinct substitutions at 68 positions. All 218 substitution
calls agree with the NDM-1 reference residue.

Clinically mutated positions are only weakly more tolerant than the rest (mean fitness −1.77 vs
−2.69; Mann–Whitney p = 3.2 × 10⁻³; AUROC 0.619, 95% CI 0.542–0.692). Clinical *substitutions*
separate far more strongly: median 74th fitness percentile, p = 1.7 × 10⁻¹², AUROC 0.718 (95% CI
0.675–0.762) (Figure 3).

The reason is visible in the most-reused positions (Table 2). Position 154 is mutated in 56 of
the catalogued alleles and position 88 in 45, yet both rank in the bottom 40% of positions by
mean tolerance (mean fitness −3.14 and −3.37, against −2.46 across all positions). The
substitutions actually used at them sit at the 84th, 81st and 78th fitness percentile.

**Table 2.** The five most frequently mutated catalogue positions, broken down by substitution.
"Alleles" counts catalogued designations carrying that exact substitution; percentiles are
within the measured meropenem landscape.

| Position | Alleles at position | Substitution | Alleles | Substitution percentile | Position mean | Position percentile |
|---|---|---|---|---|---|---|
| 154 | 56 | M154L | 55 | 84 | −3.14 | 39 |
| 154 | 56 | M154V | 1 | 81 | −3.14 | 39 |
| 88 | 45 | V88L | 45 | 78 | −3.37 | 37 |
| 130 | 14 | D130N | 7 | 86 | +0.12 | 92 |
| 130 | 14 | D130A | 4 | 85 | +0.12 | 92 |
| 130 | 14 | D130G | 3 | 93 | +0.12 | 92 |
| 233 | 7 | A233V | 7 | 65 | −3.41 | 37 |
| 152 | 5 | E152K | 5 | 70 | −0.86 | 70 |

Position 130 behaves in the opposite way and is instructive: it is genuinely tolerant (92nd
percentile) and accepts three different substitutions, exactly as a position-level account
predicts. Positions 154, 88 and 233 do not, and they account for far more of the catalogue.

Position-level analysis therefore discards the information that matters, which also explains why
position-level prediction has a low ceiling: the best predictor of the 68 clinical positions
reaches AUROC 0.633, and measured tolerance itself only 0.619.

### Chemical conservatism, and its relationship to constraint

Clinical substitutions are conservative on every measure tested: BLOSUM62 −0.21 vs −1.41
(p = 5.3 × 10⁻¹³), smaller hydropathy change (p = 2.8 × 10⁻⁴) and smaller volume change
(p = 1.0 × 10⁻⁷).

Conservatism and accessibility are not independent properties, and we do not present them as
two findings. The standard genetic code places chemically similar amino acids one nucleotide
apart, so a substitution reachable by a single mutation is conservative partly by construction.
To separate the two effects we repeated the comparison *within the accessible set alone*. The
effect is attenuated but does not vanish: among substitutions already one nucleotide from the
wild-type codon, clinical substitutions retain a BLOSUM62 advantage of +0.42 (−0.18 vs −0.60,
p = 4.8 × 10⁻³), which is 35% of the unconditional gap of +1.20. The decisive diagnostic is the
non-clinical mean, which rises from −1.41 to −0.60 under this restriction: most of the apparent
conservatism of clinical substitutions is a property the genetic code confers on *any* accessible
substitution. We therefore treat accessibility as the primary constraint and conservatism as a
largely derivative one, and the unconditional comparison above should be read with that in mind.

In NDM-1 this conservatism scales with constraint. At positions in the lower half of the
tolerance distribution, clinical substitutions have mean BLOSUM62 +0.22 against −1.45 for all
others (p = 6.1 × 10⁻⁸) and reach only the 59th fitness percentile; at tolerant positions they
are less conservative (−0.46) and reach the 82nd. Across all 89 measured clinical substitutions,
Spearman(position tolerance, BLOSUM62) = −0.274 (p = 0.0095).

**This gradient tracks enzyme class rather than being an NDM-1 idiosyncrasy.** It recurs in
VIM-2, the other B1 metallo-β-lactamase tested, and is absent in the class A serine enzyme
TEM-1 (“Replication in TEM-1, VIM-2 and CTX-M”). The simpler statement — that clinical substitutions are conservative — replicates
unconditionally in all three, but survives conditioning on accessibility in only two of them
(Table 3).

| Enzyme | Gap, all substitutions | Gap, accessible only | Retained | *p* |
|---|---|---|---|---|
| NDM-1 | +1.20 | +0.42 | 35% | 4.8 × 10⁻³ |
| TEM-1 | +1.14 | +0.40 | 35% | 2.7 × 10⁻³ |
| CTX-M-14 | +1.19 | +0.44 | 37% | 8.3 × 10⁻³ |
| VIM-2 | +1.18 | −0.05 | −4% | 0.23 |

**Table 3.** Mean BLOSUM62 gap between clinical and non-clinical substitutions, before and after
restricting to substitutions one nucleotide from the wild-type codon. "Retained" is the ratio of
the two gaps. In VIM-2 the gap closes entirely: its clinical substitutions are no more
conservative than other accessible substitutions, so its conservatism is fully accounted for by
accessibility and we do not claim it as an independent result. Note that this test bears on the
conservatism comparison only; the constraint–conservatism gradient reported above is computed
within the clinical set and was not conditioned in the same way.

### Codon accessibility dominates

Using the 813-bp *bla*<sub>NDM-1</sub> coding sequence, verified against five NCBI records to
translate exactly to the reference protein, we computed which substitutions are reachable by a
single nucleotide change. **87 of 89 measured clinical substitutions (98%) are single-nucleotide
accessible, against 32% of all measured substitutions.** The 32% baseline independently
reproduces the published figure for the standard genetic code (31). As noted in
“Mutational accessibility”, the 98% is close to the a priori expectation for variants arising by point mutation and
is not offered as a discovery; what matters is the asymmetry it creates. Among accessible
substitutions, clinical ones are further enriched for high fitness (odds ratio 2.56, Fisher
p = 3.6 × 10⁻⁵).

**Table 4.** Candidate-pool narrowing.

| Filter | Pool | Clinical | Density |
|---|---|---|---|
| All measured substitutions | 5,041 | 89 | 1 in 57 |
| Single-nucleotide accessible | 1,601 | 87 | 1 in 18 |
| Accessible and top-quartile fitness | 446 | 42 | 1 in 11 |

Accessibility is a stronger filter than fitness applied alone, and the two are complementary.

### A classifier for clinical emergence, and a leakage control

We trained classifiers to predict whether a substitution appears in a clinical allele, using
10-fold cross-validation grouped by position so that the model cannot memorise a position and
then be scored on a different substitution at it. Positives are 1.6% of the data, so average
precision (AP) is the primary metric.

**Table 5.** Emergence-model performance (n = 4,075; 65 positives; chance AP 0.0160). Both
estimators are reported for every row, because the two disagree about which model is best and
quoting one per row would misstate the comparisons.

| Model | Features | AP (logistic) | AP (GBM) | AUROC (logistic) | AUROC (GBM) |
|---|---|---|---|---|---|
| Deployable | sequence + structure only | 0.104 (6.5×) | 0.096 (6.0×) | 0.876 | 0.833 |
| Oracle | adds measured DMS fitness | 0.113 (7.1×) | 0.151 (9.4×) | 0.877 | 0.835 |
| Ablation | deployable without accessibility | 0.071 (4.5×) | 0.060 (3.7×) | 0.770 | 0.742 |

Removing codon accessibility costs AP in both estimators — 0.104 → 0.071 for logistic regression
and 0.096 → 0.060 for gradient boosting, a drop of roughly a third either way. Permutation
importance (computed on the gradient-boosted deployable model) is dominated by codon distance
(ΔAP = 0.274); the next feature, volume change, contributes 0.023 — a more than tenfold gap. No
single feature is informative alone (AP 0.040–0.054), so the signal lies in the combination with
accessibility as its backbone.

We state the absolute scale plainly: precision in the top 50 ranked candidates is 0.16 for the
logistic model and 0.14 for gradient boosting, and the top 100 recovers 17% and 22% of known
clinical substitutions respectively. This supports a prioritised
watchlist (Supplementary Table S1) and does not support forecasting.

**A control for circular evaluation.** Methods that score positions by the variance of some
representation across a set of known variant sequences are circular when the variant sequences
are themselves constructed from the evaluation labels: such a score is non-zero only where the
labels are. Applied to NDM-1 this construction recovers the nine positions of a 15-variant
reference set at AUROC 0.999 while correlating with measured fitness at ρ = 0.117, and its core
component correlates *negatively* (ρ = −0.239). The diagnostic is cheap: substituting randomly
invented "clinical" mutations and re-running the identical pipeline yields AUROC 1.000 ± 0.000
over 20 draws. A method with genuine signal cannot score a random label set. We recommend this
control for any variance-across-known-variants approach. **Disclosure.** The instance analysed here is not hypothetical and is not someone else's.
An unrefereed preprint applying exactly this construction to NDM-1 (46) shares
an author with the present work. We cite it explicitly rather than describing the failure mode
in the abstract, because self-correction is defensible and concealment is not. Two points of
accuracy about it: its reported AUROC of 0.792 could not be reconciled with the pipeline it
describes, which yields 0.994–0.999 under our reimplementation; and it characterises its method
as a graph neural network, whereas the implementation performs fixed score propagation over a
contact graph with no trainable parameters. Both points, and the circularity, are being recorded
on the preprint record. The overlap is also disclosed in the cover
letter accompanying this submission.

### Prospective validation

All of the above is retrospective. We therefore recovered isolate collection dates for the
catalogue: 79 of 100 alleles have a genuine collection date (43 from GenBank `/collection_date`,
36 from NCBI Pathogen Detection (47) across 40,774 blaNDM-carrying isolate records),
spanning 2007–2026 with no year contributing more than ten alleles. That these are collection
and not deposit dates is supported by the median difference between collection year and first
report year being −2, with 74 of 79 ≤ 0.

For each freeze year, the model was fitted using only substitutions collected by that year and
then used to rank everything not yet observed; substitutions emerging later are the held-out
positives. Features are purely sequence- and structure-derived, excluding allele identity and
numbering, which correlate strongly with date.

**Table 6.** Prospective performance, gradient-boosted model. We report this estimator
throughout the temporal analysis; under the identical protocol the logistic model gives a
*higher* median AUROC (0.885), so the figures below are the conservative of the two.

| Freeze year | Train positives | Held-out positives | AUROC | AP | vs chance |
|---|---|---|---|---|---|
| 2016 | 15 | 36 | 0.685 | 0.029 | 3.3× |
| 2017 | 18 | 33 | 0.770 | 0.038 | 4.7× |
| 2018 | 21 | 30 | 0.830 | 0.059 | 7.9× |
| 2019 | 26 | 25 | 0.790 | 0.037 | 6.0× |
| 2020 | 34 | 17 | 0.812 | 0.040 | 9.6× |
| 2021 | 42 | 9 | 0.780 | 0.048 | 21.5× |
| 2022 | 43 | 8 | 0.713 | 0.020 | 10.3× |
| **Median** | | | **0.780** | **0.038** | |

Critically, the model is not merely re-identifying known hotspots. Partitioning held-out
positives by whether their position already carried a pre-freeze substitution gives median AUROC
0.876 at already-mutated positions but **0.765 at positions never previously implicated** — and
the latter are the large majority of held-out cases (26 of 30 at the 2018 freeze) (Figure 7).

### Replication in TEM-1, VIM-2 and CTX-M

We repeated the analysis in two further enzymes. TEM-1 is a class A serine β-lactamase of
unrelated fold and mechanism: we used the Stiffler scan at the strongest ampicillin selection
(4,997 substitutions) and a catalogue of 253 TEM alleles yielding 158 clinical substitutions at
109 positions. VIM-2 is, like NDM-1, a class B1 metallo-β-lactamase, so its meropenem readout is
the direct analogue of the NDM-1 headline condition; we used the Chen scan (5,246 substitutions
at 266 positions) with the natural-variant catalogue published alongside it
(41). Wild-type residue identity was verified at every position in all three
enzymes, and each coding sequence was verified to translate exactly to its reference protein.

For VIM-2 the clinical set was restricted to the **VIM-2 clade**. The published catalogue spans
four clades, and members of the VIM-1, VIM-7 and VIM-13 clades differ from VIM-2 by 25–33
substitutions (VIM-7 itself by 70), against 1–6 within the VIM-2 clade — a clean separation;
those differences are phylogenetic divergence, not clinical point evolution, and including them
would corrupt the comparison. This leaves 27 substitutions at 23 positions from 29 sequences —
a much smaller set than the 90 of NDM-1 or the 158 of TEM-1, so VIM-2 is the least powered of the three.

**Table 7.** Replication across three β-lactamases.

| Test | NDM-1 (B1 metallo) | VIM-2 (B1 metallo) | TEM-1 (A serine) |
|---|---|---|---|
| Clinical substitutions measured | 89 | 26 | 141 |
| Clinical positions more tolerant | AUROC 0.619, p = 3.2 × 10⁻³ | AUROC 0.604, p = 0.049 | AUROC 0.581, p = 2.8 × 10⁻² |
| Substitution level exceeds position level | AUROC 0.718 | AUROC 0.753 | AUROC 0.629 |
| Clinical substitutions conservative | −0.21 vs −1.41, p = 5.3 × 10⁻¹³ | +0.08 vs −1.10, p = 2.2 × 10⁻⁵ | −0.28 vs −1.42, p = 1.9 × 10⁻¹⁷ |
| — gap retained after conditioning on accessibility | +0.42 (35%), p = 4.8 × 10⁻³ | **−0.05 (−4%), p = 0.23** | +0.40 (35%), p = 2.7 × 10⁻³ |
| Single-nucleotide accessible | 98% vs 32% | 100% vs 34% | 94% vs 31% |
| Conservatism scales with constraint | ρ = −0.274, p = 0.0095 | ρ = −0.389, p = 0.050 | ρ = +0.052, p = 0.52 |

The last row is computed over every clinical substitution whose *position* has a measured
tolerance, which needs no fitness value for the substitution itself; for NDM-1 and VIM-2 that
set is the same as the row above (89 and 26), but for TEM-1 it is 154 rather than 141, because
the TEM-1 scan has more substitution-level gaps. Restricting TEM-1 to the 141 substitutions with
their own measurement gives ρ = +0.083 (p = 0.33) — the same null.

The first four tests replicate in both enzymes. The accessibility funnel transfers in direction
though not in density (NDM-1 1 in 57 → 18 → 11; TEM-1 1 in 35 → 12 → 9; VIM-2 1 in 202 → 69 → 33,
the sparser pool reflecting its much smaller clinical set). VIM-2's 100% accessible is 26 of 26,
which makes the odds ratio undefined; we report the proportion rather than an effect size.

**A fourth enzyme, partially.** CTX-M-14 is a second class A serine enzyme and would be the
natural test of whether the class A null generalises. It cannot serve that role: the only
published CTX-M scans randomise **17 active-site positions**, not the whole protein
(43, 48). Those positions were selected for being catalytically
critical, so positional tolerance among them is range-restricted by construction, and only 8 of
our 53 clinical positions (13 of 64 substitutions) fall inside the scanned set. A correlation
computed on such a predictor is attenuated toward zero whatever the truth, so a null would be
uninformative and we do not report one. TEM-1 remains the only class A β-lactamase with a
whole-protein resistance scan.

The two tests that need no fitness data do extend to CTX-M. Using the 75 alleles of the CTX-M-9
cluster (the same clade logic as VIM-2: distances from CTX-M-14 are cleanly bimodal, 0–5 then a
gap to 18+), giving 64 substitutions at 53 positions with wild-type agreement at all 64:
clinical substitutions are conservative (BLOSUM62 −0.17 vs −1.36, p = 2.6 × 10⁻¹¹) and 95.3%
are single-nucleotide accessible against 31.0% of all possible substitutions (OR 46.9,
p = 6.4 × 10⁻²⁸). Conditioned on accessibility, CTX-M-14 retains 37% of its conservatism gap
(+0.44, p = 8.3 × 10⁻³), the same attenuated-but-present pattern as NDM-1 and TEM-1. Accessibility
therefore holds in four enzymes across two classes; conservatism independent of accessibility
holds in three of the four.

**The fifth test separates the enzymes by class.** Because the VIM-2 result is borderline at
n = 26, we report it across every available readout rather than the pre-specified one alone
(Table 8).

**Table 8.** Constraint × conservatism across all readouts. Readouts within an enzyme share
substitutions and are correlated, so sign consistency is descriptive and not a combined test.

| Enzyme | Class | Readouts | Median ρ | All negative | Readouts with p < 0.05 |
|---|---|---|---|---|---|
| NDM-1 | B1 metallo | 9 | −0.263 | yes | 7 |
| VIM-2 | B1 metallo | 9 | −0.219 | yes | 1 |
| TEM-1 | A serine | 7 | −0.015 | no | 0 |

![enzymes](figs/fig8_enzymes.png)

Both metallo-enzymes give a negative correlation under every readout, with closely similar
medians; the serine enzyme gives approximately zero with mixed signs. This is unlikely to be a
power artefact, because TEM-1 has the *largest* clinical set of the three (154 substitutions in
this test, against 26 for VIM-2) and so the tightest confidence interval around its null. The
honest summary is that the gradient is a candidate property of the B1 metallo-β-lactamases. With
two metallo-enzymes and one serine enzyme it is a hypothesis about enzyme class, not an
established generalisation, and VIM-2 alone would not support it.


---

## DISCUSSION

The central claim of this work is a change of unit. Asking which positions of a resistance
enzyme tolerate mutation produces a weak signal because tolerance is an average over
substitutions that mostly never occur; asking which substitutions are both reachable and
tolerated produces a much stronger one, and it replicates across two unrelated β-lactamases.
The clearest illustration is that the two most-reused positions in the entire NDM catalogue sit
in the bottom 40% for tolerance, while the substitutions used at them sit near the 80th
percentile.

That mutational accessibility constrains adaptation is established, in this enzyme family
specifically (30, 31), and we do not claim it as novel —
our 32% accessible fraction simply reproduces the known property of the genetic code. What we
add is a shift from the code's intrinsic bias to the clinical record, and three measurements on
it: accessibility accounts for an order of magnitude more predictive weight than any other
feature we tested, it narrows the candidate pool more than measured fitness does, and it
supports prospective ranking. The distinction from (31) is the sampling frame:
they quantify enrichment among laboratory-selected adaptive mutations, where multi-nucleotide
codon substitutions are available by construction; we quantify it among substitutions that
actually reached patients, where they are not. The filter is in any case already routine in the
kinase-inhibitor literature, where it decides which scanned resistance mutations are counted as
clinically plausible (33); what we add is a quantitative ranking in place of a
yes-or-no admission. The practical corollary for
surveillance and for assay design is that candidate substitutions should be weighted by codon
reachability from the specific allele in circulation, not only by conservation or predicted
stability.

The prospective result is, to our knowledge, unusual in this literature: the model is frozen at a
year and asked about substitutions that had not yet been collected, including at positions with
no prior clinical history. At median AUROC 0.780 this is a usable triage signal. We are
deliberate about not overstating it. Average precision is 0.02–0.06; of the top 50 ranked
candidates seven or eight are real; several hundred substitutions remain as plausible as those
that actually emerged. The appropriate deployment is to reduce a space of thousands to a
watchlist of hundreds, which is useful when the alternative is uniform attention.

A visible failure mode bounds the claim further. Without access to measured fitness, the model's
top-ranked candidates include H120N, H120Q and H250Q — zinc-coordinating active-site residues
whose measured fitness is strongly negative. They rank highly because they are single-nucleotide
accessible, and no purely computational feature in our set recognises that they abolish
catalysis. This is why the oracle model outperforms the deployable one under both
estimators — slightly for logistic regression (AP 0.113 vs 0.104) and substantially for gradient
boosting (0.151 vs 0.096) — and it identifies the binding constraint for practical use: a
trustworthy computational fitness estimate, not more accessibility modelling.

One implication deserves emphasis, because it cuts against the way this work was first framed.
Chemical conservatism and codon accessibility are not two findings. The genetic code is organised
so that single-nucleotide neighbours tend also to be chemically similar, and the conditional
analysis in “Chemical conservatism, and its relationship to constraint” shows that this accounts for roughly two-thirds of the apparent conservatism
signal in NDM-1, TEM-1 and CTX-M-14 — and for all of it in VIM-2. Presenting both as independent
evidence would double-count one underlying constraint. What survives conditioning is modest but
real in three of the four enzymes, and we report it at that strength rather than at the strength
of the unconditional comparison. The practical consequence is unchanged, and if anything sharper:
a candidate list should be filtered by reachability from the allele actually in circulation, and
chemical similarity adds comparatively little once that filter has been applied.

The behaviour of the constraint–conservatism gradient is the most interesting secondary result.
It was absent in TEM-1, which at the two-enzyme stage left it indistinguishable from an NDM-1
idiosyncrasy. Adding VIM-2 changes that reading: both B1 metallo-enzymes show a negative
correlation under every available readout, with closely similar medians, while the class A
serine enzyme shows approximately zero with mixed signs and the largest sample of the three.
The split follows enzyme class, not data quantity. A mechanistic account would have to explain
why substitutions at constrained positions must be more conservative in a zinc-dependent
hydrolase than in a serine one — plausibly because the metal site imposes geometric constraints
that tolerate less chemical change — but we have not tested that, and two metallo-enzymes do not
establish a class property. We flag it as the most promising thing in this work to follow up,
not as a result.

Finally, the benchmark carries a methodological message beyond this target. That weighted
contact number matches a 650M-parameter language model, while being largely independent of it,
suggests that structural burial remains underused as a baseline; and the circularity control in
“A classifier for clinical emergence, and a leakage control” is cheap enough that it should be routine wherever a score is derived from the same variant
set used to evaluate it.

### Limitations

The fitness data are *E. coli* selection assays and a proxy for clinical resistance, not
resistance itself. The negative set certainly contains viable substitutions that have simply not
been sampled. Collection dates are detection dates: routine whole-genome surveillance scaled up
only after approximately 2015, so dates for earlier alleles are biased late, and 21 alleles lack
a usable date, most of them recent — so held-out recall is computed over the datable subset and
underestimates true recall. Five alleles rest on a single early metadata record. Re-running
the holdout with those records dropped, and again with each replaced by its allele's
next-earliest isolate, leaves every freeze year's AUROC unchanged to three decimals:
between them those five alleles control exactly one substitution, P28A on NDM-2, and
position 28 lies outside the modelled region of 47-268, so no suspect date reaches the
model. Every other substitution they carry is also carried by a better-dated allele, where
the earliest-date rule selects the other one. No experimental validation of the watchlist
has been performed.

### Future work

The highest-value next step is experimental: constructing and MIC-testing a small panel of
watchlist substitutions would convert a prospectively validated ranking into a tested
prediction, and would calibrate the active-site failure mode described above. Computationally,
a structure-aware language model is the most promising untried direction given the independence
of burial and sequence signal, and the constraint–conservatism split now has a
specific shape to test: a second class A enzyme should show the TEM-1 null and a
third metallo-enzyme such as IMP should show the NDM/VIM gradient. CTX-M cannot fill the first
slot (“Replication in TEM-1, VIM-2 and CTX-M”), so this requires a new whole-protein scan rather than reanalysis — which is the
single most useful experiment anyone could contribute here. VIM-2's n = 26 is the other weak
link.

---

## MATERIALS AND METHODS
### Sequences, structure and alignments

NDM-1 was taken as the 270-residue precursor (UniProt C7C422; NCBI WP_004201164.1). Structure
was from PDB 3SPU; solvent accessibility was computed by the Shrake–Rupley algorithm
(49) and normalised by maximum allowed values (50). Weighted contact
number, a measure of local packing density known to track evolutionary rate (51),
and a Cβ–Cβ contact graph at 8 Å were computed from the same structure. Two alignments
were used: Pfam PF00753 (52, 53), projected onto the reference match columns
(positions 72–250, 179 columns, Meff/L = 13.6), and the curated B1 alignment published with
(37) (3,496 sequences, NDM positions 47–268, Meff/L = 6.4).

### Predictors

ESM-2 (8M, 35M, 150M, 650M) and ESM-1v masked and wild-type marginals followed
(21). MSA Transformer (23) was scored on 128 diversity-sampled
rows; to make masked marginals tractable, columns were masked in 16 well-separated groups rather
than individually, an approximation validated against exact single-column masking at Spearman
0.9994 (mean absolute difference 0.094). Mean-field DCA used sequence reweighting at 80%
identity with pseudocount 0.5. ProteinMPNN (28) was run in conditional and
unconditional modes for models v_48_002 and v_48_020 on chain B. Substitution-matrix and
biophysical baselines used BLOSUM62 (54) and Kyte–Doolittle hydropathy
(55).

### Fitness data

NDM-1 fitness is from (37), incorporating the published author correction
(56), which revises two figure panels and not the underlying measurements; the headline condition is meropenem 0.25 µg/mL, with
ampicillin 256 µg/mL and cefotaxime 16 µg/mL as secondary readouts. Numbering is 1-indexed on
the 270-residue precursor and agrees with UniProt at 270 of 271 positions. TEM-1 fitness is from
(39) (ampicillin 2,500 µg/mL) with (40) for coverage,
obtained via MaveDB (35, 36); Ambler and sequential numbering
were reconciled explicitly and verified by wild-type residue identity at every position. VIM-2
fitness is from (41) (meropenem 0.031 µg/mL as headline, with eight further
readouts), taken from Supplementary file 2A of that work; its natural-variant catalogue
(Supplementary files 2J and 2K) was filtered to the VIM-2 clade as described in “Replication in TEM-1, VIM-2 and CTX-M”. Positions
follow the native 266-residue protein — the construct's inserted Gly is labelled separately in
the source table and was excluded — and the reference matches UniProt A4GRB6 at all 266
positions.

### Variant catalogues

NDM alleles were taken from the NCBI AMRFinderPlus Reference Gene Catalog
(13) and cross-checked against BLDB (44) and CARD
(45). Substitutions were called by alignment to the reference rather than
transcribed from allele tables. TEM alleles were obtained the same way; alleles carrying more
than seven substitutions were excluded as probable misassignments.

### Codon accessibility

The 813-bp *bla*<sub>NDM-1</sub> coding sequence was verified against five NCBI records to
translate exactly to the reference protein. A substitution was deemed accessible if any
single-nucleotide change to the wild-type codon yields the mutant residue. The TEM-1 coding
sequence (861 bp) was verified identically against three records. For VIM-2 (801 bp) every
blaVIM-2 record retrieved carried the common I185V polymorphism relative to the DMS reference;
that single codon was reverted by its one-nucleotide G→A transition, after which the sequence
translates exactly to UniProt A4GRB6.

To test whether chemical conservatism is separable from accessibility, the BLOSUM62 comparison
between clinical and non-clinical substitutions was repeated within the accessible subset alone,
for each of the four enzymes, by one-sided Mann–Whitney U. We report the ratio of the conditional
gap in means to the unconditional gap as the fraction retained. The check reproduces each
enzyme's published unconditional figures before conditioning, as a guard against testing a
different substitution set from the one the original comparison used
(`audit/src/conditioning.py`).

### Statistics and model evaluation

Confidence intervals are bootstrap percentiles over 2,000 resamples. All supervised evaluation
uses `GroupKFold` with 10 folds grouped by residue position. For the emergence classifier,
average precision is reported as the primary metric given 1.6% positives, with class-balanced
logistic regression and gradient boosting. Permutation importance used eight repeats scored by
average precision.

### Prospective evaluation

Isolate collection dates were assembled from GenBank source features and NCBI Pathogen Detection
(47). Records implying collection before 2006 were rejected as erroneous, anchored on
the documented index isolate (4); 60 records were rejected and counted. For each
freeze year the classifier was fitted on substitutions collected by that year and evaluated on
the remainder, with post-freeze substitutions as positives.

### Data and code availability

All analysis code, the derived tables, per-predictor scores and the ranked watchlist are
available at `https://github.com/AHFE0924/ndm1-accessibility`, archived at Zenodo with a
permanent DOI on acceptance. Code is released under the MIT licence; derived data tables under
CC BY 4.0. Third-party data retain their original licences and are not redistributed: the NDM-1
and VIM-2 scans are from (37) and (41), the TEM-1 scans via MaveDB
(36), allele catalogues from the NCBI Reference Gene Catalog
(13), BLDB (44) and CARD (45), and the
structure from PDB 3SPU. Every derived table in `data/proc/` can be rebuilt from those
sources with `./run_all.sh --from-raw`, and the repository documents, per source, which
files are expected and where. Two sources are downloaded by script, the MaveDB TEM-1 scans
and the NCBI Pathogen Detection and GenBank records; the rest are obtained from the cited
publications and databases by hand, since their terms do not permit redistribution here.

---

## Figures

**Figure 1.** Zero-shot prediction of the NDM-1 mutational landscape (`figs/fig1_benchmark.png`).

**Figure 2.** Circular evaluation and its control (`figs/fig2_leakage.png`).

**Figure 3.** Position-level versus substitution-level signal, and candidate-pool narrowing
(`figs/fig3_clinical_premise.png`).

**Figure 4.** The measured meropenem fitness landscape with clinical substitutions marked,
shown in two tiers of 135 residues (`figs/fig4_landscape.png`).

**Figure 5.** Supervised performance under position-grouped cross-validation
(`figs/fig5_supervised.png`).

**Figure 6.** ESM-2 scaling (`figs/fig6_scaling.png`).

**Figure 7.** Prospective prediction by freeze year (`figs/fig7_temporal.png`).

**Figure 8.** Replication across three β-lactamases: the constraint–conservatism gradient by
readout, and codon accessibility (`figs/fig8_enzymes.png`).

**Supplementary Table S1.** Top 15 of the 30-substitution watchlist, ranked by the deployable
model (no measured fitness among its inputs). Measured meropenem fitness is shown as an
annotation only, to indicate which candidates the model would have wasted attention on. All are
single-nucleotide accessible. Full list: `results/final/watchlist.csv`.

| Rank | Substitution | Model score | Measured fitness |
|---|---|---|---|
| 1 | M265L | 0.987 | -0.20 |
| 2 | A257S | 0.966 | +0.26 |
| 3 | N57D | 0.952 | -0.70 |
| 4 | A134S | 0.951 | +0.41 |
| 5 | D212G | 0.939 | -0.01 |
| 6 | E108V | 0.892 | +0.24 |
| 7 | H250Q | 0.844 | -3.51 |
| 8 | T226N | 0.820 | -1.45 |
| 9 | I259L | 0.794 | -2.68 |
| 10 | T260P | 0.545 | -1.87 |
| 11 | E227G | 0.543 | +0.24 |
| 12 | M245T | 0.429 | +0.35 |
| 13 | H120N | 0.393 | -5.01 |
| 14 | T226P | 0.341 | -0.49 |
| 15 | H120Q | 0.248 | -4.34 |

Ranks 1–6 are plausible candidates: all are fitness-neutral or better. Rank 7, H250Q, is a
zinc-coordinating active-site residue with measured fitness −3.51 and is the failure mode
described in the Discussion — the model ranks it highly on accessibility alone. A user without access to
the fitness column would need to apply structural judgement at the active site.

---

## Acknowledgements

The question addressed here, and the original NDM-1 variant-prediction project from which this
work grew, began during the author's time at the University of the Philippines Diliman, and the
author thanks colleagues there for discussions and for access to the computing resources used
in the early stages of that project. [Add specific names and the department here if any
individual's contribution should be recognised by name — it is customary to ask permission
before naming someone in an acknowledgement.] No one named here is responsible for the analysis
or conclusions presented, which are the author's own.

The author also thanks the authors of the deep mutational scans used here — in particular
(37), (41) and (39) — for depositing complete
substitution-level data, without which none of this analysis would be possible.

## Competing interests

The author declares no competing financial interests. A non-financial interest is disclosed in
“A classifier for clinical emergence, and a leakage control” and in the cover letter: the unrefereed preprint analysed there as an instance of circular
evaluation (46) is the author's own prior work.

## Funding

This work received no specific grant from any funding agency.

---

## REFERENCES

1. Antimicrobial Resistance Collaborators. 2022. Global burden of bacterial antimicrobial resistance in 2019: a systematic analysis. Lancet 399:629–655. https://doi.org/10.1016/S0140-6736(21)02724-0.

2. GBD 2021 Antimicrobial Resistance Collaborators. 2024. Global burden of bacterial antimicrobial resistance 1990–2021: a systematic analysis with forecasts to 2050. Lancet 404:1199–1226. https://doi.org/10.1016/S0140-6736(24)01867-1.

3. World Health Organization. 2024. WHO bacterial priority pathogens list, 2024: bacterial pathogens of public health importance to guide research, development and strategies to prevent and control antimicrobial resistance. World Health Organization. https://www.who.int/publications/i/item/9789240093461.

4. Yong D, Toleman MA, Giske CG, Cho HS, Sundman K, Lee K, Walsh TR. 2009. Characterization of a new metallo-beta-lactamase gene, bla(NDM-1), and a novel erythromycin esterase gene carried on a unique genetic structure in Klebsiella pneumoniae sequence type 14 from India. Antimicrob Agents Chemother 53:5046–5054. https://doi.org/10.1128/AAC.00774-09.

5. Bush K, Jacoby GA. 2010. Updated functional classification of beta-lactamases. Antimicrob Agents Chemother 54:969–976. https://doi.org/10.1128/AAC.01009-09.

6. Palzkill T. 2013. Metallo-β-lactamase structure and function. Ann N Y Acad Sci 1277:91–104. https://doi.org/10.1111/j.1749-6632.2012.06796.x.

7. Kumarasamy KK, Toleman MA, Walsh TR, Bagaria J, Butt F, Balakrishnan R, Chaudhary U, Doumith M, Giske CG, Irfan S, Krishnan P, Kumar AV, Maharjan S, Mushtaq S, Noorie T, Paterson DL, Pearson A, Perry C, Pike R, Rao B, Ray U, Sarma JB, Sharma M, Sheridan E, Thirunarayan MA, Turton J, Upadhyay S, Warner M, Welfare W, Livermore DM, Woodford N. 2010. Emergence of a new antibiotic resistance mechanism in India, Pakistan, and the UK: a molecular, biological, and epidemiological study. Lancet Infect Dis 10:597–602. https://doi.org/10.1016/S1473-3099(10)70143-2.

8. Dortet L, Poirel L, Nordmann P. 2014. Worldwide dissemination of the NDM-type carbapenemases in Gram-negative bacteria. Biomed Res Int 2014:249856. https://doi.org/10.1155/2014/249856.

9. Wu W, Feng Y, Tang G, Qiao F, McNally A, Zong Z. 2019. NDM metallo-β-lactamases and their bacterial producers in health care settings. Clin Microbiol Rev 32:e00115-18. https://doi.org/10.1128/CMR.00115-18.

10. Safavi M, Bostanshirin N, Hajikhani B, Yaslianifard S, van Belkum A, Goudarzi M, Hashemi A, Darban-Sarokhalil D, Dadashi M. 2020. Global genotype distribution of human clinical isolates of New Delhi metallo-β-lactamase-producing Klebsiella pneumoniae: a systematic review. J Glob Antimicrob Resist 23:420–429. https://doi.org/10.1016/j.jgar.2020.10.016.

11. Bush K, Bradford PA. 2020. Epidemiology of β-lactamase-producing pathogens. Clin Microbiol Rev 33:e00047-19. https://doi.org/10.1128/CMR.00047-19.

12. Mehaffey MR, Ahn YC, Rivera DD, Thomas PW, Cheng Z, Crowder MW, Pratt RF, Fast W, Brodbelt JS. 2020. Elusive structural changes of New Delhi metallo-β-lactamase revealed by ultraviolet photodissociation mass spectrometry. Chem Sci 11:8999–9010. https://doi.org/10.1039/d0sc02503h.

13. Feldgarden M, Brover V, Gonzalez-Escalona N, Frye JG, Haendiges J, Haft DH, Hoffmann M, Pettengill JB, Prasad AB, Tillman GE, Tyson GH, Klimke W. 2021. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. Sci Rep 11:12728. https://doi.org/10.1038/s41598-021-91456-0.

14. King D, Strynadka N. 2011. Crystal structure of New Delhi metallo-β-lactamase reveals molecular basis for antibiotic resistance. Protein Sci 20:1484–1491. https://doi.org/10.1002/pro.697.

15. King DT, Worrall LJ, Gruninger R, Strynadka NCJ. 2012. New Delhi metallo-β-lactamase: structural insights into β-lactam recognition and inhibition. J Am Chem Soc 134:11362–11365. https://doi.org/10.1021/ja303579d.

16. Stewart AC, Bethel CR, VanPelt J, Bergstrom A, Cheng Z, Miller CG, Williams C, Poth R, Morris M, Lahey O, Nix JC, Tierney DL, Page RC, Crowder MW, Bonomo RA, Fast W. 2017. Clinical variants of New Delhi metallo-β-lactamase are evolving to overcome zinc scarcity. ACS Infect Dis 3:927–940. https://doi.org/10.1021/acsinfecdis.7b00128.

17. Morcos F, Pagnani A, Lunt B, Bertolino A, Marks DS, Sander C, Zecchina R, Onuchic JN, Hwa T, Weigt M. 2011. Direct-coupling analysis of residue coevolution captures native contacts across many protein families. Proc Natl Acad Sci U S A 108:E1293–E1301. https://doi.org/10.1073/pnas.1111471108.

18. Hopf TA, Ingraham JB, Poelwijk FJ, Scharfe CPI, Springer M, Sander C, Marks DS. 2017. Mutation effects predicted from sequence co-variation. Nat Biotechnol 35:128–135. https://doi.org/10.1038/nbt.3769.

19. Frazer J, Notin P, Dias M, Gomez A, Min JK, Brock K, Gal Y, Marks DS. 2021. Disease variant prediction with deep generative models of evolutionary data. Nature 599:91–95. https://doi.org/10.1038/s41586-021-04043-8.

20. Rives A, Meier J, Sercu T, Goyal S, Lin Z, Liu J, Guo D, Ott M, Zitnick CL, Ma J, Fergus R. 2021. Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. Proc Natl Acad Sci U S A 118:e2016239118. https://doi.org/10.1073/pnas.2016239118.

21. Meier J, Rao R, Verkuil R, Liu J, Sercu T, Rives A. 2021. Language models enable zero-shot prediction of the effects of mutations on protein function. Advances in Neural Information Processing Systems 34 (NeurIPS 2021).

22. Lin Z, Akin H, Rao R, Hie B, Zhu Z, Lu W, Smetanin N, Verkuil R, Kabeli O, Shmueli Y, dos Santos Costa A, Fazel-Zarandi M, Sercu T, Candido S, Rives A. 2023. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science 379:1123–1130. https://doi.org/10.1126/science.ade2574.

23. Rao RM, Liu J, Verkuil R, Meier J, Canny J, Abbeel P, Sercu T, Rives A. 2021. MSA Transformer. PMLR.

24. Laine E, Karami Y, Carbone A. 2019. GEMME: a simple and fast global epistatic model predicting mutational effects. Molecular Biology and Evolution 36:2604–2619. https://doi.org/10.1093/molbev/msz179.

25. Notin P, Dias M, Frazer J, Marchena-Hurtado J, Gomez AN, Marks D, Gal Y. 2022. Tranception: protein fitness prediction with autoregressive transformers and inference-time retrieval. PMLR.

26. Notin P, van Niekerk L, Kollasch AW, Ritter D, Gal Y, Marks DS. 2022. TranceptEVE: combining family-specific and family-agnostic models of protein sequences for improved fitness prediction. bioRxiv. https://doi.org/10.1101/2022.12.07.519495.

27. Su J, Han C, Zhou Y, Shan J, Zhou X, Yuan F. 2024. SaProt: protein language modeling with structure-aware vocabulary. The Twelfth International Conference on Learning Representations (ICLR 2024).

28. Dauparas J, Anishchenko I, Bennett N, Bai H, Ragotte RJ, Milles LF, Wicky BIM, Courbet A, de Haas RJ, Bethel N, Leung PJY, Huddy TF, Pellock S, Tischer D, Chan F, Koepnick B, Nguyen H, Kang A, Sankaran B, Bera AK, King NP, Baker D. 2022. Robust deep learning-based protein sequence design using ProteinMPNN. Science 378:49–56. https://doi.org/10.1126/science.add2187.

29. Notin P, Kollasch A, Ritter D, van Niekerk L, Paul S, Spinner H, Rollins N, Shaw A, Orenbuch R, Weitzman R, Frazer J, Dias M, Franceschi D, Gal Y, Marks D. 2023. ProteinGym: large-scale benchmarks for protein fitness prediction and design. Advances in Neural Information Processing Systems 36 (NeurIPS 2023), Datasets and Benchmarks Track.

30. Weinreich DM, Delaney NF, DePristo MA, Hartl DL. 2006. Darwinian evolution can follow only very few mutational paths to fitter proteins. Science 312:111–114. https://doi.org/10.1126/science.1123539.

31. Firnberg E, Ostermeier M. 2013. The genetic code constrains yet facilitates Darwinian evolution. Nucleic Acids Res 41:7420–7428. https://doi.org/10.1093/nar/gkt536.

32. Salverda MLM, De Visser JAGM, Barlow M. 2010. Natural evolution of TEM-1 β-lactamase: experimental reconstruction and clinical relevance. FEMS Microbiol Rev 34:1015–1036. https://doi.org/10.1111/j.1574-6976.2010.00222.x.

33. Wang Y, Hao Y, Ranieri M, Abramyan TM, Tsidilkovski L, Hollenberg M, Lopez A, Moore XTR, Sherman F, Deng J, Saribekyan H, Papoian G, Wong K, Shum E, Poirier JT. 2025. Deep mutational scanning reveals EGFR mutations conferring resistance to the 4th-generation EGFR tyrosine kinase inhibitor BLU-945. NPJ Precis Oncol 9:294. https://doi.org/10.1038/s41698-025-01086-2.

34. Fowler DM, Fields S. 2014. Deep mutational scanning: a new style of protein science. Nat Methods 11:801–807. https://doi.org/10.1038/nmeth.3027.

35. Esposito D, Weile J, Shendure J, Starita LM, Papenfuss AT, Roth FP, Fowler DM, Rubin AF. 2019. MaveDB: an open-source platform to distribute and interpret data from multiplexed assays of variant effect. Genome Biol 20:223. https://doi.org/10.1186/s13059-019-1845-6.

36. Rubin AF, Stone J, Bianchi AH, Capodanno BJ, Da EY, Dias M, Esposito D, Frazer J, Fu Y, Grindstaff SB, Harrington MR, Li I, McEwen AE, Min JK, Moore N, Moscatelli OG, Ong J, Polunina PV, Rollins JE, Rollins NJ, Snyder AE, Tam A, Wakefield MJ, Ye SS, Starita LM, Bryant VL, Marks DS, Fowler DM. 2025. MaveDB 2024: a curated community database with over seven million variant effects from multiplexed functional assays. Genome Biol 26:13. https://doi.org/10.1186/s13059-025-03476-y.

37. Chen JZ, Bisardi M, Lee D, Cotogno S, Zamponi F, Weigt M, Tokuriki N. 2024. Understanding epistatic networks in the B1 β-lactamases through coevolutionary statistical modeling and deep mutational scanning. Nat Commun 15:8441. https://doi.org/10.1038/s41467-024-52614-w.

38. Mehlhoff JD, Ostermeier M. 2023. Genes vary greatly in their propensity for collateral fitness effects of mutations. Mol Biol Evol 40:msad038. https://doi.org/10.1093/molbev/msad038.

39. Stiffler MA, Hekstra DR, Ranganathan R. 2015. Evolvability as a function of purifying selection in TEM-1 β-lactamase. Cell 160:882–892. https://doi.org/10.1016/j.cell.2015.01.035.

40. Firnberg E, Labonte JW, Gray JJ, Ostermeier M. 2014. A comprehensive, high-resolution map of a gene's fitness landscape. Mol Biol Evol 31:1581–1592. https://doi.org/10.1093/molbev/msu081.

41. Chen JZ, Fowler DM, Tokuriki N. 2020. Comprehensive exploration of the translocation, stability and substrate recognition requirements in VIM-2 lactamase. Elife 9:e56707. https://doi.org/10.7554/eLife.56707.

42. Chen JZ, Fowler DM, Tokuriki N. 2022. Environmental selection and epistasis in an empirical phenotype-environment-fitness landscape. Nat Ecol Evol 6:427–438. https://doi.org/10.1038/s41559-022-01675-5.

43. Judge A, Sankaran B, Hu L, Palaniappan M, Birgy A, Prasad BVV, Palzkill T. 2024. Network of epistatic interactions in an enzyme active site revealed by large-scale deep mutational scanning. Proc Natl Acad Sci U S A 121:e2313513121. https://doi.org/10.1073/pnas.2313513121.

44. Naas T, Oueslati S, Bonnin RA, Dabos ML, Zavala A, Dortet L, Retailleau P, Iorga BI. 2017. Beta-lactamase database (BLDB) – structure and function. J Enzyme Inhib Med Chem 32:917–919. https://doi.org/10.1080/14756366.2017.1344235.

45. Alcock BP, Huynh W, Chalil R, Smith KW, Raphenya AR, Wlodarski MA, Edalatmand A, Petkau A, Syed SA, Tsang KK, Baker SJC, Dave M, McCarthy MC, Mukiri KM, Nasir JA, Golbon B, Imtiaz H, Jiang X, Kaur K, Kwong M, Liang ZC, Niu KC, Shan P, Yang JYJ, Gray KL, Hoad GR, Jia B, Bhando T, Carfrae LA, Farha MA, French S, Gordzevich R, Rachwalski K, Tu MM, Bordeleau E, Dooley D, Griffiths E, Zubyk HL, Brown ED, Maguire F, Beiko RG, Hsiao WWL, Brinkman FSL, Van Domselaar G, McArthur AG. 2023. CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database. Nucleic Acids Res 51:D690–D699. https://doi.org/10.1093/nar/gkac920.

46. Espanto AH. 2026. Predicting New Delhi metallo-beta-lactamase-1 (NDM-1) mutation-tolerant residues via ESM-2 embeddings and graph-based score propagation. Research Square. https://doi.org/10.21203/rs.3.rs-9186498/v1.

47. National Center for Biotechnology Information. n.d.. NCBI Pathogen Detection. National Library of Medicine (US), National Center for Biotechnology Information. https://www.ncbi.nlm.nih.gov/pathogens/.

48. Judge A, Hu L, Sankaran B, Van Riper J, Venkataram Prasad BV, Palzkill T. 2023. Mapping the determinants of catalysis and substrate specificity of the antibiotic resistance enzyme CTX-M β-lactamase. Commun Biol 6:35. https://doi.org/10.1038/s42003-023-04422-z.

49. Shrake A, Rupley JA. 1973. Environment and exposure to solvent of protein atoms. Lysozyme and insulin. J Mol Biol 79:351–371. https://doi.org/10.1016/0022-2836(73)90011-9.

50. Tien MZ, Meyer AG, Sydykova DK, Spielman SJ, Wilke CO. 2013. Maximum allowed solvent accessibilites of residues in proteins. PLoS One 8:e80635. https://doi.org/10.1371/journal.pone.0080635.

51. Yeh SW, Liu JW, Yu SH, Shih CH, Hwang JK, Echave J. 2014. Site-specific structural constraints on protein sequence evolutionary divergence: local packing density versus solvent exposure. Mol Biol Evol 31:135–139. https://doi.org/10.1093/molbev/mst178.

52. El-Gebali S, Mistry J, Bateman A, Eddy SR, Luciani A, Potter SC, Qureshi M, Richardson LJ, Salazar GA, Smart A, Sonnhammer ELL, Hirsh L, Paladin L, Piovesan D, Tosatto SCE, Finn RD. 2019. The Pfam protein families database in 2019. Nucleic Acids Res 47:D427–D432. https://doi.org/10.1093/nar/gky995.

53. Paysan-Lafosse T, Andreeva A, Blum M, Chuguransky SR, Grego T, Pinto BL, Salazar GA, Bileschi ML, Llinares-Lopez F, Meng-Papaxanthos L, Colwell LJ, Grishin NV, Schaeffer RD, Clementel D, Tosatto SCE, Sonnhammer E, Wood V, Bateman A. 2025. The Pfam protein families database: embracing AI/ML. Nucleic Acids Res 53:D523–D534. https://doi.org/10.1093/nar/gkae997.

54. Henikoff S, Henikoff JG. 1992. Amino acid substitution matrices from protein blocks. Proc Natl Acad Sci U S A 89:10915–10919. https://doi.org/10.1073/pnas.89.22.10915.

55. Kyte J, Doolittle RF. 1982. A simple method for displaying the hydropathic character of a protein. J Mol Biol 157:105–132. https://doi.org/10.1016/0022-2836(82)90515-0.

56. Chen JZ, Bisardi M, Lee D, Cotogno S, Zamponi F, Weigt M, Tokuriki N. 2024. Author correction: Understanding epistatic networks in the B1 β-lactamases through coevolutionary statistical modeling and deep mutational scanning. Nat Commun 15:10276. https://doi.org/10.1038/s41467-024-54714-z.
