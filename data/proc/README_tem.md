# TEM-1 beta-lactamase: DMS fitness + clinical variant catalogue

Second-enzyme replication set for the NDM-1 analysis. Built 2026-12-20.

Reproduce with:

```
python src/fetch_tem_data.py      # all raw downloads, idempotent
python src/build_tem_fitness.py   # -> data/proc/tem1_fitness.csv
python src/build_tem_catalog.py   # -> data/proc/tem1_variant_catalog.csv
python src/validate_tem.py        # re-runs every check below
```

## THE NUMBERING PROBLEM, AND HOW IT WAS SETTLED

TEM positions appear in two mutually incompatible conventions.

| | |
|---|---|
| **sequential** | 1..286 along the TEM-1 **precursor** (signal peptide = 1..23). Used by UniProt P62593, NCBI AMRProt, and MaveDB's HGVS `p.` strings. |
| **ABLER** (Ambler) | the class A standard numbering (Ambler 1991). Used by the clinical literature and every TEM-N allele definition: S70, S130, E166, G238, E240, R244, M182T. |

They differ by a **piecewise** offset, because ABLER reserves numbers for residues
other class A enzymes have and TEM does not:

```
seq   1..236  ->  ABLER   3..238     (+2)
                  [ABLER 239 does not exist in TEM]
seq 237..249  ->  ABLER 240..252     (+3)
                  [ABLER 253 does not exist in TEM]
seq 250..286  ->  ABLER 254..290     (+4)
seq 287 (stop) -> ABLER 291
```

So the mature protein is seq 24..286 = **ABLER 26..290**.

This was **derived, not assumed**, and verified four independent ways:

1. **Row-by-row against a curated second opinion.** The MaveDB release of the
   Firnberg scan carries *both* a sequential HGVS string *and* an explicit
   `ambler` column. All **5,740 rows** agree with the map above — and each
   sequential position maps to exactly one ABLER number, with the gaps falling
   out at 239 and 253 rather than being put there by hand.
2. **WT residue identity at every position**, the check that matters most:
   every row of both deliverables was re-read against the TEM-1 sequence at
   both coordinates. **0 mismatches** out of 5,740 fitness rows and 656
   catalogued substitutions.
3. **25 literature-fixed landmark residues**, including all four canonical
   class A motifs: S70-T-F-K73, S130-D131-N132, E166..N170, K234-S-G-A-G238,
   plus E104, R164, M182, E240, R244, T265, R275, N276, W290.
4. **Phenotype coherence** of the finished catalogue (below) — a numbering
   error would scramble this completely, and it does not.

`pos` is **ABLER** in both files, so they join directly. `pos_seq` /
`mutations_seq` carry the sequential coordinate alongside, so nothing is lost.

## tem1_fitness.csv

`pos` (ABLER), `pos_seq`, `wt`, `mut`, `region`, then one column per condition.
5,740 rows; 5,434 are missense (= 286 x 19), the rest synonymous or nonsense.
Blank = not measured in that condition.

**Stiffler, Poelwijk, Hayden & Ranganathan 2015**, *Cell* 160:882-892,
doi `10.1016/j.cell.2015.01.035` — via MaveDB `urn:mavedb:00000086`.
A **complete** single-missense scan of the mature protein: 263 positions x 19 =
**4,997 substitutions, no gaps**, measured at every condition.
Scores are log-scale relative fitness; 0 = wild-type-like, negative = depleted.

| column | selection |
|---|---|
| `stiffler_amp_10` | ampicillin 10 ug/ml |
| `stiffler_amp_39` | ampicillin 39 ug/ml |
| `stiffler_amp_156` | ampicillin 156 ug/ml |
| `stiffler_amp_625` | ampicillin 625 ug/ml |
| `stiffler_amp_2500` | ampicillin 2500 ug/ml |
| `stiffler_ctx_0.15` | cefotaxime 0.15 ug/ml |
| `stiffler_unselected` | no antibiotic (control) |

The five ampicillin levels are a purifying-selection ladder — the median score
falls -0.007, -0.011, -0.024, -0.040, -0.942 as the dose rises. This is the
multi-selection-strength design that matches the NDM dataset.

**Firnberg, Labonte, Gray & Ostermeier 2014**, *Mol Biol Evol* 31:1581-1592,
doi `10.1093/molbev/msu081` — via MaveDB `urn:mavedb:00000070-a-2`
(publisher supplement `Data_S1-S4.xlsx` also mirrored in
`data/raw/tem/firnberg/`, retrieved through Europe PMC).
`firnberg_fitness` is relative fitness W on a **LINEAR** scale (1 = wild-type,
0 = null) with `firnberg_err`. 5,483 values covering all 286 precursor
positions **including the signal peptide**, plus synonymous and nonsense.

> The two studies use different scales and signs. Do not pool the columns
> without transforming; rank-based comparison is safest.

## tem1_variant_catalog.csv

`variant`, `accession`, `n_mutations`, `mutations` (ABLER, `E104K;G238S`),
`mutations_seq`, `indels`, `source`, `n_sources`, `concordant`, `bush_jacoby`,
`phenotype`, `subclass`, `synonyms`, `product_name`, `pubmed`.

- **282 TEM alleles listed**, **255 with a published protein sequence**
  (27 are named in BLDB with no sequence deposited; they carry empty
  `mutations` and `source = bldb_listed_no_sequence` — drop them before counting).
- **171 distinct substitutions at 119 distinct ABLER positions**; 656
  substitution instances across alleles. 1-11 substitutions per allele
  (median 2).
- 6 alleles carry an indel, reported in `indels` and excluded from
  `n_mutations`: TEM-123/124/161 (`delA248`), TEM-178 (`delE212`),
  TEM-187 (`delW290`), TEM-239 (`insQ@5`).

Substitutions were **derived by aligning each allele's protein sequence to
TEM-1** (exact Needleman-Wunsch, `src/tem_align.py`), not transcribed from any
prose allele table. The WT letter is therefore read off the reference by
construction, so a numbering slip cannot yield a plausible-looking row.

Sources, both parsed independently:
- NCBI **AMRFinderPlus** Reference Gene Catalog + `AMRProt.fa`, database
  version `2026-10-29.1`, from `.../AMRFinderPlus/database/latest/` — the LIVE
  path. (`.../Antimicrobial_resistance/data/latest/` is frozen at 2019; not used.)
- **BLDB** (bldb.eu) class A table + one protein FASTA per allele.

### Phenotype coherence (independent sanity check)

Derived purely from sequence, then crossed against BLDB's Bush-Jacoby group.
"ESBL positions" = ABLER 104/164/237/238/240; "IRT positions" = 69/130/165/244/275/276.

| group | n | has ESBL pos | has IRT pos |
|---|---|---|---|
| 2b (broad spectrum) | 14 | 0% | 0% |
| 2be (ESBL) | 85 | **94%** | 4% |
| 2br (inhibitor-resistant) | 36 | 0% | **100%** |
| 2ber (both) | 10 | **100%** | **90%** |

and the substitution frequency ranking is the known TEM landscape:
E104K (60 alleles), G238S (44), R164S (39), M182T (39), Q39K (35), E240K (32),
T265M (24), L21F (23), R164H (21), M69L (19), N276D (13), M69V (11), R244S (9).

### Caveats — read before using

- **The two databases are not fully independent.** They agree on
  **234/234** alleles present in both, but for most of these they cite the
  *same* GenBank accession. That agreement proves faithful transcription of the
  same deposited protein, **not** independent confirmation of the allele
  assignment against its original publication.
- **Some deposited sequences may be mislabelled.** Spot-checking against
  commonly cited allele definitions, most matched but several did not
  (e.g. TEM-4, TEM-20, TEM-43). These were *not* corrected: the files report
  what the databases actually hold. TEM-193 (10 substitutions, incl. E166G and
  N170T in the catalytic omega loop) and TEM-194 (11) are likely divergent or
  misassigned rather than ordinary TEM alleles — consider excluding outliers
  with high `n_mutations`.
- `bush_jacoby` / `phenotype` are sparse: BLDB leaves them blank for 105 / 128
  of the 282 alleles, mostly recent ones.

## Coverage of the catalogue by the DMS

| | |
|---|---|
| distinct clinical substitutions | 171 (119 ABLER positions) |
| measured by Firnberg | **171 / 171 (100%)** |
| measured by Stiffler | 154 / 171 (90%) |
| measured by either | **171 / 171 (100%)** |

The 17 Stiffler misses are *all* at ABLER < 26 — the signal peptide, which that
library does not cover: S4D, I5P, Q6K, H7Y, F8S, A11T/S, L12R, I13L/F/R,
F16L/S, L21I/F, P22H, A25V. For mature-protein analyses Stiffler is complete.

## Not obtained

- **Deng et al. 2012** (*J Mol Biol* 424:150-167, doi `10.1016/j.jmb.2012.09.014`)
  — not in PMC or Europe PMC, publisher paywalled. Not pursued; the two scans
  above already give complete coverage.
- The **Cell** publisher supplement for Stiffler is paywalled, and PMC's file
  endpoint sits behind a proof-of-work bot check, which was not attempted. The
  MaveDB release used instead is the curators' deposit of the same data and is
  richer: it splits out all seven selection conditions separately.
