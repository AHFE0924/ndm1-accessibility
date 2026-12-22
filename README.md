# Codon accessibility and chemical conservatism in clinical β-lactamase variants

Code and derived data for the manuscript *"Clinically observed NDM-1 substitutions are
codon-accessible: a prospectively validated model of resistance-variant emergence."*

Which substitutions in a resistance enzyme will show up in patients next? The usual framing asks
which *positions* tolerate mutation. Measured against a deep mutational scan of NDM-1 and a
catalogue of 100 clinical alleles, that framing turns out to lose most of the signal — and what
recovers it is mundane: whether a substitution is reachable by a single nucleotide change, and
whether it is chemically conservative.

## What's here

| Result | Where |
|---|---|
| 35-predictor zero-shot benchmark against measured meropenem fitness | `results/final/benchmark_substitution.csv` |
| Clinical analysis, full 100-allele catalogue | `results/final/clinical_full_summary.json` |
| Conservatism and the constraint gradient | `results/final/conservatism.json` |
| Emergence classifier and feature importance | `results/final/emergence_model.json` |
| **Ranked watchlist of substitutions not yet observed** | `results/final/watchlist.csv` |
| Prospective freeze-and-predict test | `results/final/temporal.json` |
| Replication in TEM-1, VIM-2, CTX-M | `results/tem/`, `results/vim/`, `results/ctxm/` |
| Circularity control (see below) | `results/ndmgnn/control.json` |
| Figures | `figs/` |

Derived inputs are in `data/proc/` — variant catalogues, tidied fitness tables, verified coding
sequences. These are committed so the numbers can be checked without re-downloading anything.

**`data/raw/` is not in this repository.** It is ~208 MB of third-party data under its own
licences, which this project does not redistribute. Two of the nine sources are fetched by
script; the rest must be downloaded by hand before `--from-raw` will work. See
[Getting the raw data](#getting-the-raw-data).

## The circularity control

The most reusable thing here is a negative result and a one-line diagnostic.

A family of variant-prediction methods scores positions by the variance of some representation
(language-model embeddings, say) across a set of known variant sequences. When those variant
sequences are built by applying the known mutations to the wild type, the variance is non-zero
*only* at the labelled positions. The score then recovers the evaluation labels by construction.

The test: **replace the real mutation set with randomly invented ones and re-run unchanged.**

```
python src/ndmgnn_repro.py
```

A method with real signal cannot score a random label set. This one returns AUROC 1.000 ± 0.000
over 20 draws, against 0.994 on the real labels. If you are building anything that derives a
score from the same variant set you evaluate on, run this before you believe your numbers.

## Install

Python 3.10+.

```
pip install -r requirements.txt
```

`torch` is the heavy dependency, needed only for the language-model and VAE steps. A GPU makes
those much faster but is not required; everything else runs on CPU in seconds to minutes.

ProteinMPNN is a separate checkout — clone it and point `src/mpnn_scores.py` at the weights
directory. See <https://github.com/dauparas/ProteinMPNN>.

## Reproducing

Everything at once:

```bash
./run_all.sh                 # analysis + replication + figures, from the committed data/proc
./run_all.sh --skip-slow     # the same without the neural models -- about 3 minutes
./run_all.sh --from-raw      # also rebuild data/proc from data/raw (see Getting the raw data)
./run_all.sh --list          # show the steps without running anything
```

Steps are stamped on success, so `--resume` continues from wherever a run stopped. Output goes
to `pipeline.log`; on failure the script prints the tail of it and tells you which step broke.
A full `--skip-slow` run takes about 205 seconds and reproduces every number in the manuscript.

Or run the steps yourself, from the repository root, in order. Steps marked **slow** are the
language models; the rest are fast.

```bash
python src/common.py                   # sequence, variants, label-set proof
python src/esm_scores.py               # ESM-2 8M/35M/150M/650M + ESM-1v          [slow]
python src/msa_transformer.py --rows 128 --groups 16 --validate   #              [slow]
python src/eve_vae.py                  # VAE (under-trained; see manuscript note) [slow]
python src/build_msa.py                # Pfam PF00753 pass 1
python src/extract_msa.py              # pass 2 -> positions 72-250
python src/msa_models.py               # profile + mean-field DCA
python src/chen_msa.py                 # curated B1 alignment + published CDE
python src/structure.py                # 3SPU: RSA, WCN, contacts, Zn distances
python src/mpnn_scores.py              # ProteinMPNN x4
python src/baselines.py                # BLOSUM62, biophysics
python src/ndmgnn_repro.py             # reproduction + fake-label control
python src/accessibility.py            # codon reachability from the real CDS
python src/evaluate.py                 # the benchmark
python src/clinical_expanded.py        # full 100-allele catalogue analysis
python src/conservatism.py             # the constraint/conservatism mechanism
python src/complementarity.py          # is ESM-2 just burial?
python src/emergence_model.py          # ranking model + watchlist
python src/tem_replication.py          # replication in TEM-1
python src/vim_prep.py                 # VIM-2 fitness + VIM-2-clade catalogue
python src/vim_replication.py          # replication in VIM-2
python src/ctxm_prep.py                # CTX-M-9 cluster catalogue
python src/ctxm_replication.py         # the two DMS-free tests in CTX-M
python src/gradient_across_enzymes.py  # the gradient, all readouts, all enzymes
python src/build_collection_dates.py   # isolate collection dates
python src/temporal.py                 # prospective freeze-and-predict test
python src/figures.py                  # figures
```

The replication scripts import shared helpers from `src/`, so run them with the project root as
the working directory:

```bash
PYTHONPATH=src python src/vim_replication.py
```

`src/msa_transformer.py` masks columns in well-separated groups rather than one at a time, which
is an approximation. `--validate` checks it against exact single-column masking on a sample of
columns; it agrees at Spearman 0.9994.

## Getting the raw data

Nothing here is redistributed. Each source keeps its own licence and terms.

| Source | What | Download | Script that reads it |
|---|---|---|---|
| Chen et al. 2024, *Nat Commun* 15:10276 — NDM-1 scan + curated B1 alignment | supplementary workbooks | by hand | `src/xlsx2csv.py`, `src/chen_msa.py` |
| Chen et al. 2020, *eLife* 9:e56707 — VIM-2 scan + natural variants | supplementary files 2A/2J/2K | by hand | `src/vim_prep.py` |
| Stiffler et al. 2015, *Cell* 160:882 and Firnberg et al. 2014 — TEM-1 scans, via MaveDB | fitness tables | **scripted** | `src/fetch_tem_data.py`, `src/build_tem_fitness.py` |
| NCBI AMRFinderPlus Reference Gene Catalog | allele catalogues (NDM, TEM, CTX-M) | by hand | `src/build_ndm_catalog.py`, `src/build_tem_catalog.py`, `src/ctxm_prep.py` |
| BLDB and CARD | cross-check of allele calls | by hand | `src/build_ndm_catalog.py` |
| NCBI Pathogen Detection | isolate collection dates | **scripted** | `src/build_collection_dates.py` |
| GenBank / UniProt | coding sequences, reference proteins | **scripted** (GenBank), by hand (UniProt) | `src/build_collection_dates.py`, `src/vim_prep.py` |
| PDB 3SPU | NDM-1 structure | by hand | `src/structure.py` |
| Pfam PF00753 | alignment | by hand | `src/build_msa.py` |

Only the two rows marked **scripted** are downloaded by the pipeline. The others are
processed by the script named, but the file itself has to be in `data/raw/` first. The
scripts say which filename they expect when one is missing.

Substitutions are called by aligning each allele's deposited protein sequence to the reference,
not transcribed from allele tables, and every coding sequence is verified to translate exactly
to its reference protein before being used.

## Relationship to earlier work

This supersedes an earlier preprint by the same author (doi:10.21203/rs.3.rs-9186498/v1) and the
repository `AHFE0924/NDMGNN`. That work's central result is an artefact of the circular
construction described above; §2.7 of the manuscript documents it, and `src/ndmgnn_repro.py`
reproduces both the artefact and the control that detects it.

## Citing

See `CITATION.cff`. If you use the watchlist or the circularity control specifically, citing the
manuscript is enough; please also cite the original deep mutational scans, without which none of
this would exist.

## Licence

Code is MIT (`LICENSE`). Derived data tables in `data/proc/` and `results/` are CC BY 4.0
(`LICENSE-DATA`). Third-party data are not included and retain their original licences.
