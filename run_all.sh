#!/usr/bin/env bash
#
# Run the full analysis pipeline, in order.
#
#   ./run_all.sh                 analysis + replication + figures (from committed data/proc)
#   ./run_all.sh --skip-slow     the same, minus the neural models (minutes, not hours)
#   ./run_all.sh --from-raw      also re-download and rebuild everything from public sources
#   ./run_all.sh --resume        skip steps that already completed successfully
#   ./run_all.sh --list          print the steps and exit
#
# Steps are recorded in .pipeline_stamps/ only when they exit 0, so --resume picks up
# exactly where a failed or interrupted run stopped.
#
set -euo pipefail

cd "$(dirname "$0")"
export PYTHONPATH="${PYTHONPATH:-}${PYTHONPATH:+:}src"
PYTHON="${PYTHON:-python}"

STAMPS=".pipeline_stamps"
LOG="pipeline.log"
FROM_RAW=0; SKIP_SLOW=0; RESUME=0; LIST=0

for arg in "$@"; do
  case "$arg" in
    --from-raw)  FROM_RAW=1 ;;
    --skip-slow) SKIP_SLOW=1 ;;
    --resume)    RESUME=1 ;;
    --force)     RESUME=0; rm -rf "$STAMPS" ;;
    --list)      LIST=1 ;;
    -h|--help)   sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown option: $arg (try --help)" >&2; exit 2 ;;
  esac
done

mkdir -p "$STAMPS"

# step <id> <tag> <description> <command...>
#   tag: raw  = needs network, only with --from-raw
#        slow = neural model, skipped by --skip-slow
#        core = always runs
declare -a IDS=() TAGS=() DESCS=() CMDS=()
step() { IDS+=("$1"); TAGS+=("$2"); DESCS+=("$3"); shift 3; CMDS+=("$*"); }

# ---------------------------------------------------------------- raw rebuild
step build_ndm_catalog    raw  "NDM allele catalogue (NCBI/BLDB/CARD)"   "$PYTHON src/build_ndm_catalog.py data/raw/ndm_catalog data/proc"
step build_ndm_years      raw  "first-report years per allele"           "$PYTHON src/build_ndm_years.py data/raw/ndm_catalog data/proc"
step fetch_tem_data       raw  "TEM-1 scans via MaveDB"                  "$PYTHON src/fetch_tem_data.py"
step build_tem_fitness    raw  "tidy TEM-1 fitness table"                "$PYTHON src/build_tem_fitness.py"
step build_tem_catalog    raw  "TEM allele catalogue"                    "$PYTHON src/build_tem_catalog.py"
step validate_tem         raw  "TEM numbering + wild-type checks"        "$PYTHON src/validate_tem.py"
step mehlhoff_tidy        raw  "Mehlhoff collateral-fitness scans"       "$PYTHON src/mehlhoff_tidy.py data/raw/mehlhoff Data_S1 data/raw/mehlhoff/ndm1_fitness_long.csv && $PYTHON src/mehlhoff_tidy.py data/raw/mehlhoff Data_S2 data/raw/mehlhoff/cat1_fitness_long.csv && $PYTHON src/mehlhoff_tidy.py data/raw/mehlhoff Data_S3 data/raw/mehlhoff/aadb_fitness_long.csv"

# ------------------------------------------------------------------ predictors
step common               core "sequence, variants, label-set proof"     "$PYTHON src/common.py"
step esm_scores           slow "ESM-2 8M/35M/150M/650M + ESM-1v"         "$PYTHON src/esm_scores.py"
step msa_transformer      slow "MSA Transformer (grouped masking)"       "$PYTHON src/msa_transformer.py --rows 128 --groups 16 --validate"
step eve_vae              slow "variational autoencoder"                 "$PYTHON src/eve_vae.py"
step build_msa            core "Pfam PF00753, pass 1"                    "$PYTHON src/build_msa.py"
step extract_msa          core "Pfam pass 2 -> positions 72-250"         "$PYTHON src/extract_msa.py"
step msa_models           core "profile + mean-field DCA"                "$PYTHON src/msa_models.py"
step chen_msa             core "curated B1 alignment + published CDE"    "$PYTHON src/chen_msa.py"
step structure            core "3SPU: RSA, WCN, contacts, Zn distances"  "$PYTHON src/structure.py"
step mpnn_scores          slow "ProteinMPNN x4"                          "$PYTHON src/mpnn_scores.py"
step baselines            core "BLOSUM62, biophysical baselines"         "$PYTHON src/baselines.py"

# -------------------------------------------------------------------- analysis
step ndmgnn_repro         core "leakage reproduction + fake-label control" "$PYTHON src/ndmgnn_repro.py"
step accessibility        core "codon reachability from the real CDS"    "$PYTHON src/accessibility.py"
step evaluate             core "the 35-predictor benchmark"              "$PYTHON src/evaluate.py"
step clinical_expanded    core "full 100-allele catalogue analysis"      "$PYTHON src/clinical_expanded.py"
step conservatism         core "constraint / conservatism mechanism"     "$PYTHON src/conservatism.py"
step complementarity      core "is ESM-2 just burial?"                   "$PYTHON src/complementarity.py"
step emergence_model      core "ranking model + watchlist"               "$PYTHON src/emergence_model.py"

# ----------------------------------------------------------------- replication
step tem_replication      core "replication in TEM-1"                    "$PYTHON src/tem_replication.py"
step vim_prep             core "VIM-2 fitness + VIM-2-clade catalogue"   "$PYTHON src/vim_prep.py"
step vim_replication      core "replication in VIM-2"                    "$PYTHON src/vim_replication.py"
step ctxm_prep            core "CTX-M-9 cluster catalogue"               "$PYTHON src/ctxm_prep.py"
step ctxm_replication     core "CTX-M: the two DMS-free tests"           "$PYTHON src/ctxm_replication.py"
step gradient             core "constraint gradient, all readouts"       "$PYTHON src/gradient_across_enzymes.py"

# ------------------------------------------------------- prospective + figures
step collection_dates     raw  "isolate collection dates"                "$PYTHON src/build_collection_dates.py data/raw data/proc"
step temporal             core "prospective freeze-and-predict test"     "$PYTHON src/temporal.py"
step temporal_sens        core "lone-early-date sensitivity test"        "$PYTHON src/temporal_sensitivity.py"
step figures              core "all eight figures"                       "$PYTHON src/figures.py"

selected() {   # $1 = tag
  case "$1" in
    raw)  [ "$FROM_RAW" -eq 1 ] ;;
    slow) [ "$SKIP_SLOW" -eq 0 ] ;;
    *)    true ;;
  esac
}

if [ "$LIST" -eq 1 ]; then
  printf "%-22s %-5s %s\n" STEP TAG DESCRIPTION
  for i in "${!IDS[@]}"; do
    selected "${TAGS[$i]}" && mark=" " || mark="-"
    printf "%s%-22s %-5s %s\n" "$mark" "${IDS[$i]}" "${TAGS[$i]}" "${DESCS[$i]}"
  done
  echo
  echo "(lines marked '-' are skipped with the current options)"
  exit 0
fi

: > "$LOG"
started=$(date +%s)
ran=0; skipped=0

echo "pipeline starting -- logging to $LOG"
[ "$SKIP_SLOW" -eq 1 ] && echo "  --skip-slow: neural models will be skipped (results/ ships with their output)"
[ "$FROM_RAW" -eq 1 ]  && echo "  --from-raw: will re-download from public sources (needs network, takes a while)"
echo

for i in "${!IDS[@]}"; do
  id="${IDS[$i]}"; tag="${TAGS[$i]}"; desc="${DESCS[$i]}"; cmd="${CMDS[$i]}"

  if ! selected "$tag"; then skipped=$((skipped+1)); continue; fi
  if [ "$RESUME" -eq 1 ] && [ -f "$STAMPS/$id" ]; then
    printf "  %-22s skipped (already done)\n" "$id"; skipped=$((skipped+1)); continue
  fi

  printf "  %-22s %s ... " "$id" "$desc"
  t0=$(date +%s)
  {
    echo "=============================================================="
    echo "STEP $id -- $desc"
    echo "CMD  $cmd"
    echo "=============================================================="
  } >> "$LOG"

  if eval "$cmd" >> "$LOG" 2>&1; then
    printf "ok (%ds)\n" "$(( $(date +%s) - t0 ))"
    touch "$STAMPS/$id"; ran=$((ran+1))
  else
    code=$?
    printf "FAILED (exit %d)\n" "$code"
    echo
    echo "Last 25 lines of $LOG:"
    tail -25 "$LOG" | sed 's/^/    /'
    echo
    if [ "$id" = "mpnn_scores" ]; then
      echo "Note: ProteinMPNN is a separate checkout, not a pip package. Clone it from"
      echo "https://github.com/dauparas/ProteinMPNN and point src/mpnn_scores.py at its"
      echo "weights directory, or re-run with --skip-slow to leave the committed scores in place."
    fi
    echo "Fix the problem and re-run with --resume to continue from here."
    exit "$code"
  fi
done

echo
printf "done: %d steps run, %d skipped, %ds total\n" "$ran" "$skipped" "$(( $(date +%s) - started ))"
echo "full log: $LOG"
