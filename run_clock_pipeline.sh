#!/bin/bash
# Submits one step of the clock pipeline on SLURM.
# Usage (from the repository root): bash run_clock_pipeline.sh <step>
# Steps in run order
#   all        construct and analyse as one chain of jobs
#   construct  strand merging, annotation, feature matrices, the fitting array and the collation
#              (SKIP_ANNOTATION=1 reuses the stage 01 matrices)
#   benchmark  stage 05 scripts 01 to 03 on the collated tables
#   resplits   refits the selected clock in 100 repeats and summarises them (stage 05 scripts 04 and 05)
#   regions    methylation of the clock-selected regions (stage 04 script 08)
#   figures    analysis notebooks of stages 05 to 09 and the figures of stage 10 (run_all.R)
#   analyse    benchmark, resplits, regions and figures chained with dependencies
#   status     lists missing final outputs (check_outputs.sh)
# all moves an earlier results folder to results_previous/ before it starts.

set -euo pipefail
[[ -n "${1:-}" ]] || { sed -n '3,14p' "$0" >&2; exit 1; }
source hpc_config.sh
[[ "$1" == "status" ]] && exec bash check_outputs.sh
source slurm_log.sh

need() { [[ -f "$1" && -s "$1" ]] || { echo "Missing $1 (written by $2)" >&2; exit 1; }; }

inputs_ok() {
  need "$METADATA_FILE" "the sample metadata in data/"
  need "$GENETIC_ID_FILE" "04_sample_qc/02_genetic_identity_from_coverage.R"
  need "$SPLIT_FILE" "02_clock_construction/00_make_split.R"
  need "$(dirname "$SPLIT_FILE")/fish_resplits.csv" "02_clock_construction/00_make_split.R"
}
# Links the coverage file of every sample with an inferred individual into SAMPLE_COV_DIR, the input of the strand
# merging. Other coverage files in COV_DIR are listed and left out.
link_coverage() {
  local samples s f found n=0 bad=0
  samples=$(tail -n +2 "$GENETIC_ID_FILE" | cut -d, -f1 | tr -d '"\r')
  for s in $samples; do
    found=$({ compgen -G "${COV_DIR}/${s}[_.]*cov.gz" || true; } | wc -l | tr -d ' ')
    [[ "$found" == 1 ]] || { echo "${s}: ${found} coverage files in ${COV_DIR}, expected 1" >&2; bad=1; }
  done
  (( bad == 0 )) || exit 1
  rm -rf "${SAMPLE_COV_DIR:?}"
  mkdir -p "$SAMPLE_COV_DIR"
  for f in "$COV_DIR"/*.cov.gz; do
    s=$(basename "$f"); s=${s%%[_.]*}
    if grep -qxF "$s" <<< "$samples"; then
      ln -s "$f" "$SAMPLE_COV_DIR/"; n=$((n + 1))
    else
      echo "Left out, no inferred individual: $(basename "$f")"
    fi
  done
  echo "Coverage files used: ${n}"
}

submit_construct() {
  local mats launch
  if [[ "${SKIP_ANNOTATION:-0}" == "1" ]]; then
    [[ -d "$ANNOT_DIR" ]] || { echo "Missing $ANNOT_DIR (check hpc_config.sh)" >&2; exit 1; }
    mats=$(slurm_submit 02_clock_construction/submit_build_feature_matrices.sh)
  else
    local merge annot
    merge=$(slurm_submit 01_annotation/submit_merge_strands.sh)
    annot=$(slurm_submit --dependency=afterok:${merge} 01_annotation/submit_making_annotation.sh)
    mats=$(slurm_submit --dependency=afterok:${annot} 02_clock_construction/submit_build_feature_matrices.sh)
    echo "Submitted strand merging ${merge} and annotation ${annot}"
  fi
  launch=$(slurm_submit "$@" --dependency=afterok:${mats} 02_clock_construction/submit_fit_arrays.sh)
  echo "Submitted feature matrices ${mats} and the fitting launcher ${launch}, which submits the fits and the collation"
}

case "$1" in
  all)
    inputs_ok; link_coverage
    if [[ -d "$RESULTS_DIR" ]]; then
      [[ -e "${RESULTS_DIR}_previous" ]] && { echo "${RESULTS_DIR}_previous exists; move it away first" >&2; exit 1; }
      mv "$RESULTS_DIR" "${RESULTS_DIR}_previous"
    fi
    submit_construct --export=ALL,THEN_ANALYSE=1
    echo "The fitting launcher also submits the analyses" ;;
  construct)
    inputs_ok
    [[ "${SKIP_ANNOTATION:-0}" == "1" ]] || link_coverage
    submit_construct ;;
  benchmark)
    need "${DATA_ROOT}/clock_fitting/collated/clock_summary.csv" "03_combine_results/01_collate_cv_fits.R"
    slurm_submit 05_clock_performance/submit_benchmarking.sh ;;
  resplits)
    inputs_ok
    need "${RESULTS_DIR}/clock_benchmarking/selected_clocks.csv" "05_clock_performance/02_select_clocks.R"
    rs=$(slurm_submit 05_clock_performance/submit_resplits.sh)
    rsum=$(slurm_submit --dependency=afterok:${rs} 05_clock_performance/submit_resplit_summary.sh)
    echo "Submitted the refits ${rs} and their summary ${rsum}" ;;
  regions)
    need data/clock_outputs/clock_coefficients.csv.gz "05_clock_performance/submit_benchmarking.sh"
    slurm_submit 04_sample_qc/submit_region_methylation.sh ;;
  figures)
    for f in benchmark_table selected_clocks selected_clock_predictions selected_clock_summary resplit_summary resplit_sample_ages; do
      need "${RESULTS_DIR}/clock_benchmarking/${f}.csv" "stage 05"
    done
    need data/methylation/region_methylation.csv.gz "04_sample_qc/submit_region_methylation.sh"
    slurm_submit 10_final_manuscript_figures/submit_analysis_and_figures.sh ;;
  analyse)
    # AFTER names a collation job still to finish, so the collated tables need not exist yet
    inputs_ok
    [[ -n "${AFTER:-}" ]] || need "${DATA_ROOT}/clock_fitting/collated/clock_summary.csv" "03_combine_results/01_collate_cv_fits.R"
    bench=$(slurm_submit ${AFTER:+--dependency=afterok:${AFTER}} 05_clock_performance/submit_benchmarking.sh)
    rs=$(slurm_submit --dependency=afterok:${bench} 05_clock_performance/submit_resplits.sh)
    rsum=$(slurm_submit --dependency=afterok:${rs} 05_clock_performance/submit_resplit_summary.sh)
    reg=$(slurm_submit --dependency=afterok:${bench} 04_sample_qc/submit_region_methylation.sh)
    figs=$(slurm_submit --dependency=afterok:${rsum}:${reg} 10_final_manuscript_figures/submit_analysis_and_figures.sh)
    echo "Submitted benchmark ${bench}, refits ${rs}, their summary ${rsum}, region methylation ${reg} and figures ${figs}" ;;
  *)
    sed -n '3,14p' "$0" >&2; exit 1 ;;
esac
