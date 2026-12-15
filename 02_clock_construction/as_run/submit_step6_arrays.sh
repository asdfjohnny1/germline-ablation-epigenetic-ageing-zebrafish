#!/bin/bash
# Lists the step-4 scaffold files for each CpG aggregation strategy and submits
# the six step-6 array jobs, then the collation job once all arrays succeed.
# Submit from the repository root (run_clock_pipeline.sh does this).

#SBATCH --job-name=submit_step6
#SBATCH --partition=compute
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

: "${EPICLOCK_ROOT:?Set EPICLOCK_ROOT to the HPC project directory}"
cd "${SLURM_SUBMIT_DIR:-.}"
RESULTS="${EPICLOCK_ROOT}/longitudinal/making_clocks/results"

array_ids=()
for g in point tile cluster; do
  LIST="${RESULTS}/${g}_clock/scaffold_file_list.txt"
  if [[ "$g" == "cluster" ]]; then
    find "${RESULTS}/cluster_clock/step3.2" -name "*_step_3_3.rds" | sort > "$LIST"
  else
    find "${RESULTS}/${g}_clock/step4" -name "*_clock_setup.rds" | sort > "$LIST"
  fi
  N=$(wc -l < "$LIST")
  if [[ "$N" -eq 0 ]]; then echo "No scaffold files for ${g}" >&2; exit 1; fi
  for fam in lasso elastic_net; do
    id=$(sbatch --parsable --export=ALL --array=0-$((N - 1))%100 \
      "02_clock_construction/as_run/step6_final_model_fitting/hpc_array_jobs/submit_${g}_${fam}.sh")
    echo "Submitted ${g} ${fam}: ${id} (${N} tasks)"
    array_ids+=("$id")
  done
done

dep=$(IFS=:; echo "${array_ids[*]}")
sbatch --parsable --export=ALL --dependency=afterok:${dep} 03_combine_results/as_run/submit_collate_model_metrics.sh
