#!/bin/bash
# Step 6 array job, cluster clocks, elastic net: one task per scaffold file.
# Submit from the repository root (run_clock_pipeline.sh does this).

#SBATCH --job-name=cluster_elastic_net_step6
#SBATCH --partition=compute
#SBATCH --mem=300G
#SBATCH --cpus-per-task=3
#SBATCH --time=7-00:00:00
#SBATCH -o log/%x-%A-%a.out
#SBATCH -e log/%x-%A-%a.err

module purge
module load gcc/11.1.0
module load R/4.5.1
module load OpenJDK/jdk-23.0.2

: "${EPICLOCK_ROOT:?Set EPICLOCK_ROOT to the HPC project directory}"
cd "$SLURM_SUBMIT_DIR"
export TMPDIR="${EPICLOCK_ROOT}/tmp"
mkdir -p "$TMPDIR"

# Scaffold list written by 02_clock_construction/as_run/submit_step6_arrays.sh
LIST="${EPICLOCK_ROOT}/longitudinal/making_clocks/results/cluster_clock/scaffold_file_list.txt"
[[ -f "$LIST" && -s "$LIST" ]] || { echo "Missing scaffold list: $LIST" >&2; exit 1; }
mapfile -t FILE_LIST < "$LIST"
INPUT_FILE=${FILE_LIST[$SLURM_ARRAY_TASK_ID]}
echo "Task $SLURM_ARRAY_TASK_ID: $INPUT_FILE"
Rscript 02_clock_construction/as_run/step6_final_model_fitting/cluster_elastic_net.R "$INPUT_FILE"
