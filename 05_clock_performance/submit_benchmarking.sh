#!/bin/bash
# Runs stage 05 scripts 01 to 03 on the collated clock tables and copies the predictions and coefficients of every clock
# to data/clock_outputs/. Submit from the repository root.

#SBATCH --job-name=clock_benchmarking
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module purge
module load gcc/11.1.0
module load R/4.5.1
for step in 01_prepare_benchmark_table 02_select_clocks 03_predict_selected_clocks; do
  Rscript 05_clock_performance/${step}.R
done
mkdir -p data/clock_outputs
cp "${DATA_ROOT}"/clock_fitting/collated/{clock_predictions,clock_coefficients}.csv.gz data/clock_outputs/
