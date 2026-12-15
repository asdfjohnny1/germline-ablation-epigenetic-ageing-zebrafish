#!/bin/bash
# Submits the genotyping jobs in order: sorting every alignment (array), then
# dnd1 read extraction and per-chromosome SNP calling.
# Usage (from the repository root): bash 04_sample_qc/submit_genotyping.sh

set -euo pipefail
source hpc_config.sh
N=$(find "$ALIGN_DIR" -maxdepth 1 \( -name "*.sam" -o -name "*.bam" \) | wc -l)
[[ "$N" -gt 0 ]] || { echo "No .sam or .bam files in $ALIGN_DIR (check hpc_config.sh)" >&2; exit 1; }
[[ -f "${GENOME_FA}.fai" ]] || { echo "Missing ${GENOME_FA}.fai (check hpc_config.sh)" >&2; exit 1; }

sort_id=$(sbatch --parsable --export=ALL --array=0-$((N - 1))%50 04_sample_qc/04_sort_alignments.sh)
dnd1_id=$(sbatch --parsable --export=ALL --dependency=afterok:${sort_id} 04_sample_qc/05_dnd1_reads.sh)
snp_id=$(sbatch --parsable --export=ALL --dependency=afterok:${sort_id} --array=0-24 04_sample_qc/07_call_snps.sh)
echo "Sorting ${N} files: ${sort_id}; dnd1 reads: ${dnd1_id}; SNP calling: ${snp_id}"
