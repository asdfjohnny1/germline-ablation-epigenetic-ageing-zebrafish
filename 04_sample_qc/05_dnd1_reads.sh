#!/bin/bash
# Writes, for every sorted BAM, the reads overlapping dnd1 (GRCz11
# chr14:7,397,000-7,410,000) and per-base depth across the gene, for
# 06_dnd1_genotype.R. Output: data/qc/dnd1_reads/<sample>_reads.tsv and _depth.tsv.
# Submit with submit_genotyping.sh.

#SBATCH --job-name=dnd1_reads
#SBATCH --partition=compute
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --time=06:00:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module load samtools

REGION="14:7397000-7410000"
OUT="data/qc/dnd1_reads"
mkdir -p "$OUT"
for bam in "${INPUT_ROOT}"/sorted_bams/*.bam; do
  sample=$(basename "$bam" .bam)
  # sample, read name, flag, alignment start, MAPQ, CIGAR
  samtools view "$bam" "$REGION" | awk -v s="$sample" 'BEGIN{OFS="\t"} {print s,$1,$2,$4,$5,$6}' > "${OUT}/${sample}_reads.tsv"
  samtools depth -a -r "$REGION" "$bam" | awk -v s="$sample" 'BEGIN{OFS="\t"} {print s,$2,$3}' > "${OUT}/${sample}_depth.tsv"
done
echo "dnd1 reads written for $(find "$OUT" -name "*_reads.tsv" | wc -l) samples"
