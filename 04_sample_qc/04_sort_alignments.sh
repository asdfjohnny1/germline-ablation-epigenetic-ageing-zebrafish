#!/bin/bash
# Array job: converts one Bismark SAM/BAM per task into a coordinate-sorted,
# indexed BAM named <sample>.bam in $INPUT_ROOT/sorted_bams.
# Submit with submit_genotyping.sh, which sets the array size.

#SBATCH --job-name=sort_alignments
#SBATCH --partition=compute
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --time=12:00:00
#SBATCH -o log/%x-%A-%a.out
#SBATCH -e log/%x-%A-%a.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module load samtools

OUT="${INPUT_ROOT}/sorted_bams"
mkdir -p "$OUT"
mapfile -t FILES < <(find "$ALIGN_DIR" -maxdepth 1 \( -name "*.sam" -o -name "*.bam" \) | sort)
f="${FILES[$SLURM_ARRAY_TASK_ID]}"
sample=$(basename "$f" | grep -o 'ZD[0-9]*[a-z]' | head -1)
bam="${OUT}/${sample}.bam"
if [[ -f "$bam" && -s "$bam" && -f "${bam}.bai" ]]; then echo "Exists: $bam"; exit 0; fi
samtools sort -@ 4 -m 2G -T "${OUT}/${sample}.tmp" -o "$bam" "$f"
samtools index "$bam"
echo "Wrote $bam"
