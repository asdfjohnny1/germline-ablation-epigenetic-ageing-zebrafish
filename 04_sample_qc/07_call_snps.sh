#!/bin/bash
# Array job, one task per chromosome (1-25): joint SNP calling across all
# sorted BAMs with bcftools. Only biallelic transversions with QUAL >= 30 are
# kept, because bisulfite conversion makes C/T and G/A differences
# indistinguishable from unmethylated cytosines.
# Output: $INPUT_ROOT/snps/chr<N>.vcf.gz
# Submit with submit_genotyping.sh.

#SBATCH --job-name=call_snps
#SBATCH --partition=compute
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=2-00:00:00
#SBATCH -o log/%x-%A-%a.out
#SBATCH -e log/%x-%A-%a.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module load samtools
module load bcftools
[[ -f "${GENOME_FA}.fai" ]] || { echo "Missing ${GENOME_FA}.fai (samtools faidx)" >&2; exit 1; }

CHR=$((SLURM_ARRAY_TASK_ID + 1))
OUT="${INPUT_ROOT}/snps"
mkdir -p "$OUT"
vcf="${OUT}/chr${CHR}.vcf.gz"
[[ -f "$vcf" && -s "$vcf" ]] && { echo "Exists: $vcf"; exit 0; }

find "${INPUT_ROOT}/sorted_bams" -maxdepth 1 -name "*.bam" | sort > "${OUT}/bam_list_chr${CHR}.txt"
bcftools mpileup -f "$GENOME_FA" -r "$CHR" -b "${OUT}/bam_list_chr${CHR}.txt" \
    -q 20 -Q 20 -d 2000 -a FORMAT/AD,FORMAT/DP -Ou |
  bcftools call -mv -Ou |
  bcftools view -m2 -M2 -v snps -i 'QUAL>=30' -Ou |
  bcftools view -e '(REF="C" & ALT="T") | (REF="T" & ALT="C") | (REF="G" & ALT="A") | (REF="A" & ALT="G")' \
    -Oz -o "$vcf"
bcftools index "$vcf"
echo "Wrote $vcf"
