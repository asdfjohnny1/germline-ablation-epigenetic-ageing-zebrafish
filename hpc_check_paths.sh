#!/bin/bash
# Reports whether each path in hpc_config.sh exists and, for any that does not,
# lists candidate files under INPUT_ROOT. Run from the repository root.

source hpc_config.sh
check() {
  local name=$1 path=$2 pattern=$3
  if [[ -e "$path" ]]; then
    echo "OK       ${name}: ${path}"
  else
    echo "MISSING  ${name}: ${path}"
    [[ -n "$pattern" ]] && find "$INPUT_ROOT" -maxdepth 6 -name "$pattern" 2>/dev/null | head -5 | sed 's/^/           candidate: /'
  fi
}
check INPUT_ROOT "$INPUT_ROOT" ""
check DATA_ROOT "$DATA_ROOT" ""
check COV_DIR "$COV_DIR" "*.bismark.cov.gz"
check ALIGN_DIR "$ALIGN_DIR" "*bismark*.sam"
check GENOME_FA "$GENOME_FA" "Danio_rerio.GRCz11*.fa"
check GENOME_FA_index "${GENOME_FA}.fai" "Danio_rerio.GRCz11*.fai"
check CPG_ISLAND_BED "$CPG_ISLAND_BED" "*CpGislands*.bed"
check SPLIT_FILE "$SPLIT_FILE" ""
check METADATA_FILE "$METADATA_FILE" ""
check GENETIC_ID_FILE "$GENETIC_ID_FILE" ""
echo
echo "Coverage files: $(ls "$COV_DIR"/*.cov.gz 2>/dev/null | wc -l)  Alignments: $(ls "$ALIGN_DIR"/*.sam "$ALIGN_DIR"/*.bam 2>/dev/null | wc -l)"
if module load gcc/11.1.0 R/4.5.1 2>/dev/null && command -v Rscript > /dev/null; then
  Rscript environment/check_r_packages.R
else
  echo "Rscript not available here; check the R packages with: Rscript environment/check_r_packages.R"
fi
for m in samtools bcftools R/4.5.1; do
  module -t avail "$m" 2>&1 | grep -qi "${m%%/*}" && echo "module ${m}: available" || echo "module ${m}: not found"
done
