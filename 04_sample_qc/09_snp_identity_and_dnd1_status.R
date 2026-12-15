# Confirms sample identity with SNP genotypes and assigns dnd1 status.
#   1. Pairwise identity by state (IBS) between samples over transversion SNPs
#      (07_call_snps.sh), compared with the inferred individuals from
#      02_genetic_identity_from_coverage.R.
#   2. Genotypes of every inferred individual at SNPs within 1 Mb of dnd1,
#      split by the dnd1 fragment call from 06_dnd1_genotype.R.
#   3. dnd1 status per sample: fragment absent = dnd1 -/- (GLF), present = GLC.
# Usage: Rscript 04_sample_qc/09_snp_identity_and_dnd1_status.R <snp_dir>
# Output: data/qc/snp_identity_pairs.csv, data/qc/dnd1_linked_snps.csv,
#         data/qc/dnd1_status.csv

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1 || !dir.exists(args[1])) stop("Usage: Rscript 09_snp_identity_and_dnd1_status.R <snp_dir>")
path_gid  <- here::here("data", "qc", "genetic_identity_groups.csv")
path_dnd1 <- here::here("data", "qc", "dnd1_genotypes.csv")
for (p in c(path_gid, path_dnd1)) if (!file.exists(p)) stop("Missing ", p)

min_depth   <- 6      # reads per genotype call
min_called  <- 0.5    # fraction of samples a SNP must be called in
min_shared  <- 100    # SNPs two samples must share for a comparison
dnd1_pos    <- 7402300
linked_bp   <- 1e6

read_vcf <- function(f, depth) {
  hdr <- strsplit(system(paste("gzip -dc", shQuote(f), "| grep -m1 '^#CHROM'"), intern = TRUE), "\t")[[1]]
  v <- fread(cmd = paste("gzip -dc", shQuote(f), "| grep -v '^#'"), header = FALSE, sep = "\t")
  fmt <- as.matrix(v[, 10:ncol(v)])
  gt <- sub(":.*", "", fmt)
  dp <- matrix(as.integer(vapply(strsplit(fmt, ":"), `[`, "", 3)), nrow(fmt))
  g <- matrix(NA_integer_, nrow(fmt), ncol(fmt),
              dimnames = list(paste(v$V1, v$V2, sep = ":"), sub("\\.bam$", "", basename(hdr[-(1:9)]))))
  g[gt == "0/0"] <- 0L; g[gt %in% c("0/1", "1/0")] <- 1L; g[gt == "1/1"] <- 2L
  g[is.na(dp) | dp < depth] <- NA
  g
}

# ---- 1. Identity --------------------------------------------------------------
files <- list.files(args[1], "^chr[0-9]+\\.vcf\\.gz$", full.names = TRUE)
G <- do.call(rbind, lapply(files, read_vcf, depth = min_depth))
het <- rowSums(G == 1, na.rm = TRUE) / rowSums(!is.na(G))
alt <- rowSums(G >= 1, na.rm = TRUE); ref <- rowSums(G <= 1, na.rm = TRUE)
G <- G[rowMeans(!is.na(G)) >= min_called & het < 0.8 & alt >= 2 & ref >= 2, ]
message("SNPs used for identity: ", nrow(G))

gid <- fread(path_gid); grp <- setNames(gid$genetic_id, gid$sample)
idx <- t(combn(ncol(G), 2))
pairs <- rbindlist(lapply(seq_len(nrow(idx)), function(k) {
  a <- G[, idx[k, 1]]; b <- G[, idx[k, 2]]; ok <- !is.na(a) & !is.na(b)
  data.table(sample_a = colnames(G)[idx[k, 1]], sample_b = colnames(G)[idx[k, 2]], shared_snps = sum(ok),
             ibs = mean(a[ok] == b[ok]), opposite_homozygous = mean(abs(a[ok] - b[ok]) == 2))
}))[shared_snps >= min_shared]
pairs[, same_inferred_individual := grp[sample_a] == grp[sample_b]]
fwrite(pairs, here::here("data", "qc", "snp_identity_pairs.csv"))
print(pairs[, .(pairs = .N, min_ibs = min(ibs), median_ibs = median(ibs), max_ibs = max(ibs),
                median_opposite_homozygous = median(opposite_homozygous)), by = same_inferred_individual])

# ---- 2. SNPs linked to dnd1 ---------------------------------------------------
g14 <- read_vcf(file.path(args[1], "chr14.vcf.gz"), depth = 4)
pos <- as.numeric(sub(".*:", "", rownames(g14)))
g14 <- g14[abs(pos - dnd1_pos) <= linked_bp, , drop = FALSE]

dnd1 <- fread(path_dnd1)[fragment_call %in% c("absent", "present") & !is.na(genetic_id) & genetic_id != ""]
ind_call <- dnd1[, .(fragment_call = fragment_call[1]), by = genetic_id]
mode_call <- function(r) { r <- r[!is.na(r)]; if (length(r)) as.integer(names(which.max(table(r)))) else NA_integer_ }
ind_geno <- sapply(split(dnd1$sample, dnd1$genetic_id), function(ss) {
  ss <- intersect(ss, colnames(g14)); apply(g14[, ss, drop = FALSE], 1, mode_call)
})
absent  <- ind_call[fragment_call == "absent", genetic_id]
present <- ind_call[fragment_call == "present", genetic_id]
linked <- rbindlist(lapply(rownames(ind_geno), function(snp) {
  a <- ind_geno[snp, absent]; p <- ind_geno[snp, present]
  data.table(snp = snp, distance_kb = round((as.numeric(sub(".*:", "", snp)) - dnd1_pos) / 1000),
             absent_n = sum(!is.na(a)), absent_00 = sum(a == 0, na.rm = TRUE), absent_01 = sum(a == 1, na.rm = TRUE),
             absent_11 = sum(a == 2, na.rm = TRUE), present_n = sum(!is.na(p)), present_00 = sum(p == 0, na.rm = TRUE),
             present_01 = sum(p == 1, na.rm = TRUE), present_11 = sum(p == 2, na.rm = TRUE))
}))[absent_n >= 8 & present_n >= 15][order(abs(distance_kb))]
linked[, informative := pmin(present_00 + present_01, present_11 + present_01) > 0 &
         (absent_00 == absent_n | absent_11 == absent_n)]
fwrite(linked, here::here("data", "qc", "dnd1_linked_snps.csv"))
print(head(linked[informative == TRUE], 10))

# ---- 3. dnd1 status per sample ------------------------------------------------
status <- dnd1[, .(sample, genetic_id, recorded_treatment = fifelse(Treatment == "WT", "GLC", "GLF"), Age,
                   fragment_depth = round(fragment_depth, 1), fragment_call,
                   dnd1_status = fifelse(fragment_call == "absent", "GLF", "GLC"))]
fwrite(status, here::here("data", "qc", "dnd1_status.csv"))
print(status[, .N, by = .(dnd1_status, recorded_treatment)])
