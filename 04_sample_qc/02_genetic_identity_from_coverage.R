# Infers which samples come from the same fish using genotype-like CpGs: sites
# that are fully methylated in most samples but read close to 50% or 0% in
# others, a pattern produced by heterozygous or homozygous SNPs that destroy
# the CpG. Pairwise concordance of these calls separates repeated samples of
# one fish from different fish, because all fish are full siblings and share
# only part of their genotype.
# Usage: Rscript 04_sample_qc/02_genetic_identity_from_coverage.R <cov_dir>
# Output: data/qc/genetic_identity_pairs.csv, data/qc/genetic_identity_groups.csv

suppressPackageStartupMessages({ library(data.table); library(igraph) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1 || !dir.exists(args[1])) stop("Usage: Rscript 02_genetic_identity_from_coverage.R <cov_dir>")

min_depth      <- 10    # reads per CpG for a call
min_present    <- 0.8   # fraction of samples a site must be called in
ref_min        <- 0.85  # methylation fraction called as intact CpG
het_range      <- c(0.3, 0.7)
hom_max        <- 0.1
match_cutoff   <- 0.9   # concordance above which two samples are the same fish

files <- list.files(args[1], pattern = "\\.cov\\.gz$", full.names = TRUE)
beta <- rbindlist(lapply(files, function(f) {
  d <- fread(f, header = FALSE, select = c(1, 2, 5, 6), col.names = c("chr", "pos", "m", "u"))
  d <- d[m + u >= min_depth]
  d[, .(site = paste(chr, pos, sep = ":"), beta = m / (m + u), sample = sub("_.*", "", basename(f)))]
}))
keep <- beta[, .N, by = site][N >= min_present * length(files), site]
wide <- dcast(beta[site %in% keep], site ~ sample, value.var = "beta")
mat <- as.matrix(wide[, -1]); rownames(mat) <- wide$site

geno <- matrix(NA_integer_, nrow(mat), ncol(mat), dimnames = dimnames(mat))
geno[mat >= ref_min] <- 0L
geno[mat >= het_range[1] & mat <= het_range[2]] <- 1L
geno[mat <= hom_max] <- 2L
n_obs <- rowSums(!is.na(mat))
n_alt <- rowSums(geno >= 1, na.rm = TRUE)
informative <- rowSums(!is.na(geno)) / n_obs > 0.9 &
  rowSums(geno == 0, na.rm = TRUE) >= 0.3 * n_obs & n_alt >= 4 & n_alt <= 0.7 * n_obs
geno <- geno[informative, ]
message("Genotype-like sites: ", nrow(geno))

# Concordance over sites where at least one of the two samples carries a variant call.
idx <- t(combn(ncol(geno), 2))
pairs <- rbindlist(lapply(seq_len(nrow(idx)), function(k) {
  a <- geno[, idx[k, 1]]; b <- geno[, idx[k, 2]]
  ok <- !is.na(a) & !is.na(b) & (a > 0 | b > 0)
  data.table(sample_a = colnames(geno)[idx[k, 1]], sample_b = colnames(geno)[idx[k, 2]],
             informative_sites = sum(ok), concordance = mean(a[ok] == b[ok]))
}))

g <- graph_from_data_frame(pairs[concordance >= match_cutoff, .(sample_a, sample_b)],
                           directed = FALSE, vertices = data.frame(name = colnames(geno)))
groups <- data.table(sample = names(components(g)$membership),
                     genetic_id = paste0("G", components(g)$membership))

dir.create(here::here("data", "qc"), showWarnings = FALSE, recursive = TRUE)
fwrite(pairs, here::here("data", "qc", "genetic_identity_pairs.csv"))
fwrite(groups, here::here("data", "qc", "genetic_identity_groups.csv"))
message("Genetic individuals: ", uniqueN(groups$genetic_id))
