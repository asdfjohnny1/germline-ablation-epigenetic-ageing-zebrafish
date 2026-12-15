# Per-sample technical summaries from Bismark coverage files: CpGs covered,
# depth and global CpG methylation. Coverage files are not stored in this
# repository; pass their directory as the first argument.
# Usage: Rscript 04_sample_qc/01_sample_qc_from_coverage.R <cov_dir>

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1 || !dir.exists(args[1])) stop("Usage: Rscript 01_sample_qc_from_coverage.R <cov_dir>")
files <- list.files(args[1], pattern = "\\.cov\\.gz$", full.names = TRUE)
if (length(files) == 0) stop("No .cov.gz files in ", args[1])

qc <- rbindlist(lapply(files, function(f) {
  d <- fread(f, header = FALSE, col.names = c("chr", "start", "end", "pct", "meth", "unmeth"))
  d[, depth := meth + unmeth]
  d5 <- d[depth >= 5]
  data.table(
    sample = sub("_.*", "", basename(f)),
    cpgs_total = nrow(d), cpgs_5x = nrow(d5),
    median_depth_5x = median(d5$depth), mean_depth_5x = mean(d5$depth),
    global_meth_5x = 100 * sum(d5$meth) / sum(d5$depth),
    frac_unmeth_5x = mean(d5$pct < 10), frac_meth_5x = mean(d5$pct > 90)
  )
}))
out <- here::here("data", "qc", "sample_coverage_qc.csv")
fwrite(qc, out)
message("Wrote ", out)
