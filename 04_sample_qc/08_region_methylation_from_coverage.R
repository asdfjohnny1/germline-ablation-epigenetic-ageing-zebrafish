# Methylation of every clock-selected region in every sample, computed from
# coverage files with both strands of each CpG merged. Features of all clocks are
# merged into non-overlapping regions; region methylation is the read-weighted
# mean over CpGs covered by at least min_depth reads. Regions without such CpGs
# are left missing rather than imputed.
# Usage (from the repository root): Rscript 04_sample_qc/08_region_methylation_from_coverage.R <merged_cov_dir>
# Input: data/clock_outputs/clock_coefficients.csv.gz
# Output: data/methylation/region_methylation.csv.gz

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1 || !dir.exists(args[1])) stop("Usage: Rscript 04_sample_qc/08_region_methylation_from_coverage.R <merged_cov_dir>")
path_coef <- file.path("data", "clock_outputs", "clock_coefficients.csv.gz")
if (!file.exists(path_coef)) stop("Missing ", path_coef, " (written by 05_clock_performance/submit_benchmarking.sh)")

min_depth <- 5

feat <- setdiff(unique(fread(path_coef)$feature), "(Intercept)")
parts <- tstrsplit(sub("^chr", "", feat), ":")
regions <- reduce(GRanges(parts[[1]], IRanges(as.integer(parts[[2]]), as.integer(parts[[3]]))))
region_id <- paste(seqnames(regions), start(regions), end(regions), sep = ":")
message("Regions: ", length(regions))

files <- list.files(args[1], pattern = "\\.cov\\.gz$", full.names = TRUE)
if (!length(files)) stop("No .cov.gz files in ", args[1], " (written by 01_annotation/01_merge_strands.R)")
out <- rbindlist(lapply(files, function(f) {
  d <- fread(cmd = paste("gzip -dc", shQuote(f)), header = FALSE, col.names = c("chr", "start", "end", "pct", "m", "u"),
             colClasses = list(character = 1))
  d <- d[m + u >= min_depth]
  hits <- suppressWarnings(findOverlaps(GRanges(d$chr, IRanges(d$start, d$end)), regions))
  x <- data.table(region = region_id[subjectHits(hits)], m = d$m[queryHits(hits)], u = d$u[queryHits(hits)])
  x[, .(methylation = 100 * sum(m) / sum(m + u), n_cpgs = .N, reads = sum(m + u)), by = region][
    , sample := sub("_.*", "", basename(f))]
}))

dir.create(file.path("data", "methylation"), showWarnings = FALSE, recursive = TRUE)
fwrite(out, file.path("data", "methylation", "region_methylation.csv.gz"))
message("Rows: ", nrow(out), "; samples: ", uniqueN(out$sample))
