# Merges the two strands of each CpG in Bismark coverage files. Reads on the C of the top strand (position p) and on the
# C of the bottom strand (position p + 1) are added up and reported at p. CpG positions come from the genome FASTA.
# Usage: Rscript 01_annotation/01_merge_strands.R <input folder> <output folder>   (after: source hpc_config.sh)
# Input: <input folder>/**/*.cov.gz and GENOME_FASTA
# Output: the same files and subfolders under <output folder> in Bismark coverage format (chr, start, end = start, percent,
#   methylated, unmethylated), and merge_summary.csv with the positions merged per file. Copies in other subfolders are links.
# Chromosome names are written in Ensembl style (1 to 25, MT, KN149861.1), whether the input uses UCSC or Ensembl names.

suppressPackageStartupMessages({ library(data.table); library(Biostrings); library(parallel) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 01_annotation/01_merge_strands.R <input folder> <output folder>")
in_dir <- normalizePath(args[1], mustWork = FALSE); out_dir <- args[2]
fasta <- Sys.getenv("GENOME_FASTA")
if (!dir.exists(in_dir)) stop("Missing input folder ", in_dir)
if (fasta == "" || !file.exists(fasta)) stop("Missing genome FASTA '", fasta, "' (GENOME_FASTA in hpc_config.sh)")
files <- list.files(in_dir, "\\.cov\\.gz$", recursive = TRUE)
if (!length(files)) stop("No .cov.gz files in ", in_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)

# UCSC danRer11 names (chr1, chrM, chrUn_KN149861v1) to Ensembl GRCz11 names (1, MT, KN149861.1)
ensembl_chr <- function(x) {
  x <- sub("^chr", "", x)
  x[x == "M"] <- "MT"
  sub("^[0-9A-Za-z]+_([A-Z]+[0-9]+)v([0-9]+)(_random|_alt)?$", "\\1.\\2", x)
}

# Top-strand C of every CpG
genome <- readDNAStringSet(fasta)
names(genome) <- ensembl_chr(sub("[[:space:]].*$", "", names(genome)))
cpg <- rbindlist(lapply(names(genome), function(ch) data.table(chr = ch, start = start(matchPattern("CG", genome[[ch]])))))
rm(genome); invisible(gc())
setkey(cpg, chr, start)
message("CpGs in the genome: ", nrow(cpg))

merge_file <- function(rel) {
  out <- file.path(out_dir, rel)
  d <- fread(cmd = paste("gzip -dc", shQuote(file.path(in_dir, rel))), header = FALSE, select = c(1, 2, 5, 6),
             col.names = c("chr", "pos", "c", "u"), colClasses = list(character = 1))
  d[, chr := ensembl_chr(chr)]
  top <- cpg[d, on = .(chr, start = pos), nomatch = NULL, .(chr, start, c, u)]
  bottom <- cpg[d[, .(chr, pos = pos - 1L, c, u)], on = .(chr, start = pos), nomatch = NULL, .(chr, start, c, u)]
  m <- rbind(top, bottom)[, .(c = sum(c), u = sum(u)), by = .(chr, start)]
  setorder(m, chr, start)
  m[, `:=`(end = start, pct = 100 * c / (c + u))]
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  fwrite(m[, .(chr, start, end, pct, c, u)], out, sep = "\t", col.names = FALSE, compress = "gzip")
  data.table(file = rel, positions = nrow(d), top_strand = nrow(top), bottom_strand = nrow(bottom),
             not_cpg = nrow(d) - nrow(top) - nrow(bottom), merged_cpgs = nrow(m))
}

# Each sample is merged once; copies of the same file in other subfolders become links
first <- files[!duplicated(basename(files))]
todo <- first[!(file.exists(file.path(out_dir, first)) & file.size(file.path(out_dir, first)) > 0)]
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
res <- mclapply(todo, function(f) tryCatch(merge_file(f), error = function(e) e), mc.cores = cores)
failed <- vapply(res, inherits, logical(1), "error")
if (any(failed)) stop("Merging failed for ", paste(todo[failed], collapse = ", "), ": ", conditionMessage(res[[which(failed)[1]]]))
for (rel in setdiff(files, first)) {
  out <- file.path(out_dir, rel)
  if (file.exists(out)) next
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  file.symlink(file.path(out_dir, first[match(basename(rel), basename(first))]), out)
}
if (length(res)) {
  summary_file <- file.path(out_dir, "merge_summary.csv")
  old <- if (file.exists(summary_file)) fread(summary_file) else NULL
  summ <- unique(rbind(old, rbindlist(res)), by = "file", fromLast = TRUE)
  fwrite(summ, summary_file)
  message("Merged ", length(res), " files; median share of positions on the bottom strand ",
          round(median(summ$bottom_strand / summ$positions), 3), "; positions not at a CpG ", sum(summ$not_cpg))
}
message("Done: ", length(files), " files in ", out_dir)
