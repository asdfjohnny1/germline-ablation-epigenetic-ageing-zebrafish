# Builds Point and Tile (CpG-island and RRBS-wide) methylation matrices from coverage files with both strands of each CpG
# merged, at minimum coverages of 5, 10 and 20 reads, keeping CpGs present in at least 90% of samples. Each subfolder of
# MERGED_COV_DIR is one scope (here Longitudinal_fin, all fin clips) and is processed separately. With MAX_MEAN_COVERAGE set,
# CpGs whose mean coverage over the samples of the scope is above it are also removed.
# Usage: Rscript 01_annotation/making_annotation.R (after: source hpc_config.sh)
# Output: ANNOT_DIR/{point_clock,tile_clock/*}/<scope>/*.tsv

env_path <- function(x) { v <- Sys.getenv(x); if (v == "") stop(x, " is not set; run from the repository root after: source hpc_config.sh"); v }

bioc_packages <- c(
  "methylKit",
  "BSgenome.Drerio.UCSC.danRer11",
  "GenomicRanges",
  "IRanges"
)

for (pkg in bioc_packages) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}


cran_packages <- c(
  "data.table", "dplyr", "readr"
)

invisible(lapply(cran_packages, function(pkg) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}))


# --- Configuration ----

output_dir <- env_path("ANNOT_DIR")
base_dir <- env_path("MERGED_COV_DIR")
cpg_island_bed <- env_path("CPG_ISLAND_BED")
if (!dir.exists(base_dir)) stop("Missing ", base_dir, " (written by 01_annotation/01_merge_strands.R)")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

tile_sizes <- c(50, 100, 500, 1000, 2000, 5000, 25000)
filter_thresholds <- list("min5" = 5, "min10" = 10, "min20" = 20)
max_mean_coverage <- suppressWarnings(as.numeric(Sys.getenv("MAX_MEAN_COVERAGE")))

# --- Load CpG islands as GRanges ----
load_cpg_islands <- function(bed_file) {
  df <- readr::read_tsv(bed_file, col_names = c("chr", "start", "end"))
  df$start <- df$start + 1  # BED format is 0-based
  GRanges(seqnames = df$chr, ranges = IRanges(start = df$start, end = df$end))
}
cpg_islands <- load_cpg_islands(cpg_island_bed)

# --- Per-scope processing ----
process_cov_folder <- function(folder_path, output_base) {
  message("Processing folder: ", folder_path)

  cov_files <- list.files(folder_path, pattern = "\\.cov\\.gz$", full.names = TRUE)
  if (length(cov_files) == 0) {
    message("No .cov.gz files found in ", folder_path)
    return(NULL)
  }

  sample_ids <- sub("\\.sorted.*", "", basename(cov_files))
  treatment_vector <- rep(0, length(cov_files))

  meth_raw_list <- lapply(seq_along(cov_files), function(i) {
    methRead(
      location = cov_files[i],
      sample.id = sample_ids[i],
      assembly = "danRer11",
      treatment = treatment_vector[i],
      context = "CpG",
      pipeline = "bismarkCoverage",
      header = FALSE,
      mincov = 5
    )
  })
  meth_raw <- new("methylRawList", meth_raw_list, treatment = treatment_vector)

  n_samples <- length(sample_ids)
  min_samples <- as.integer(ceiling(n_samples * 0.9))

  coverage_filters <- list()

  for (label in names(filter_thresholds)) {
    # unite applies min.per.group within each treatment group, so all samples are given the same treatment
    filtered_raw <- new("methylRawList", lapply(meth_raw, function(x) {
      filterByCoverage(x, lo.count = filter_thresholds[[label]])
    }), treatment = treatment_vector)
    # Strands are merged before this step, so each CpG is already one position
    united <- methylKit::unite(filtered_raw, destrand = FALSE, min.per.group = min_samples)
    n_present <- rowSums(!is.na(as.matrix(getData(united)[, united@coverage.index])))
    if (any(n_present < min_samples)) {
      stop(basename(folder_path), " ", label, ": ", sum(n_present < min_samples), " CpGs are in fewer than ", min_samples, " samples")
    }
    message(basename(folder_path), " ", label, ": ", length(n_present), " CpGs present in at least ", min_samples, " of ", n_samples, " samples")
    if (!is.na(max_mean_coverage)) {
      cov_cols <- grep("^coverage[0-9]+$", names(getData(united)), value = TRUE)
      mean_cov <- rowMeans(as.matrix(getData(united)[, cov_cols]), na.rm = TRUE)
      united <- methylKit::select(united, which(mean_cov <= max_mean_coverage))
      message(label, ": ", sum(mean_cov > max_mean_coverage), " CpGs above a mean coverage of ", max_mean_coverage, " removed")
    }
    coverage_filters[[label]] <- united
  }

  organ_name <- basename(folder_path)

  point_dir       <- file.path(output_base, "point_clock", organ_name)
  cpg_tile_dir    <- file.path(output_base, "tile_clock/cpg_island_tile_clock", organ_name)
  genome_tile_dir <- file.path(output_base, "tile_clock/whole_genome_tile_clock", organ_name)

  dir.create(point_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cpg_tile_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(genome_tile_dir, recursive = TRUE, showWarnings = FALSE)

  # --- Point Clock ---
  lapply(names(coverage_filters), function(label) {
    meth_obj <- coverage_filters[[label]]
    df <- getData(meth_obj)

    coords <- df %>% dplyr::select(chr, start, end, strand)
    sample_ids <- meth_obj@sample.ids

    perc_meth_mat <- matrix(NA_real_, nrow = nrow(df), ncol = length(sample_ids),
                            dimnames = list(NULL, sample_ids))

    for (i in seq_along(sample_ids)) {
      coverage_col <- paste0("coverage", i)
      numCs_col <- paste0("numCs", i)
      perc_meth_mat[, i] <- ifelse(df[[coverage_col]] > 0,
                                   (df[[numCs_col]] / df[[coverage_col]]) * 100,
                                   NA_real_)
    }

    final_df <- cbind(coords, as.data.frame(perc_meth_mat))
    out_file <- file.path(point_dir, paste0("pointClock_methylation_matrix_", label, ".tsv"))

    write.table(final_df, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE)
    message("Wrote point clock matrix: ", out_file)

    gc()
  })

  # --- CpG Island Tile Clock ---
  for (tile_width in tile_sizes) {
    message("Tiling CpG islands: ", tile_width, " bp")
    tiled_islands <- unlist(slidingWindows(cpg_islands, width = tile_width, step = tile_width))

    for (label in names(coverage_filters)) {
      meth_obj <- coverage_filters[[label]]
      meth_obj$chr <- paste0("chr", meth_obj$chr)  # chromosome names as in the CpG island file

      regional <- regionCounts(meth_obj, tiled_islands)
      df <- getData(regional)

      coords <- df %>% dplyr::select(chr, start, end, strand)
      sample_ids <- regional@sample.ids

      perc_meth_mat <- matrix(NA_real_, nrow = nrow(df), ncol = length(sample_ids),
                              dimnames = list(NULL, sample_ids))

      for (i in seq_along(sample_ids)) {
        coverage_col <- paste0("coverage", i)
        numCs_col <- paste0("numCs", i)
        perc_meth_mat[, i] <- ifelse(df[[coverage_col]] > 0,
                                     (df[[numCs_col]] / df[[coverage_col]]) * 100,
                                     NA_real_)
      }

      final_df <- cbind(coords, as.data.frame(perc_meth_mat))
      out_file <- file.path(cpg_tile_dir,
                            paste0("tileClock_", tile_width, "bp_methylation_matrix_", label, ".tsv"))

      write.table(final_df, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE)
      message("Wrote CpG island tile clock matrix: ", out_file)

      gc()
    }
  }

  # --- RRBS-wide Tile Clock ---
  # Chromosome lengths of the 25 chromosomes; other sequences are left out
  chrom_lengths <- seqlengths(BSgenome.Drerio.UCSC.danRer11)[1:25]

  for (tile_width in tile_sizes) {
    message("Tiling whole genome: ", tile_width, " bp")

    # Tiles span the 25 chromosomes. Output files keep the name whole_genome_tile_clock.
    genome_tiles <- tileGenome(chrom_lengths,
                               tilewidth = tile_width,
                               cut.last.tile.in.chrom = TRUE)

    for (label in names(coverage_filters)) {
      meth_obj <- coverage_filters[[label]]
      meth_obj$chr <- paste0("chr", meth_obj$chr)  # chromosome names as in danRer11

      regional <- regionCounts(meth_obj, genome_tiles)
      df <- getData(regional)

      coords <- df %>% dplyr::select(chr, start, end, strand)
      sample_ids <- regional@sample.ids

      perc_meth_mat <- matrix(NA_real_, nrow = nrow(df), ncol = length(sample_ids),
                              dimnames = list(NULL, sample_ids))

      for (i in seq_along(sample_ids)) {
        coverage_col <- paste0("coverage", i)
        numCs_col <- paste0("numCs", i)
        perc_meth_mat[, i] <- ifelse(df[[coverage_col]] > 0,
                                     (df[[numCs_col]] / df[[coverage_col]]) * 100,
                                     NA_real_)
      }

      final_df <- cbind(coords, as.data.frame(perc_meth_mat))
      out_file <- file.path(genome_tile_dir,
                            paste0("wholeGenomeTileClock_", tile_width, "bp_methylation_matrix_", label, ".tsv"))

      write.table(final_df, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE)
      message("Wrote whole genome tile clock matrix: ", out_file)

      gc()
    }
  }
}

# --- Process every scope folder ----
scope_dirs <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)
if (length(scope_dirs) == 0) stop("No scope subfolders in ", base_dir)
for (folder in scope_dirs) process_cov_folder(folder, output_dir)
