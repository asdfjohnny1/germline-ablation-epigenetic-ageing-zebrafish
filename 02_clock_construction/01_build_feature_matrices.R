# Builds one samples x features methylation matrix per dataset and feature set and lists them in matrix_index.csv.
#   Point:   single CpGs, one matrix per coverage setting
#   Tile:    CpG-island and RRBS-wide tiles, one matrix per width and coverage setting
#   Cluster: DBSCAN clusters of the single-CpG positions of each chromosome (minPts 5, 10 values of eps); the value of a
#            cluster is the mean methylation of its CpGs. CpGs outside any cluster are left out.
# The only dataset (scope) is Longitudinal_fin, all fin clips.
# Usage: Rscript 02_clock_construction/01_build_feature_matrices.R   (after: source hpc_config.sh)
# Output: DATA_ROOT/clock_fitting/feature_matrices/<name>.rds (x, strategy, setting, scope, and for clusters the CpGs
#   of each cluster) and matrix_index.csv

suppressPackageStartupMessages({ library(data.table); library(dbscan) })
env_path <- function(x) { v <- Sys.getenv(x); if (v == "") stop(x, " is not set; run from the repository root after: source hpc_config.sh"); v }
dir_annot <- env_path("ANNOT_DIR")
dir_out   <- file.path(env_path("DATA_ROOT"), "clock_fitting/feature_matrices")
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(dir_annot)) stop("Missing ", dir_annot, " (written by 01_annotation/making_annotation.R)")

cluster_eps <- c(50, 100, 500, 750, 1000, 1500, 2000, 3000, 5000, 22500)
min_pts     <- 5

# Reads an annotation matrix (coordinates followed by one column per sample)
# into a samples x features matrix with features named chr:start:end.
read_matrix <- function(path) {
  d <- fread(path)
  d[, chr := sub("^chr", "", chr)]
  coords <- c("chr", "start", "end", "strand")
  samples <- setdiff(names(d), coords)
  x <- t(as.matrix(d[, ..samples]))
  rownames(x) <- sub("_.*", "", samples)
  colnames(x) <- paste(d$chr, d$start, d$end, sep = ":")
  list(x = x, chr = d$chr, start = d$start)
}

# Stops if a feature is missing in more than 10% of the samples
save_matrix <- function(x, name, strategy, setting, scope, clusters = NULL) {
  sparse <- sum(colMeans(is.na(x)) > 0.1)
  if (sparse) stop(name, ": ", sparse, " of ", ncol(x), " features are missing in more than 10% of the samples")
  path <- file.path(dir_out, paste0(name, ".rds"))
  saveRDS(list(x = x, strategy = strategy, setting = setting, scope = scope, clusters = clusters), path, compress = "xz")
  data.table(matrix_file = path, scope = scope, strategy = strategy, setting = setting, n_features = ncol(x))
}

index <- list()

point_files <- list.files(file.path(dir_annot, "point_clock"), "\\.tsv$", recursive = TRUE, full.names = TRUE)
for (f in point_files) {
  scope <- basename(dirname(f))
  filt <- sub(".*_matrix_(.*)\\.tsv$", "\\1", basename(f))
  m <- read_matrix(f)
  index[[length(index) + 1]] <- save_matrix(m$x, paste0(scope, "_point_", filt), "Point", filt, scope)

  for (eps in cluster_eps) {
    cl <- integer(ncol(m$x)); next_id <- 0L
    for (ch in unique(m$chr)) {
      idx <- which(m$chr == ch)
      lab <- dbscan(matrix(as.numeric(m$start[idx])), eps = eps, minPts = min_pts)$cluster
      cl[idx] <- ifelse(lab > 0L, lab + next_id, 0L)
      next_id <- next_id + max(lab, 0L)
    }
    keep <- cl > 0
    groups <- split(which(keep), cl[keep])
    xc <- vapply(groups, function(j) rowMeans(m$x[, j, drop = FALSE], na.rm = TRUE), numeric(nrow(m$x)))
    xc[is.nan(xc)] <- NA
    rownames(xc) <- rownames(m$x)
    colnames(xc) <- vapply(groups, function(j) paste(m$chr[j[1]], min(m$start[j]), max(m$start[j]), sep = ":"), "")
    members <- data.table(feature = as.character(rep(colnames(xc), lengths(groups))),
                          cpg = as.character(colnames(m$x)[unlist(groups)]))
    index[[length(index) + 1]] <- save_matrix(xc, paste0(scope, "_cluster_eps", eps, "_", filt), "Cluster",
                                              paste0("eps", eps, "_", filt), scope, members)
  }
}

tile_files <- list.files(file.path(dir_annot, "tile_clock"), "\\.tsv$", recursive = TRUE, full.names = TRUE)
for (f in tile_files) {
  scope <- basename(dirname(f))
  layout <- if (grepl("whole_genome", f)) "wholegenome" else "cpgisland"
  width <- sub(".*Clock_([0-9]+)bp_.*", "\\1", basename(f))
  filt <- sub(".*_matrix_(.*)\\.tsv$", "\\1", basename(f))
  m <- read_matrix(f)
  index[[length(index) + 1]] <- save_matrix(m$x, paste0(scope, "_tile_", layout, "_", width, "bp_", filt), "Tile",
                                            paste0(layout, "_", width, "bp_", filt), scope)
}

index <- rbindlist(index)
fwrite(index, file.path(dir_out, "matrix_index.csv"))
message("Matrices: ", nrow(index))
