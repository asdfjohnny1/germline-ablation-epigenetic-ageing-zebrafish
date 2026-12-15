# Fits clock configurations (dataset x feature matrix x R-squared filter x penalty x age transform) on the training
# fish of SPLIT_FILE and predicts the testing fish. Every sample of one genetic individual is in the same set and fold.
# Usage: Rscript 02_clock_construction/02_fit_clock.R <task_list.csv> <first row> [<last row>]   (rows from 0;
#   after: source hpc_config.sh). Rows that share a matrix read it once. Fits newer than their matrix and the split are skipped.
# Output: DATA_ROOT/clock_fitting/fits/<task_id>.rds with summary, predictions (training out-of-fold, testing),
#   coefficients, intercept and folds. A configuration without a clock has only summary and folds.

source(file.path("02_clock_construction", "fit_functions.R"))
env_path <- function(x) { v <- Sys.getenv(x); if (v == "") stop(x, " is not set; run from the repository root after: source hpc_config.sh"); v }

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3) stop("Usage: Rscript 02_clock_construction/02_fit_clock.R <task_list.csv> <first row> [<last row>]")
meta_file  <- env_path("METADATA_FILE")
split_file <- env_path("SPLIT_FILE")
out_dir    <- file.path(env_path("DATA_ROOT"), "clock_fitting", "fits")
for (p in c(args[1], meta_file)) if (!file.exists(p)) stop("Missing input: ", p)
if (!file.exists(split_file)) stop("Missing ", split_file, " (written by 02_clock_construction/00_make_split.R)")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tasks <- fread(args[1], colClasses = list(character = "r2_threshold"))
rows <- seq(as.integer(args[2]), as.integer(args[length(args)])) + 1L
rows <- rows[rows <= nrow(tasks)]
split <- fread(split_file)

fit_one <- function(task) {
  task_id <- paste(sub("\\.rds$", "", basename(task$matrix_file)), task$r2_threshold, task$family, task$age_transform, sep = "__")
  out_file <- file.path(out_dir, paste0(task_id, ".rds"))
  if (file.exists(out_file) && file.size(out_file) > 0 &&
      file.mtime(out_file) > max(file.mtime(c(task$matrix_file, split_file))) &&
      !is.null(tryCatch(readRDS(out_file)$summary, error = function(e) NULL))) {
    message("Exists: ", out_file); return(invisible())
  }
  if (!identical(task$matrix_file, cache$file)) {
    cache$file <- task$matrix_file
    cache$mat <- readRDS(task$matrix_file)
    cache$info <- sample_info(meta_file, cache$mat$scope, rownames(cache$mat$x), split)
    message("Matrix ", basename(task$matrix_file), ": ", nrow(cache$info), " of ", nrow(cache$mat$x), " samples have metadata")
  }
  mat <- cache$mat; info <- cache$info
  fit <- fit_clock(mat$x[info$sample, , drop = FALSE], info, task$family, task$r2_threshold, task$age_transform)
  fit$summary <- cbind(data.table(task_id = task_id, scope = mat$scope, strategy = mat$strategy, setting = mat$setting,
                                  r2_threshold = task$r2_threshold, family = task$family, age_transform = task$age_transform),
                       fit$summary)
  saveRDS(fit, out_file, compress = "xz")
  message("Saved ", task_id, " (", fit$summary$status, ")")
}

cache <- new.env()
failed <- 0L
for (i in rows) {
  res <- tryCatch(fit_one(tasks[i]), error = function(e) e)
  if (inherits(res, "error")) { failed <- failed + 1L; message("Row ", i - 1L, " failed: ", conditionMessage(res)) }
}
if (failed) stop(failed, " of ", length(rows), " rows failed")
