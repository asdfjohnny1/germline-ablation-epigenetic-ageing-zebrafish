# Checks, for every fitted clock object (*_clock_modelled.rds), whether any
# fish in the held-out validation set also contributed to the training data of
# the model whose CpGs and coefficients are reported. Needs the step-6 model
# objects, which are kept on the HPC.
# Usage: Rscript 03_check_validation_split.R <directory with *_clock_modelled.rds> <output.csv>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 03_check_validation_split.R <rds_dir> <output.csv>")
rds_dir <- args[1]; out_csv <- args[2]
if (!dir.exists(rds_dir)) stop("Directory not found: ", rds_dir)

files <- list.files(rds_dir, pattern = "_clock_modelled\\.rds$", recursive = TRUE, full.names = TRUE)
if (length(files) == 0) stop("No *_clock_modelled.rds files under ", rds_dir)

fish_of <- function(meta) unique(as.character(meta$individual_fish_ID))

check_one <- function(f) {
  x <- readRDS(f)
  val   <- x$final_validation_metadata
  bm    <- x$best_metrics$best_model
  train <- if (!is.null(bm)) bm$metadata_train else NULL
  refit <- rbind(x$metadata_train.final, x$metadata_test.final)
  val_fish <- if (!is.null(val)) fish_of(val) else character(0)
  data.frame(
    file = basename(f),
    n_validation_fish = length(val_fish),
    validation_fish_in_best_model_training = length(intersect(val_fish, fish_of(train))),
    validation_fish_in_refit_data = length(intersect(val_fish, fish_of(refit))),
    validation_samples_in_best_model_training = if (is.null(train) || is.null(val)) NA else
      sum(val$Sanger_new_ID %in% train$Sanger_new_ID),
    best_score_recorded = if (is.null(x$best_metrics$best_score)) NA else x$best_metrics$best_score,
    best_model_score = if (is.null(bm)) NA else bm$score,
    n_outer_validation_records = length(x$all_outer_validation_metrics)
  )
}

res <- do.call(rbind, lapply(files, function(f) tryCatch(check_one(f), error = function(e)
  data.frame(file = basename(f), n_validation_fish = NA, validation_fish_in_best_model_training = NA,
             validation_fish_in_refit_data = NA, validation_samples_in_best_model_training = NA,
             best_score_recorded = NA, best_model_score = NA, n_outer_validation_records = NA))))

write.csv(res, out_csv, row.names = FALSE)
cat("Models checked:", nrow(res), "\n")
cat("Models with validation fish in best-model training data:",
    sum(res$validation_fish_in_best_model_training > 0, na.rm = TRUE), "\n")
cat("Models with validation fish in refit data:",
    sum(res$validation_fish_in_refit_data > 0, na.rm = TRUE), "\n")
cat("Models whose recorded best_score is still -Inf:",
    sum(is.infinite(res$best_score_recorded) & res$best_score_recorded < 0, na.rm = TRUE), "\n")
