# Refits the selected clock in one of the repeats of data/fish_resplits.csv, with the same configuration and fitting
# steps as stage 02, and predicts and scores the testing fish of that repeat.
# Usage: Rscript 05_clock_performance/04_resplit_selected_clocks.R <task index, from 0>   (after: source hpc_config.sh)
#   Task i is repeat i + 1.
# Output: DATA_ROOT/clock_fitting/resplits/scores/<repeat>.csv (one row) and predictions/<repeat>.csv (testing samples)

source(file.path("05_clock_performance", "00_helpers.R"))
source(file.path("02_clock_construction", "fit_functions.R"))
env_path <- function(x) { v <- Sys.getenv(x); if (v == "") stop(x, " is not set; run from the repository root after: source hpc_config.sh"); v }

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 05_clock_performance/04_resplit_selected_clocks.R <task index>")
resplit_file <- file.path(dirname(env_path("SPLIT_FILE")), "fish_resplits.csv")
if (!file.exists(resplit_file)) stop("Missing ", resplit_file, " (written by 02_clock_construction/00_make_split.R)")
resplits <- fread(resplit_file)
n_resplits <- max(resplits$resplit)
i <- as.integer(args[1])
ds <- scope_levels
r <- i + 1
if (is.na(r) || r < 1 || r > n_resplits) stop("Task index must be 0 to ", n_resplits - 1)

res_dir <- file.path(env_path("DATA_ROOT"), "clock_fitting", "resplits")
for (d in c("scores", "predictions")) dir.create(file.path(res_dir, d), recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(res_dir, "scores", paste0(r, ".csv"))
pred_file <- file.path(res_dir, "predictions", paste0(r, ".csv"))
selected_file <- benchmark_path("selected_clocks.csv", "05_clock_performance/02_select_clocks.R")
# A refit is kept only if it is newer than the selected clocks and the repeats
if (file.exists(out_file) && file.size(out_file) > 0 &&
    file.mtime(out_file) > max(file.mtime(c(selected_file, resplit_file)))) {
  message("Exists: ", out_file); quit(status = 0)
}

cfg <- fread(selected_file,
             colClasses = list(character = c("r2_threshold", "coverage")))[scope == ds]
mat <- readRDS(file.path(env_path("DATA_ROOT"), "clock_fitting", "feature_matrices", paste0(sub("__.*", "", cfg$task_id), ".rds")))
info <- sample_info(env_path("METADATA_FILE"), mat$scope, rownames(mat$x), resplits[resplit == r])
fit <- fit_clock(mat$x[info$sample, , drop = FALSE], info, cfg$family, cfg$r2_threshold, cfg$age_transform)
keep <- intersect(c("status", "reason", "n_filtered", "n_selected", "lambda_min", "training_medae", "training_r",
                    "testing_medae", "testing_r", "n_training_samples", "n_testing_samples"), names(fit$summary))
# The score file is written last, so its presence marks a finished repeat
if (fit$summary$status == "clock") fwrite(cbind(resplit = r, fit$predictions[set == "testing"]), pred_file) else unlink(pred_file)
fwrite(cbind(data.table(scope = ds, task_id = cfg$task_id, resplit = r), fit$summary[, ..keep]), out_file)
message("Saved ", out_file, " (", fit$summary$status, ")")
