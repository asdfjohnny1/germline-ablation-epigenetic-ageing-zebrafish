# Writes task_list.csv for 02_fit_clock.R from matrix_index.csv, one row per
# feature matrix x R-squared threshold x regression family x age transform.
# Usage: Rscript 02_clock_construction/01b_write_task_list.R (after: source hpc_config.sh)
# Output: DATA_ROOT/clock_fitting/feature_matrices/task_list.csv

suppressPackageStartupMessages(library(data.table))
env_path <- function(x) { v <- Sys.getenv(x); if (v == "") stop(x, " is not set; run from the repository root after: source hpc_config.sh"); v }
dir_out <- file.path(env_path("DATA_ROOT"), "clock_fitting/feature_matrices")
index_file <- file.path(dir_out, "matrix_index.csv")
if (!file.exists(index_file)) stop("Missing ", index_file, " (written by 01_build_feature_matrices.R)")

r2_thresholds  <- c("nofilter", "0.05", "0.1", "0.2", "0.3")
families       <- c("lasso", "elastic_net")
age_transforms <- c("none", "log", "horvath_3", "horvath_6", "horvath_12")

index <- fread(index_file)
tasks <- CJ(matrix_file = index$matrix_file, r2_threshold = r2_thresholds, family = families, age_transform = age_transforms)
fwrite(tasks, file.path(dir_out, "task_list.csv"))
message("Matrices: ", nrow(index), "; fitting tasks: ", nrow(tasks))
