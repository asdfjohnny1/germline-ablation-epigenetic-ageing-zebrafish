# Collates the clock fits of 02_clock_construction/02_fit_clock.R into the tables read by stage 05.
# Usage: Rscript 03_combine_results/01_collate_cv_fits.R   (after: source hpc_config.sh)
# Output (DATA_ROOT/clock_fitting/collated):
#   clock_summary.csv           one row per configuration, with "clock" or "no clock" and the training and testing scores
#   clock_predictions.csv.gz    predicted age of every sample by every clock (training out-of-fold, testing)
#   clock_coefficients.csv.gz   intercept and selected features with coefficients of every clock
#   clock_folds.csv.gz          fish, samples and filtered features in each fold
#   unreadable_fits.csv         fit files that could not be read (only when there are any)

suppressPackageStartupMessages(library(data.table))
env_path <- function(x) { v <- Sys.getenv(x); if (v == "") stop(x, " is not set; run from the repository root after: source hpc_config.sh"); v }
fit_dir <- file.path(env_path("DATA_ROOT"), "clock_fitting", "fits")
out_dir <- file.path(env_path("DATA_ROOT"), "clock_fitting", "collated")
files <- list.files(fit_dir, "\\.rds$", full.names = TRUE)
if (!length(files)) stop("No fits in ", fit_dir, " (written by 02_clock_construction/02_fit_clock.R)")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

parts <- lapply(files, function(f) tryCatch(readRDS(f), error = function(e) NULL))
failed <- files[vapply(parts, function(p) is.null(p$summary), logical(1))]
parts <- Filter(function(p) !is.null(p$summary), parts)
tagged <- function(name) rbindlist(lapply(parts, function(p) if (!is.null(p[[name]])) cbind(task_id = p$summary$task_id, p[[name]])))

summary <- rbindlist(lapply(parts, `[[`, "summary"), use.names = TRUE, fill = TRUE)
fwrite(summary, file.path(out_dir, "clock_summary.csv"))
fwrite(tagged("predictions"), file.path(out_dir, "clock_predictions.csv.gz"))
intercepts <- rbindlist(lapply(parts, function(p) if (!is.null(p$intercept)) data.table(task_id = p$summary$task_id, feature = "(Intercept)", coefficient = p$intercept)))
fwrite(rbind(intercepts, tagged("coefficients")), file.path(out_dir, "clock_coefficients.csv.gz"))
fwrite(tagged("folds"), file.path(out_dir, "clock_folds.csv.gz"))
if (length(failed)) fwrite(data.table(file = failed), file.path(out_dir, "unreadable_fits.csv"))
message("Collated ", nrow(summary), " configurations: ", sum(summary$status == "clock"), " clocks, ",
        sum(summary$status == "no clock"), " without a clock; unreadable files: ", length(failed))
