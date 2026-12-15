# Collates the refits of the selected clock in the repeats (04_resplit_selected_clocks.R). Gives the median, lowest and
# highest testing median absolute error and Pearson r beside the values of the original clock, and the predicted age of
# every sample as its median over the repeats in which its fish was a testing fish.
# Usage: Rscript 05_clock_performance/05_summarise_resplits.R   (from the repository root, after: source hpc_config.sh)
# Output (BENCH_DIR): resplit_scores.csv (one row per repeat), resplit_summary.csv, resplit_predictions.csv (one row per
# repeat and testing sample), resplit_sample_ages.csv (one row per sample)

source(file.path("05_clock_performance", "00_helpers.R"))
options(width = 200)

res_dir <- file.path(Sys.getenv("DATA_ROOT"), "clock_fitting", "resplits")
files <- list.files(file.path(res_dir, "scores"), "\\.csv$", full.names = TRUE)
if (!length(files)) stop("No refits in ", res_dir, " (written by 05_clock_performance/04_resplit_selected_clocks.R)")
res <- rbindlist(lapply(files, fread), use.names = TRUE, fill = TRUE)[order(match(scope, scope_levels), resplit)]
fwrite(res, file.path(out_dir, "resplit_scores.csv"))

sel <- fread(benchmark_path("selected_clocks.csv", "05_clock_performance/02_select_clocks.R"))
range_of <- function(x) list(median = median(x, na.rm = TRUE), low = min(x, na.rm = TRUE), high = max(x, na.rm = TRUE))
summ <- res[, c(list(splits = .N, no_clock = sum(status == "no clock")),
                setNames(range_of(testing_medae[status == "clock"]), paste0("testing_medae_", c("median", "low", "high"))),
                setNames(range_of(testing_r[status == "clock"]), paste0("testing_r_", c("median", "low", "high")))), by = scope]
summ <- merge(summ, sel[, .(scope, main_testing_medae = testing_medae, main_testing_r = testing_r)], by = "scope")
summ <- summ[order(match(scope, scope_levels))]
fwrite(summ, file.path(out_dir, "resplit_summary.csv"))
message("Selected clocks refitted in the repeats: testing median absolute error (months) and Pearson r")
print(summ[, .(scope, splits, no_clock,
               medae = sprintf("%.2f (%.2f to %.2f)", testing_medae_median, testing_medae_low, testing_medae_high),
               r = sprintf("%.2f (%.2f to %.2f)", testing_r_median, testing_r_low, testing_r_high),
               main_medae = round(main_testing_medae, 2), main_r = round(main_testing_r, 2))])

pred <- rbindlist(lapply(list.files(file.path(res_dir, "predictions"), "\\.csv$", full.names = TRUE), fread))[order(resplit, sample)]
fwrite(pred, file.path(out_dir, "resplit_predictions.csv"))
ages <- pred[, .(predicted_age = median(predicted_age), predicted_low = quantile(predicted_age, 0.25),
                 predicted_high = quantile(predicted_age, 0.75), n_repeats = .N, filled_share = mean(filled_share)),
             by = .(sample, fish, treatment, batch, age)]
fwrite(ages, file.path(out_dir, "resplit_sample_ages.csv"))
message("Samples with a testing prediction: ", nrow(ages), "; repeats per sample ", min(ages$n_repeats), " to ", max(ages$n_repeats))
