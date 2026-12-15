# Predicted age of every sample by the selected clocks (out-of-fold for training fish, from the clock fitted on all
# training fish for testing fish), with each sample's half of the library plate (column batch) and the share of its
# clock features that were missing and set to 0. age_difference is predicted minus chronological age.
# Usage: Rscript 05_clock_performance/03_predict_selected_clocks.R   (from the repository root)
# Output (BENCH_DIR): selected_clock_predictions.csv, selected_clock_summary.csv

source(file.path("05_clock_performance", "00_helpers.R"))
options(width = 200)

sel <- read_bench("selected_clocks.csv", "05_clock_performance/02_select_clocks.R")
pred <- fread(collated("clock_predictions.csv.gz"))[task_id %in% sel$task_id]
pred <- merge(sel[, .(task_id, scope)], pred, by = "task_id")
pred[, age_difference := predicted_age - age]
pred <- pred[order(set, age, treatment, sample)]
fwrite(pred, file.path(out_dir, "selected_clock_predictions.csv"))

score <- function(d) d[, .(samples = .N, fish = uniqueN(fish), medae = median(abs(age_difference)),
                           r = if (.N > 2 && sd(predicted_age) > 0) cor(predicted_age, age) else NA_real_,
                           mean_filled_share = mean(filled_share))]
summary_tab <- rbind(pred[, score(.SD), by = set][, treatment := "All"], pred[, score(.SD), by = .(set, treatment)])
setcolorder(summary_tab, c("set", "treatment"))
summary_tab <- summary_tab[order(-rank(set), treatment)]
fwrite(summary_tab, file.path(out_dir, "selected_clock_summary.csv"))
message("Selected clock, median absolute error (months) and Pearson r, for all samples and by recorded treatment")
print(round_num(summary_tab))
