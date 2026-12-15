# Splits the genetic individuals into training (70%) and testing (30%) fish, balanced by age and recorded treatment, and
# splits the training fish into 10 folds for choosing the penalty. Also writes 100 repeats, each with a different random
# choice of training and testing fish made the same way.
# Individuals were sampled at one to four ages, so each split is the most balanced of n_draws random choices: the one
# whose testing samples per age and recorded treatment are closest to 30% of each group.
# Usage: Rscript 02_clock_construction/00_make_split.R   (from the repository root; needs no HPC paths)
# Input: data/metadata/final_metadata_uniqueID_new.xlsx, data/qc/genetic_identity_groups.csv
# Output: data/fish_split.csv, data/fish_resplits.csv

suppressPackageStartupMessages({ library(data.table); library(readxl) })
meta_file  <- Sys.getenv("METADATA_FILE", file.path("data", "metadata", "final_metadata_uniqueID_new.xlsx"))
id_file    <- Sys.getenv("GENETIC_ID_FILE", file.path("data", "qc", "genetic_identity_groups.csv"))
split_file <- Sys.getenv("SPLIT_FILE", file.path("data", "fish_split.csv"))
resplit_file <- file.path(dirname(split_file), "fish_resplits.csv")
for (p in c(meta_file, id_file)) if (!file.exists(p)) stop("Missing input: ", p)

test_share <- 0.3
n_folds    <- 10
seed       <- 2026
n_resplits <- 100
n_draws    <- 200

meta <- as.data.table(read_excel(meta_file))[Clock == "longitudinal"][!duplicated(Sanger_new_ID)]
smp <- merge(fread(id_file)[, .(sample, fish = genetic_id)],
             meta[, .(sample = Sanger_new_ID, age = as.numeric(Age), treatment = fifelse(Treatment == "DND_1", "GLF", "GLC"))],
             by = "sample")
if (anyNA(smp)) stop("Each sample needs an age and a treatment in ", meta_file)
smp[, group := paste(treatment, age)]
counts <- unclass(table(smp$fish, smp$group))
fish <- rownames(counts)
target <- test_share * colSums(counts)
n_test <- round(test_share * length(fish))

# Training fish get random folds of equal size, as cv.glmnet assigns folds
make_split <- function(seed) {
  set.seed(seed)
  draws <- replicate(n_draws, sample(length(fish), n_test))
  imbalance <- apply(draws, 2, function(i) sum((colSums(counts[i, , drop = FALSE]) - target)^2))
  test <- fish[draws[, which.min(imbalance)]]
  s <- data.table(fish = fish, n_samples = as.integer(rowSums(counts)),
                  set = fifelse(fish %in% test, "testing", "training"), fold = NA_integer_)
  s[set == "training", fold := sample(rep_len(seq_len(n_folds), .N))]
  s[, seed := seed][]
}

split <- make_split(seed)
resplits <- rbindlist(lapply(seq_len(n_resplits), function(r) cbind(resplit = r, make_split(seed + r))))
fwrite(split, split_file)
fwrite(resplits[, .(resplit, fish, set, fold, seed)], resplit_file)

message("Fish: ", nrow(split), "; training ", sum(split$set == "training"), ", testing ", sum(split$set == "testing"))
print(dcast(smp[split, on = "fish"], age ~ set + treatment, fun.aggregate = length, value.var = "sample"))
message("Training fish per fold: ", paste(split[set == "training", .N, by = fold][order(fold), N], collapse = " "))
tested <- resplits[set == "testing", .N, by = fish]
message("Repeats in which each fish is a testing fish: ", min(tested$N), " to ", max(tested$N), " (", nrow(tested), " fish)")
