# Functions shared by 02_fit_clock.R and the re-splits of stage 05: age transforms, sample information, and the fit of
# one clock configuration on the training fish of a split with a prediction of the testing fish.

suppressPackageStartupMessages({ library(data.table); library(glmnet); library(readxl) })

alphas <- c(lasso = 1, elastic_net = 0.5)

# Forward and inverse age transforms. horvath_<k> is log(age + 1) - log(k + 1) up to the adult age k (months) and
# (age - k) / (k + 1) above it.
age_scales <- function(name) {
  if (name == "none") return(list(forward = identity, inverse = identity))
  if (name == "log") return(list(forward = log, inverse = exp))
  if (grepl("^horvath_[0-9.]+$", name)) {
    k <- as.numeric(sub("horvath_", "", name))
    return(list(forward = function(a) ifelse(a <= k, log(a + 1) - log(k + 1), (a - k) / (k + 1)),
                inverse = function(z) ifelse(z <= 0, (k + 1) * exp(z) - 1, z * (k + 1) + k)))
  }
  stop("Unknown age_transform: ", name)
}

# Samples of a dataset (Longitudinal_fin, all fin clips) found in samples, in that order, with their genetic individual (fish),
# age, recorded treatment and half of the library plate (batch), and the set and fold of their fish in split
sample_info <- function(meta_file, scope, samples, split, id_file = Sys.getenv("GENETIC_ID_FILE")) {
  if (scope != "Longitudinal_fin") stop("Unknown scope: ", scope)
  if (!file.exists(id_file)) stop("Missing '", id_file, "' (written by 04_sample_qc/02_genetic_identity_from_coverage.R)")
  meta <- as.data.table(read_excel(meta_file))[Clock == "longitudinal"][!duplicated(Sanger_new_ID)]
  info <- meta[, .(sample = Sanger_new_ID, age = as.numeric(Age), treatment = fifelse(Treatment == "DND_1", "GLF", "GLC"),
                   batch = batch_grouping)]
  info <- fread(id_file)[, .(sample, fish = genetic_id)][info, on = "sample", nomatch = NULL]
  info <- info[sample %in% samples][order(match(sample, samples))]
  info <- split[, .(fish, set, fold)][info, on = "fish"]
  if (anyNA(info$set)) stop("Fish missing from the split: ", paste(unique(info[is.na(set), fish]), collapse = ", "))
  setcolorder(info, c("sample", "fish", "treatment", "batch", "age", "set", "fold"))[]
}

# Columns of x that vary and, with a cut, whose squared Pearson correlation with y is above it
filter_features <- function(x, y, cut) {
  r <- suppressWarnings(cor(x, y))[, 1]
  keep <- !is.na(r)
  if (!is.na(cut)) keep <- keep & r^2 > cut
  which(keep)
}

safe_r <- function(a, b) if (length(a) > 2 && sd(a) > 0) cor(a, b) else NA_real_

# Fits one configuration. x is samples by features (NA allowed) in the row order of info; info has age, set (training
# or testing) and fold (1 to 10 for training fish). Missing values are set to 0. Features are filtered on the training
# fish, and the filter is redone within each fold. Lambda is the value with the lowest 10-fold cross-validated mean
# squared error on the fitted age scale (lambda.min). As in cv.glmnet, each fold is fitted on its own lambda path and
# predicts the held-out fish at the lambdas of the fit on all training fish. A configuration with fewer than 2
# features in any fold or on all training fish has no clock.
fit_clock <- function(x, info, family, r2_threshold, age_transform) {
  stopifnot(nrow(x) == nrow(info))
  scale <- age_scales(age_transform)
  alpha <- alphas[[family]]
  cut <- if (r2_threshold == "nofilter") NA_real_ else as.numeric(r2_threshold)
  y <- scale$forward(info$age)
  tr <- which(info$set == "training"); te <- which(info$set == "testing")
  folds <- sort(unique(info$fold[tr]))

  na_at <- which(is.na(x))
  filled_share_matrix <- length(na_at) / length(x)
  x[na_at] <- 0

  fold_table <- data.table(fold = folds, n_fish = vapply(folds, function(k) uniqueN(info$fish[tr][info$fold[tr] == k]), 0L),
                           n_samples = vapply(folds, function(k) sum(info$fold[tr] == k), 0L), n_filtered = NA_integer_)
  summary <- data.table(n_features = ncol(x), n_training_samples = length(tr), n_testing_samples = length(te),
                        n_training_fish = uniqueN(info$fish[tr]), n_testing_fish = uniqueN(info$fish[te]),
                        filled_share_matrix = filled_share_matrix)
  no_clock <- function(reason, n_filtered = NA_integer_) {
    list(summary = cbind(summary, status = "no clock", reason = reason, n_filtered = n_filtered), folds = fold_table)
  }

  keep <- filter_features(x[tr, , drop = FALSE], y[tr], cut)
  if (length(keep) < 2) return(no_clock("fewer than 2 features on all training fish", length(keep)))
  full <- glmnet(x[tr, keep, drop = FALSE], y[tr], alpha = alpha)
  lambda <- full$lambda

  oof <- matrix(NA_real_, length(tr), length(lambda))
  for (k in folds) {
    b <- tr[info$fold[tr] != k]; v <- which(info$fold[tr] == k)
    kk <- filter_features(x[b, , drop = FALSE], y[b], cut)
    fold_table[fold == k, n_filtered := length(kk)]
    if (length(kk) < 2) return(no_clock(paste("fewer than 2 features in fold", k), length(keep)))
    fk <- glmnet(x[b, kk, drop = FALSE], y[b], alpha = alpha)
    oof[v, ] <- predict(fk, x[tr[v], kk, drop = FALSE], s = lambda)
  }
  cv_mse <- colMeans((oof - y[tr])^2)
  best <- which.min(cv_mse)
  lambda_min <- lambda[best]

  co <- coef(full, s = lambda_min)[, 1]
  intercept <- unname(co[1])
  co <- co[-1][co[-1] != 0]
  pred <- numeric(nrow(x))
  pred[tr] <- scale$inverse(oof[, best])
  pred[te] <- scale$inverse(as.vector(predict(full, x[te, keep, drop = FALSE], s = lambda_min)))

  # Share of each sample's clock features that were missing and set to 0
  sel <- match(names(co), colnames(x))
  na_col <- (na_at - 1L) %/% nrow(x) + 1L
  na_row <- (na_at - 1L) %% nrow(x) + 1L
  filled <- if (length(sel)) tabulate(na_row[na_col %in% sel], nrow(x)) / length(sel) else rep(NA_real_, nrow(x))

  predictions <- cbind(info, predicted_age = pred, filled_share = filled)
  err <- abs(pred - info$age)
  summary <- cbind(summary, status = "clock", reason = NA_character_, n_filtered = length(keep),
                   median_fold_filtered = median(fold_table$n_filtered), n_selected = length(co), lambda_min = lambda_min,
                   training_medae = median(err[tr]), training_r = safe_r(pred[tr], info$age[tr]),
                   testing_medae = median(err[te]), testing_r = safe_r(pred[te], info$age[te]),
                   filled_share_clock_training = mean(filled[tr]), filled_share_clock_testing = mean(filled[te]))
  list(summary = summary, predictions = predictions, coefficients = data.table(feature = names(co), coefficient = unname(co)),
       intercept = intercept, folds = fold_table)
}
