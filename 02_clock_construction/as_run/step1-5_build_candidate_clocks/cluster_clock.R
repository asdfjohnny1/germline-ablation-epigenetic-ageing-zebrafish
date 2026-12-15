# Cluster clocks, steps 1-4: assigns CpGs to DBSCAN clusters, averages
# methylation per cluster, filters by R-squared and writes model scaffolds.

# Root of the HPC project directory; set EPICLOCK_ROOT before running.
PROJECT_ROOT <- Sys.getenv("EPICLOCK_ROOT", unset = normalizePath("."))


# ========================================================================
# Title: Elastic Net Epigenetic Clock Construction (Organ-wise, Parallelised)
# Author: Jean-Charles de Coriolis

# Description:
# This script performs elastic net regression-based epigenetic clock training 
# for multiple organs using methylation annotation matrices. It is optimised 
# for high-performance computing (HPC) environments and supports parallelised 
# model training and memory-efficient output handling.
#
# Key Features:
# - Loads all required packages with checks
# - Sets up parallel execution using available cores
# - Iterates through input directories corresponding to different organs
# - Trains `num_runs` elastic net models per organ using `caret::train`
# - Saves each trained model to disk immediately to avoid memory overload
# - Designed for robust large-scale epigenetic clock construction
#
# Expected Input:
# - For each organ: an RDS file containing a methylation matrix with sample 
#   ages and CpG/tile features
#
# Output:
# - Per-organ directories containing RDS files of trained models (one per run)
#
# Dependencies:
# - caret, glmnet, doParallel, glmnetUtils, tidyverse, and others
#
# Usage:
# - Configure `input_directory_base`, `output_directory`, and `num_runs`
# - Adapt model formula and data loading path (`your_input_file.rds`) as needed
#
# ========================================================================
warning("Starting ")

# -----------------------------------------------------
# Load Libraries
# -----------------------------------------------------
required_packages <- c(
  "caret", "glmnet", "doMC", "glmnetUtils", "tidyverse", "readxl",
  "GenomicRanges", "data.table", "dplyr", "tidyr", "stringr", "dbscan",
  "progress", "doParallel", "shades", "RColorBrewer", "gridExtra",
  "patchwork", "progressr", "purrr"
)

invisible(lapply(required_packages, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is not installed. Please install it before running.", pkg))
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}))

# -----------------------------------------------------
# Parallel Setup
# -----------------------------------------------------
n_cores <- parallel::detectCores(logical = TRUE) - 1
registerDoParallel(cores = n_cores)


# -----------------------------------------------------
# setting up code ~ directories and rawdata
# -----------------------------------------------------

input_directory_base <- file.path(PROJECT_ROOT, "longitudinal/making_annotation_file/results_final/cluster_clock")
input_directory_metadata <- file.path(PROJECT_ROOT, "multitissue")
output_directory <- file.path(PROJECT_ROOT, "longitudinal/making_clocks/results/cluster_clock")
dir.create(output_directory, showWarnings = FALSE, recursive = TRUE)

dir.create(output_directory, showWarnings = FALSE, recursive = TRUE)
eps_cluster_dir <- file.path(output_directory, "EPS_data")

# List organ folders
organ_dirs <- list.dirs(path = input_directory_base, recursive = FALSE, full.names = TRUE)
organ_names <- basename(organ_dirs)

# laod in metadata 
sample_data <- read_excel(file.path(input_directory_metadata, "final_metadata.xlsx")) %>%
  select(Clock,sequencing_block, plate_name, Sanger_new_ID, Organ, original_tube_ID, Age, Sex, Treatment) 


# Define ID columns
id_columns <- c("Probe", "Chromosome", "Start", "End", "Strand")


num_runs <- 100

# Step 3: Define parameters for clustering and filtering
epses <- c("22500", "3000", "2000", "1500", "1000", "750", "500", "100", "50")
thresholds <- c("nofilter", "0.05", "0.1", "0.2", "0.3")

# Set input/output directories


# -----------------------------------------------------
# Create functions 
# -----------------------------------------------------
#  Create file list for each organ
create_file_list <- function(organ_folder_path, organ_name) {
  message("Processing organ: ", organ_name)
  
  file.list <- list.files(
    path = organ_folder_path,
    pattern = "*.tsv",
    full.names = TRUE
  )
  
  if (length(file.list) == 0) {
    warning("No matching files found in ", organ_folder_path)
    return(NULL)
  }
  
  return(file.list)
}

file_list <- setNames(
  lapply(seq_along(organ_dirs), function(i) {
    dir_path <- organ_dirs[i]
    org_name <- organ_names[i]
    
    if (!dir.exists(dir_path)) {
      warning("Skipping missing directory: ", dir_path)
      return(NULL)
    }
    
    create_file_list(dir_path, org_name)
  }),
  organ_names
)

# Predict age function
predict_age <- function(x, y) {
  predicted_values <- predict(x, newx = y)
  colnames(predicted_values) <- "Predicted_Age"
  return(predicted_values)
}

organ_names <- names(file_list)





# -----------------------------------------------------
# STEP 3.1 :  load and cluster 
# -----------------------------------------------------
message("Starting STEP 3.1")

for (organ in organ_names) {
  organ_specific_file_list <- file_list[[organ]]  
  for (file_path in organ_specific_file_list) {
    for (epses_value in epses) {
      for (r_value in thresholds) {
        
        cat("Using", foreach::getDoParWorkers(), "parallel workers\n")
        message("Starting processing combination: ",
                "Organ:", organ,
                " File:", basename(file_path),
                " R2:", r_value, "\n")
        
        match <- str_match(basename(file_path), "CClock_methylation_matrix_?(min\\d+|nofilter)?")
        seqmonk_filter <- match[2]
        print(c(seqmonk_filter))
        
        methylation_list <- list()
        message("Processing STEP 3.1 - Organ: ", organ,
                " | Epses: ", epses_value,
                " | R²: ", r_value)
        
        
        methylation_data_raw <- tryCatch({
          data.table::fread(file_path)
        }, error = function(e) {
          message("❌ Skipping: cannot read ", file_path, " (", e$message, ")")
          return(NULL)
        })
        
        if (is.null(methylation_data_raw)) next  # skip to next iteration
        
        colnames(methylation_data_raw) <- sub("_.*", "", colnames(methylation_data_raw))
        
        methylation_data_raw <- methylation_data_raw %>%
          mutate(Probe = paste(chr, start, end, sep = ":")) %>%
          dplyr::rename("Chromosome"= "chr",
                        "Start" = "start",
                        "End" = "end",
                        "Strand" = "strand")
        
        methylation_list$sample_data_filtered <- sample_data %>%
          dplyr::filter(Sanger_new_ID %in% colnames(methylation_data_raw)) %>%
          as.data.frame()
        
        meth_granges <- GRanges(
          seqnames = methylation_data_raw$Chromosome,
          ranges = IRanges(start = methylation_data_raw$Start, end = methylation_data_raw$End)
        )
        
        # ---- ANOTHER TRY-CATCH ----
        dbscan_data <- tryCatch({
          read.delim(file.path(
            eps_cluster_dir, organ, seqmonk_filter, r_value,
            paste0("pointClock_methylation_matrix_", seqmonk_filter,
                   "_clustered_eps_", r_value, "_", epses_value, ".tsv")
          ))
        }, error = function(e) {
          message("❌ Skipping: missing DBSCAN file for ",
                  organ, " | epses=", epses_value, " | R²=", r_value)
          return(NULL)
        })
        
        if (is.null(dbscan_data)) next
        
        dbscan_granges <- GRanges(
          seqnames = dbscan_data$chr,
          ranges = IRanges(start = dbscan_data$Start, end = dbscan_data$End)
        )
        
        mcols(dbscan_granges)$cluster <- dbscan_data$Cluster
        
        overlaps <- findOverlaps(meth_granges, dbscan_granges)
        
        methylation_list$methylation_data_clustered <- methylation_data_raw[overlaps@from,]
        methylation_list$methylation_data_clustered$cluster <- dbscan_granges$cluster[overlaps@to]
        
        methylation_list$methylation_data_clustered$unique_ID <- paste(methylation_list$methylation_data_clustered$Chromosome, methylation_list$methylation_data_clustered$cluster, sep = "_")
        
        cluster_id <- methylation_list$methylation_data_clustered[, c("Probe","unique_ID")]
        
        id_columns <- c("Chromosome", "Start", "End", "Strand", "Probe", "cluster", "unique_ID")
        value_columns <- setdiff(names(methylation_data_raw), id_columns)
        
        methylation_list$methylation_data_clustered_mean <-  methylation_list$methylation_data_clustered %>%
          group_by(unique_ID) %>%
          select(all_of(value_columns)) %>%
          summarise(
            across(
              .fns = ~ mean(.x, na.rm = TRUE)
            )
          )
        
        methylation_list$methylation_data_long <- data.table::melt(
          data.table::as.data.table( methylation_list$methylation_data_clustered),
          id.vars = id_columns,
          measure.vars = value_columns,
          variable.name = "Sanger_new_ID",
          value.name = "Methylation_level"
        ) %>%
          dplyr::left_join(methylation_list$sample_data_filtered, by = "Sanger_new_ID")
        
        
        # Save output
        metrics_out_dir <- file.path(output_directory,"Step3.1", organ, epses_value, r_value)
        dir.create(metrics_out_dir, recursive = TRUE, showWarnings = FALSE)
        
        saveRDS(
          methylation_list,
          file = file.path(metrics_out_dir,
                           paste0(basename(file_path), "_step_3_1.rds"))
        )
        
      }
    }
  }
}



# -----------------------------------------------------
# STEP 3.2
# -----------------------------------------------------

# Directories for input/output
input_root <- file.path(output_directory, "Step3.1")  # input .rds files from Step 3.1
output_dir <- file.path(output_directory, "step3.2")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

for (organ in organ_names) {  # Bracket 1 start
  # Bracket 2 start
  for (epses_value in epses) { # Bracket 3 start
    for (r_value in thresholds) {               # Bracket 4 start 
      # Track parallel workers
      cat("Using", foreach::getDoParWorkers(), "parallel workers\n")
      
      message("Starting processing combination: ", 
              "Organ:", organ, 
              "File:", basename(file_path), 
              "R2:", r_value, "\n")
      
      message("Processing STEP 3.2 - Organ: ", organ, " | Epses: ", epses_value, " | R²: ", r_value)
      
      
      dir_path <- file.path(input_root, organ, epses_value, r_value)
      
      if (!dir.exists(dir_path)) next
      
      rds_files <- list.files(dir_path, pattern = "\\.rds$", full.names = TRUE)
      dir
      
      
      for (rds_file in rds_files) {
        sample_name <- sub("\\.rds$", "", basename(rds_file))
        
        message("Processing STEP 3.2 - sample: ",sample_name )
        file_entry <- readRDS(rds_file)
        
        
        if (!is.null(file_entry$methylation_data_long) && ncol(file_entry$methylation_data_long) > 0) {
          file_entry$calculated_metrics <- file_entry$methylation_data_long %>%
            group_by(Probe) %>%
            summarise(
              r_squared = tryCatch({
                summary(lm(Methylation_level ~ Age, data = cur_data()))$r.squared
              }, error = function(e) NA_real_),
              mean_methylation = mean(Methylation_level, na.rm = TRUE),
              .groups = "drop"
            ) %>%
            as.data.frame()
        } else {
          warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
          file_entry$calculated_metrics <- NULL
        }
        
        if (!is.null(file_entry$calculated_metrics)) {
          if (r_value == "nofilter") {
            file_entry$filtered_metrics <- file_entry$calculated_metrics
          } else {
            file_entry$file_entry$filtered_metrics <- file_entry$calculated_metrics %>%
              filter(!is.na(r_squared) & r_squared > as.numeric(r_value))
          }
        } else {
          warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
          file_entry$filtered_metrics <- data.frame()
        }
        
        # Initialize best metrics and model containers
        file_entry$best_metrics <- list(
          best_train_mae = Inf,
          best_test_mae = Inf,
          best_test_r_squared = -Inf,
          best_train_r_squared = -Inf,
          best_outter_seed = NULL,
          best_inner_seed = NULL,
          best_model = NULL,
          best_nb_cpg = NA,
          best_cpg_ID = NULL,
          best_probe_list = NULL,
          best_val_mae = Inf,
          best_val_r_squared = -Inf
        )
        
        file_entry$failed_models <- list()
        file_entry$validation_metrics <- list()
        file_entry$best_models <- list()
        
        
        # Save metrics
        metrics_out_dir <- file.path(output_dir, organ, epses_value, r_value)
        dir.create(metrics_out_dir, recursive = TRUE, showWarnings = FALSE)
        
        saveRDS(
          file_entry,
          file = file.path(metrics_out_dir, paste0(sample_name, "_step_3_3.rds"))
        )
        
      } # rds_files
    } # R2 end
  }  # epses end 
  
} # organ end 



# -----------------------------------------------------
# STEP 4
# -----------------------------------------------------

# Directories for input/output
input_root <- file.path(output_directory, "Step3.2")  # input .rds files from Step 3.1
output_dir4 <- file.path(output_directory, "step4")
dir.create(output_dir4, recursive = TRUE, showWarnings = FALSE)



for (organ in organ_names) {  # Bracket 1 start
  # Bracket 2 start
  for (epses_value in epses) { # Bracket 3 start
    for (r_value in thresholds) {               # Bracket 4 start 
      # Track parallel workers
      cat("Using", foreach::getDoParWorkers(), "parallel workers\n")
      
      
      message("Processing STEP 4 - Organ: ", organ, " | Epses: ", epses_value, " | R²: ", r_value)
      
      
      
      dir_path <- file.path(input_root, organ, epses_value, r_value)
      
      if (!dir.exists(dir_path)) next
      
      rds_files <- list.files(dir_path, pattern = "\\.rds$", full.names = TRUE)
      
      
      
      for (rds_file in rds_files) {
        sample_name <- sub("\\.rds$", "", basename(rds_file))
        
        message("Processing STEP 4 - sample: ",sample_name )
        
        
        file_entry <- readRDS(rds_file)
        
        
        if (!is.null(file_entry$filtered_metrics) && nrow(file_entry$filtered_metrics) > 1) {
          file_entry$current_probes <- file_entry$filtered_metrics
        } else {
          warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
          file_entry$current_probes <- data.frame()
        }
        
        for (i in 1:num_runs) { # Outer loop start
          tryCatch({
            message(paste0("Starting outer loop ", i, " R threshold = ", r_value))
            set.seed(i)
            file_entry$outerloop_current_seed <- i
            
            
            
            # Split data for clock creation and final validation
            if (!is.null(file_entry$sample_data_filtered) && all(c("Age", "Organ") %in% colnames(file_entry$sample_data_filtered))) {
              file_entry$validationIndex <- createDataPartition(
                y = paste(file_entry$sample_data_filtered$Age, file_entry$sample_data_filtered$Organ),
                p = 0.8,
                list = FALSE,
                times = 1
              )
            } else {
              warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
              file_entry$validationIndex <- numeric(0)
            }
            
            if (!is.null(file_entry$validationIndex)) {
              file_entry$final_validation_metadata <- file_entry$sample_data_filtered[-validationIndex, ]
              file_entry$creation_clock_metadata <- file_entry$sample_data_filtered[validationIndex, ]
            } else {
              warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
              file_entry$final_validation_metadata <- data.frame()
              file_entry$creation_clock_metadata <- data.frame()
            }
            
            # Inner loop for CpG selection and model training
            for (j in 1:num_runs) {
              tryCatch({
                message(paste0("Starting outer loop: ", i, ", inner loop: ", j, ", R threshold = ", r_value))
                set.seed(j)
                file_entry$innerloop_current_seed <- j
                
                # Randomly select number and subset CpGs
                if (!is.null(file_entry$current_probes) && nrow(file_entry$current_probes) > 1) {
                  file_entry$num_selected_cpgs <- sample(1:nrow(file_entry$current_probes), 1)
                  file_entry$selected_cpgs <- file_entry$current_probes[sample(nrow(file_entry$current_probes), file_entry$num_selected_cpgs), , drop = FALSE]
                  
                  file_entry$methylation_data_filtered <- file_entry$methylation_data_clustered %>%
                    filter(Probe %in% file_entry$selected_cpgs$Probe)
                  
                  file_entry$methylation_data_filtered <- column_to_rownames(file_entry$methylation_data_filtered, "Probe")
                  file_entry$methylation_data_filtered <- file_entry$methylation_data_filtered %>%
                    dplyr::select(-Chromosome, -Start, -End, -Strand, -cluster, -unique_ID)
                } else {
                  warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
                  file_entry$num_selected_cpgs <- numeric(0)
                  file_entry$selected_cpgs <- numeric(0)
                  file_entry$methylation_data_filtered <- data.frame()
                }
                
                # Data cleaning
                if (!is.null(file_entry$methylation_data_filtered) && ncol(file_entry$methylation_data_filtered) > 0) {
                  file_entry$methylation_data_filtered <- file_entry$methylation_data_filtered[rowSums(is.na(file_entry$methylation_data_filtered)) != ncol(file_entry$methylation_data_filtered), ]
                  
                  # Check IDs match
                  print(all(file_entry$sample_data_filtered$Sanger_new_ID %in% colnames(file_entry$methylation_data_filtered)))
                  
                  file_entry$methylation_data_filtered1 <- na.omit(file_entry$methylation_data_filtered)
                  
                  all_zeros_index <- colSums(file_entry$methylation_data_filtered, na.rm = T) == 0
                  file_entry$methylation_data_filtered <- file_entry$methylation_data_filtered[, !all_zeros_index]
                  
                  all_zero_rows <- rowSums(file_entry$methylation_data_filtered[, sapply(file_entry$methylation_data_filtered, is.numeric)], na.rm = TRUE) == 0
                  file_entry$methylation_data_filtered <- file_entry$methylation_data_filtered[!all_zero_rows, ]
                } else {
                  warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
                  file_entry$methylation_data_filtered <- data.frame()
                }
                
                # Subset metadata and methylation data for training
                if (!is.null(file_entry$creation_clock_metadata) && nrow(file_entry$creation_clock_metadata) > 0 && nrow(file_entry$methylation_data_filtered) > 0) {
                  rownames(file_entry$creation_clock_metadata) <- file_entry$creation_clock_metadata$Sanger_new_ID
                  
                  valid_ids <- intersect(rownames(file_entry$creation_clock_metadata), colnames(file_entry$methylation_data_filtered))
                  file_entry$methylation_data_filtered_final <- file_entry$methylation_data_filtered[, valid_ids, drop = FALSE]
                  file_entry$methylation_data_filtered_final <- t(file_entry$methylation_data_filtered_final)
                  
                  file_entry$creation_clock_metadata <- file_entry$creation_clock_metadata[order(rownames(file_entry$creation_clock_metadata)), ]
                  file_entry$methylation_data_filtered_final <- file_entry$methylation_data_filtered_final[order(rownames(file_entry$methylation_data_filtered_final)), ]
                  
                  if (!all(rownames(file_entry$creation_clock_metadata) == rownames(file_entry$methylation_data_filtered_final))) {
                    stop("Error: Row names are not aligned after sorting!")
                  }
                } else {
                  warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
                  file_entry$methylation_data_filtered_final <- data.frame()
                }
                
                # Split training and testing data from creation clock metadata
                if (!is.null(file_entry$creation_clock_metadata) && ncol(file_entry$methylation_data_filtered_final) > 1 && is.matrix(file_entry$methylation_data_filtered_final)) {
                  trainIndex.all <- createDataPartition(
                    y = paste(file_entry$creation_clock_metadata$Age, file_entry$creation_clock_metadata$Organ), 
                    p = 0.75, list = FALSE, times = 1
                  )
                  
                  file_entry$metadata_train.final <- file_entry$creation_clock_metadata[trainIndex.all, ]
                  file_entry$metadata_test.final <- file_entry$creation_clock_metadata[-trainIndex.all, ]
                  
                  file_entry$methylation_data_train.final <- file_entry$methylation_data_filtered_final[trainIndex.all, ]
                  file_entry$methylation_data_test.final <- file_entry$methylation_data_filtered_final[-trainIndex.all, ]
                  
                  if (!all(rownames(file_entry$methylation_data_train.final) == rownames(file_entry$metadata_train.final))) {
                    stop("Error: Row names are not aligned after sorting!")
                  }
                } else {
                  warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
                  file_entry$metadata_train.final <- data.frame()
                  file_entry$metadata_test.final <- data.frame()
                  file_entry$methylation_data_train.final <- data.frame()
                  file_entry$methylation_data_test.final <- data.frame()
                }
                
                # Remove columns with NAs from train and subset test accordingly
                if (!is.null(file_entry$methylation_data_train.final) && nrow(file_entry$methylation_data_train.final) > 0) {
                  file_entry$methylation_data_train.final <- file_entry$methylation_data_train.final[, colSums(is.na(file_entry$methylation_data_train.final)) != nrow(file_entry$methylation_data_train.final)]
                  file_entry$methylation_data_test.final <- file_entry$methylation_data_test.final[, colnames(file_entry$methylation_data_test.final) %in% colnames(file_entry$methylation_data_train.final)]
                } else {
                  warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
                  file_entry$methylation_data_train.final <- data.frame()
                  file_entry$methylation_data_test.final <- data.frame()
                }
                
                # Model fitting and prediction
                if (ncol(file_entry$methylation_data_train.final) > 1) {
                  control <- trainControl(
                    method = "repeatedcv",
                    number = 10,
                    repeats = 50,
                    search = "random",
                    verboseIter = TRUE,
                    allowParallel = TRUE
                  )
                  
                  
                  
                  file_entry$elastic_model_train <- caret::train(
                    x = file_entry$methylation_data_train.final,
                    y = file_entry$metadata_train.final$Age,
                    method = "glmnet",
                    tuneLength = 25,
                    trControl = control,
                    preProcess = "medianImpute" # This replaces all NAs with the median of that feature
                  )
                  
                  file_entry$coefficients <- broom::tidy(file_entry$elastic_model_train$finalModel, s = file_entry$elastic_model_train$bestTune$lambda)
                  file_entry$selected_coeffs <- file_entry$coefficients[file_entry$coefficients$estimate != 0, ]
                  
                  predict_age <- function(modell, data) {
                    predicted_values <- unname(predict(modell, newdata = data))
                    predicted_values[predicted_values < 0] <- 0
                    data.frame(Predicted_Age = predicted_values)
                  }
                  
                  file_entry$train_predicted_ages <- predict_age(file_entry$elastic_model_train, file_entry$methylation_data_train.final)
                  file_entry$test_predicted_ages <- predict_age(file_entry$elastic_model_train, file_entry$methylation_data_test.final)
                  
                  file_entry$train_mae <- mean(abs(file_entry$train_predicted_ages$Predicted_Age - file_entry$metadata_train.final$Age))
                  file_entry$test_mae <- mean(abs(file_entry$test_predicted_ages$Predicted_Age - file_entry$metadata_test.final$Age))
                  file_entry$train_r_squared <- cor(file_entry$train_predicted_ages$Predicted_Age, file_entry$metadata_train.final$Age)^2
                  file_entry$test_r_squared <- cor(file_entry$test_predicted_ages$Predicted_Age, file_entry$metadata_test.final$Age)^2
                  
                } else {
                  warning("Missing or incomplete data for = ", organ, ",  at r threshold = ", r_value)
                  file_entry$train_mae <- NA_real_
                  file_entry$test_mae <- NA_real_
                  file_entry$train_r_squared <- NA_real_
                  file_entry$test_r_squared <- NA_real_
                }
                
                # Keep only best model by test R squared
                if (!is.na(file_entry$test_r_squared) && file_entry$test_r_squared > file_entry$best_metrics$best_test_r_squared) {
                  file_entry$best_metrics$best_train_mae <- file_entry$train_mae
                  file_entry$best_metrics$best_test_mae <- file_entry$test_mae
                  file_entry$best_metrics$best_train_r_squared <- file_entry$train_r_squared
                  file_entry$best_metrics$best_test_r_squared <- file_entry$test_r_squared
                  file_entry$best_metrics$best_outter_seed <- file_entry$outerloop_current_seed
                  file_entry$best_metrics$best_inner_seed <- file_entry$innerloop_current_seed
                  file_entry$best_metrics$best_nb_cpg <- file_entry$num_selected_cpgs
                  file_entry$best_metrics$best_cpg_ID <- file_entry$selected_cpgs$Probe
                  file_entry$best_metrics$best_model <- file_entry$elastic_model_train
                  file_entry$best_metrics$best_probe_list <- file_entry$methylation_data_filtered_final
                  
                }
                
              }, error = function(e) {
                message("Inner loop error: ", e$message)
                file_entry$failed_models[[length(file_entry$failed_models) + 1]] <<- list(
                  outerloop = i,
                  innerloop = j,
                  organ = organ,
                  r_value = r_value,
                  error = e$message
                )
              })
              message(paste0("Finished inner loop ", j))
            } # Inner loop end
            
            
          }, error = function(e) {
            message("Outer loop error: ", e$message)
          })
        } # Outer loop end
        
        
        metrics_out_dir <- file.path(output_dir4, organ, epses_value, r_value)
        dir.create(metrics_out_dir, recursive = TRUE, showWarnings = FALSE)
        
        # Save best model and results
        if (!is.null(file_entry$best_metrics$best_model)) {
          saveRDS(file_entry$best_metrics$best_model,
                  file = file.path(organ_output_path,
                                   paste0("best_model_", organ, "_r_", r_value, ".rds")))
        }
        
        # Save metrics
        saveRDS(
          file_entry,
          file = file.path(metrics_out_dir, paste0(sample_name, "_step4.rds"))
        )
        
        message(paste0("Completed R threshold: ", r_value, " for organ: ", organ, epses_value))
        
        
      } # rds_files
    } # R2 end
  }  # epses end 
  
} # organ end 


