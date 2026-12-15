# Tile clocks, steps 1-5: as for Point clocks, run on every tile width of the
# CpG-island and whole-genome tile matrices.

# Root of the HPC project directory; set EPICLOCK_ROOT before running.
PROJECT_ROOT <- Sys.getenv("EPICLOCK_ROOT", unset = normalizePath("."))


# Longitudinal GLC vs GLF epigenetic clock - steps 1-6
#
# This pipeline processes DNA methylation data from fin clips to build tile epigenetic clocks, that is based on single CPG sites from same individuals . 
# Step 1–2: Data preparation and probe filtering based on quality and coverage.
# Step 3: Computation of per-probe R² and mean methylation metrics, applying R² thresholds.
# Step 4: Initialise modelling scaffolds per epse and R² threshold using filtered CpGs.
# Step 5: Filter CpG probe sets by R² threshold and prepare data structures for modelling.
#
# To optimise memory usage, outputs from each step are saved to disk, allowing incremental processing 
# without requiring all data to be held in memory simultaneously.
#
# The pipeline outputs model objects, filtered probe lists, and performance metrics organised 
# by epse and R² threshold, facilitating robust age prediction model construction.
suppressPackageStartupMessages({
  
  library(glmnet)
  library(doParallel)
  library(dplyr)
  library(readxl)
  library(broom)
  library(tibble)     # used minimally; we avoid column_to_rownames to be robust
  library(data.table)
  library(parallel)
  library(caret)
  library(stringr)
  
})

# ======================
# Parallel Setup
# ======================
n_cores <- parallel::detectCores() - 1
cl <- makeCluster(n_cores)
registerDoParallel(cl)


# ======================
# Define parameters and directories
# ======================
input_directory_base <- file.path(PROJECT_ROOT, "longitudinal/making_annotation_file/results_final/tile_clock")
input_directory_metadata <- file.path(PROJECT_ROOT, "multitissue")
output_directory <- file.path(PROJECT_ROOT, "longitudinal/making_clocks/results/tile_clock")
dir.create(output_directory, showWarnings = FALSE, recursive = TRUE)

longitudinal_dirs <- list.dirs(path = input_directory_base, recursive = FALSE, full.names = TRUE)
longitudinal_names <- basename(longitudinal_dirs)

# ======================
# Define R-squared thresholds
# ======================
thresholds <- c(
  "r2_nofilter" = "nofilter",
  "r2_0.05" = "0.05",
  "r2_0.1" = "0.1",
  "r2_0.2" = "0.2",
  "r2_0.3" = "0.3"
)

# ======================
# Load metadata
# ======================
cat("Loading metadata...\n")
sample_data <- read_excel(file.path(input_directory_metadata, "final_metadata.xlsx")) %>%
  dplyr::select(Clock, sequencing_block, plate_name, Sanger_new_ID, Organ, original_tube_ID, Age, Sex, Treatment) %>%
  filter(Clock == "longitudinal")

cat("Metadata loaded: ", nrow(sample_data), " rows\n")

# ======================
# Define ID columns
# ======================
id_columns <- c("Probe", "chr", "start", "end")

# ======================
# Function to process methylation data files in a folder
# ======================
process_longitudinal_folder_long <- function(longitudinal_folder_path, longitudinal_name, tile_type_name, r2_name, output_base_dir) {
  message("Processing STEP 2 - epse: ", longitudinal_name, " | Tile: ", tile_type_name, " | R²: ", r2_name)
  
  file.list <- list.files(path = longitudinal_folder_path, pattern = "\\.tsv$", full.names = TRUE)
  if (length(file.list) == 0) {
    warning("No files found in ", longitudinal_folder_path)
    return(NULL)
  }
  
  file.names <- tools::file_path_sans_ext(basename(file.list))
  
  for (i in seq_along(file.list)) {
    f <- file.list[[i]]
    fname <- file.names[[i]]
    
    df <- fread(f)
    colnames(df) <- sub(".*(ZD[0-9]+[A-Za-z]).*", "\\1", colnames(df))
    
    df <- df %>% mutate(Probe = paste(chr, start, end, sep = ":"))
    
    sample_data_filtered <- sample_data %>%
      filter(Sanger_new_ID %in% colnames(df)) %>%
      as.data.frame()
    
    df_long <- melt(
      as.data.table(df),
      id.vars = id_columns,
      variable.name = "Sanger_new_ID",
      value.name = "Methylation_level"
    ) %>%
      left_join(sample_data_filtered, by = "Sanger_new_ID")
    
    # Corrected path: tile -> epse -> r²
    save_path <- file.path(output_base_dir, "step2", tile_type_name, longitudinal_name, r2_name)
    dir.create(save_path, recursive = TRUE, showWarnings = FALSE)
    
    # Save .rds
    saveRDS(df_long, file = file.path(save_path, paste0(fname, "_long.rds")))
    
    # Clean up
    rm(df, df_long, sample_data_filtered)
    gc()
  }
}

# ================
# STEP 2 Loop: All Tiles, epses, and R² thresholds
# ================
cat("Starting main processing loops...\n")

# List tile types (one level below input_directory_base)
tile_types <- list.dirs(path = input_directory_base, recursive = FALSE, full.names = TRUE)
tile_type_names <- basename(tile_types)

cat("Tile types found: ", paste(tile_type_names, collapse = ", "), "\n")

# Cache epse directories and names for each tile type
longitudinal_dirs_cache <- vector("list", length(tile_types))
longitudinal_names_cache <- vector("list", length(tile_types))

for (j in seq_along(tile_types)) {
  longitudinal_dirs_cache[[j]] <- list.dirs(path = tile_types[j], recursive = FALSE, full.names = TRUE)
  longitudinal_names_cache[[j]] <- basename(longitudinal_dirs_cache[[j]])
  cat("Tile type '", tile_type_names[j], "' has epse: ", paste(longitudinal_names_cache[[j]], collapse = ", "), "\n")
}

for (r2_name in names(thresholds)) {
  cat("Processing R-squared threshold: ", r2_name, "\n")
  
  for (j in seq_along(tile_types)) {
    tile_type_path <- tile_types[j]
    tile_type_name <- tile_type_names[j]
    
    longitudinal_dirs <-longitudinal_dirs_cache[[j]]
    longitudinal_names <- longitudinal_names_cache[[j]]
    
    for (i in seq_along(longitudinal_dirs)) {
      longitudinal_dir <- longitudinal_dirs[i]
      longitudinal_name <- longitudinal_names[i]
      
      cat("Processing epse: ", longitudinal_name, " (Tile: ", tile_type_name, ")\n")
      
      # Run step 2 for this combination
      try({
        process_longitudinal_folder_long(
          longitudinal_folder_path = longitudinal_dir,
          longitudinal_name = longitudinal_name,
          tile_type_name = tile_type_name,
          r2_name = r2_name,
          output_base_dir = output_directory
        )
      }, silent = TRUE)
    }
  }
}

message("Step 2 complete — files saved in: step2/<tile>/<epse>/<r2>/")


# ================
# STEP 3 - Compute R² and Mean Methylation from saved .rds files
# ================
# Directories for input/output
input_root <- file.path(output_directory, "step2")
output_root <- file.path(output_directory, "step3")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

# Iterate over thresholds and tile types
for (r2_name in names(thresholds)) {
  r2_threshold <- thresholds[[r2_name]]
  
  for (tile_type_name in tile_type_names) {
    tile_dir <- file.path(input_root, tile_type_name)
    if (!dir.exists(tile_dir)) next
    
    longitudinal_dirs <- list.dirs(tile_dir, recursive = FALSE)
    
    for (longitudinal_dir in longitudinal_dirs) {
      longitudinal_name <- basename(longitudinal_dir)
      longitudinal_threshold_dir <- file.path(longitudinal_dir, r2_name)
      if (!dir.exists(longitudinal_threshold_dir)) next
      
      rds_files <- list.files(longitudinal_threshold_dir, pattern = "_long\\.rds$", full.names = TRUE)
      if (length(rds_files) == 0) next
      
      for (rds_file in rds_files) {
        sample_name <- sub("_long\\.rds$", "", basename(rds_file))
        message("Processing STEP 3 : ", tile_type_name, " | ", longitudinal_name, " | ", r2_name, " | ", sample_name)
        
        df <- readRDS(rds_file)
        if (!all(c("Probe", "Methylation_level", "Age") %in% colnames(df))) {
          warning("Required columns missing in: ", rds_file)
          next
        }
        
        metrics_df <- df %>%
          group_by(Probe) %>%
          summarise(
            r_squared = tryCatch({
              summary(lm(Methylation_level ~ Age, data = cur_data()))$r.squared
            }, error = function(e) NA_real_),
            mean_methylation = mean(Methylation_level, na.rm = TRUE),
            .groups = "drop"
          )
        
        # Construct output directory path
        metrics_out_dir <- file.path(output_root, tile_type_name, longitudinal_name, r2_name)
        dir.create(metrics_out_dir, recursive = TRUE, showWarnings = FALSE)
        
        # Save metrics
        saveRDS(metrics_df, file = file.path(metrics_out_dir, paste0(sample_name, "_metrics.rds")))
        
        # Optional filtering step
        if (r2_threshold != "nofilter") {
          filtered_df <- metrics_df %>%
            filter(!is.na(r_squared) & r_squared > as.numeric(r2_threshold))
          
          saveRDS(filtered_df, file = file.path(metrics_out_dir, paste0(sample_name, "_metrics.rds")))
        }
        
        # Memory cleanup
        rm(df, metrics_df, filtered_df)
        gc()
      }
    }
  }
}


message("Step 3 complete — metrics and filtered metrics saved by epse and threshold.")


#------------------------------------------------------
# STEP 4: Setup Epigenetic Clock Model Infrastructure
#------------------------------------------------------

# Define the age prediction function
predict_age <- function(x, y) {
  predicted_values <- predict(x, newx = y)
  colnames(predicted_values) <- "Predicted_Age"
  return(predicted_values)
}

# Input and output directories
input_dir <- file.path(output_directory, "step3")
output_dir <- file.path(output_directory, "step4")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# List all tile types in step3
tile_dirs <- list.dirs(input_dir, recursive = FALSE, full.names = TRUE)

for (tile_dir in tile_dirs) {
  tile_type <- basename(tile_dir)
  
  # List epses for this tile
  longitudinal_dirs <- list.dirs(tile_dir, recursive = FALSE, full.names = TRUE)
  
  for (longitudinal_dir in longitudinal_dirs) {
    longitudinal_name <- basename(longitudinal_dir)
    
    # List R² directories for this epse
    r2_dirs <- list.dirs(longitudinal_dir, recursive = FALSE, full.names = TRUE)
    
    for (r2_dir in r2_dirs) {
      r_squared_value <- basename(r2_dir)
      
      # Define output directory: tile → epse → r2
      output_r2_dir <- file.path(output_dir, tile_type, longitudinal_name, r_squared_value)
      dir.create(output_r2_dir, recursive = TRUE, showWarnings = FALSE)
      
      # List all filtered metrics files
      metric_files <- list.files(r2_dir, pattern = "_metrics\\.rds$", full.names = TRUE)
      
      for (file in metric_files) {
        file_name <- basename(file)
        sample_id <- str_remove(file_name, "_metrics\\.rds$")
        
        message("Processing STEP 4: ", tile_type, " | ", longitudinal_name, " | ", r_squared_value, " | ", sample_id)
        
        df_filtered <- readRDS(file)
        
        # Initialise model scaffold
        file_entry <- list(
          filtered_metrics = df_filtered,
          best_metrics = list(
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
          ),
          failed_models = list(),
          validation_metrics = list(),
          best_models = list()
        )
        
        # Save model scaffold
        output_file <- file.path(output_r2_dir, paste0(sample_id, "_clock_setup.rds"))
        saveRDS(file_entry, output_file, compress = "xz")
      }
    }
  }
}

message("✅ Step 4 completed: Initialised modelling scaffolds under step4/<tile>/<epse>/<r2>/")


#------------------------------------------------------
# STEP 5: Extract filtered CpGs from Step 4 saved files per epse and R² threshold
#------------------------------------------------------

# Input/output directories
input_dir <- file.path(output_directory, "step4")
output_dir <- file.path(output_directory, "step5")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("Starting STEP 5 - extracting filtered CpGs per tile type, epse and R² threshold")

# List all tile-type directories (e.g., '50bp', '1kb', etc.)
tile_dirs <- list.dirs(input_dir, recursive = FALSE, full.names = TRUE)

for (tile_dir in tile_dirs) {
  tile_type <- basename(tile_dir)
  
  # List epse folders under each tile type
  longitudinal_dirs <- list.dirs(tile_dir, recursive = FALSE, full.names = TRUE)
  
  for (longitudinal_dir in longitudinal_dirs) {
    longitudinal_name <- basename(longitudinal_dir)
    
    # List R² threshold folders
    r2_dirs <- list.dirs(longitudinal_dir, recursive = FALSE, full.names = TRUE)
    
    for (r2_dir in r2_dirs) {
      r_squared_value <- basename(r2_dir)
      
      # Define output directory: tile → epse → r2
      output_r2_dir <- file.path(output_dir, tile_type, longitudinal_name, r_squared_value)
      dir.create(output_r2_dir, recursive = TRUE, showWarnings = FALSE)
      
      # List all clock setup files (from Step 4)
      clock_setup_files <- list.files(r2_dir, pattern = "_clock_setup\\.rds$", full.names = TRUE)
      
      for (file in clock_setup_files) {
        file_name <- basename(file)
        sample_id <- str_remove(file_name, "_clock_setup\\.rds$")
        
        message("Processing STEP 5: ", tile_type, " | ", longitudinal_name, " | ", r_squared_value, " | ", sample_id)
        
        file_entry <- readRDS(file)
        
        # Extract filtered_metrics and assign to current_probes if valid
        if (!is.null(file_entry$filtered_metrics) && nrow(file_entry$filtered_metrics) > 1) {
          current_probes <- file_entry$filtered_metrics
        } else {
          warning("Missing or incomplete filtered metrics for ", sample_id,
                  " at R² threshold ", r_squared_value)
          current_probes <- data.frame()
        }
        
        # Save per sample
        output_file <- file.path(output_r2_dir, paste0(sample_id, "_current_probes.rds"))
        saveRDS(current_probes, output_file)
      }
    }
  }
}

message("✅ Step 5 completed: filtered CpG probe lists saved under step5/<tile>/<epse>/<r2>/")


