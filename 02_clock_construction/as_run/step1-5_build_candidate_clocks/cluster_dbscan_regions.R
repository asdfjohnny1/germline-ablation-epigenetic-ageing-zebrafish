# Cluster clocks, region definition: per-CpG R-squared with age, R-squared
# threshold filtering and DBSCAN clustering of CpG positions at ten eps values.
# Run before cluster_clock.R.

# Root of the HPC project directory; set EPICLOCK_ROOT before running.
PROJECT_ROOT <- Sys.getenv("EPICLOCK_ROOT", unset = normalizePath("."))

## DBSCAN Probe creation

##### THIS CODE USES DBSCAN TO CLUSTER CPG SITES - IN THIS ONE I AM USING ALL SAMPLES IN ONE GO HERE 
#######
#Loading in filtered data (this is obtained from importing the bismark.cov files into SeqMonk, filtering on 5+ reads initially, then
#defining "Read Positition Generation" probes, quantifying pipelines based on bisulphite methylaton, and exporting the annotated probe report) 



# Load required packages
library(data.table)  # Efficient data manipulation for large datasets
library(future)      # Parallelisation backend
library(furrr)       # Parallelisation with purrr-style functions
library(readxl)      # For reading Excel metadata
library(dplyr)       # Data manipulation (mainly used within pipelines)
library(tidyr)       # For pivoting to long format
library(stringr)     # String manipulation
library(pbapply)     # Progress bar for loops
library(purrr)
library(progress)
library(dbscan)
library(stringr)
library(fs)  # For cross-platform dir/file handling
library(tools)


# ===================================
#  Setup Output Directories
# ===================================
# Set input/output directories
output_dir<- file.path(PROJECT_ROOT, "longitudinal/making_clocks/results/cluster_clock")
input_dir <- file.path(PROJECT_ROOT, "longitudinal/making_annotation_file/results_final/cluster_clock")
eps_cluster_dir <- file.path(output_dir, "/EPS_data")
input_directory_metadata <- "~/epigenetic_clock/multitissue"

#------------------------------------------------------
# STEP 1: Load in full data matrix
#------------------------------------------------------
tile_types <- list.dirs(path = input_dir , recursive = FALSE, full.names = TRUE)
tile_type_names <- basename(tile_types)

methylation_data_list <- list()



for (j in seq_along(tile_types)) {
  
  tile_type_path <- tile_types[j]
  tile_type_name <- tile_type_names[j]
  
  file.list <- list.files(path = tile_type_path , pattern = ".tsv", full.names = TRUE)
  if (length(file.list) == 0) {
    warning("No matching files found in ", organ_folder_path)
    return(NULL)
  }
  
  # getting individual final annotaton names 
  file.names <- tools::file_path_sans_ext(basename(file.list))
  # makign an empty vector 
  file_outputs <- list()
  
  
  
  for(input_file in   file.list){
    cat(paste0("Reading methylation data ...\n"))
    
    fine_name <- basename(input_file)
    
    # Load identifiers and coordinate info only to avoid unnecessary memory usage
    meth_dt <- fread(paste0(input_file))
    
    meth_dt <- meth_dt%>%
      mutate(Probe = paste(chr, start, end, sep = ":"))
    
    file_outputs[[fine_name]] <- list(
      methylation_data = meth_dt
    )
  }
  
  methylation_data_list[[tile_type_name]] <- file_outputs
}
# load in metadata 
sample_data <- read_excel(file.path(input_directory_metadata, "final_metadata.xlsx")) %>%
  dplyr::select(Clock,sequencing_block, plate_name, Sanger_new_ID, Organ, original_tube_ID, Age, Sex, Treatment) 

# Define ID columns
id_columns <- c("Probe", "Chromosome", "Start", "End", "Strand")


#------------------------------------------------------
# STEP 2: Clean up data 
#------------------------------------------------------



for (organ_type_name in names(methylation_data_list)) {
  message("Processing organ: ", organ_type_name)
  
  methylation_data_list[[organ_type_name]] <- imap(
    methylation_data_list[[organ_type_name]],
    function(file_entry, file_name) {
      
      message("Processing file : ", file_name)
      
      if (!is.null(file_entry$methylation_data)) {
        df <- file_entry$methylation_data
        
        # Add Probe column
        df <- df %>%
          mutate(Probe = paste(chr, start, end, sep = ":"))
        
        # Extract methylation matrix
        df_matrix <- df[, -c("Probe", "chr", "start", "end", "strand")]
        
        # Excluding CpGs with a coverage with less than 50% on all samples 
        #This handily does the whole array as true or false
        # Calculate %NA and filter
        df$perc_na <- rowMeans(is.na(df_matrix)) * 100
        df <- df[df$perc_na < 50, ]
        df$perc_na <- NULL
        
        
        # Remove extra information from filenames
        colnames(df) <- sub("_.*", "", colnames(df))
        
        # rename variables 
        df <- df %>% 
          dplyr::rename("Chromosome"= "chr",
                        "Start" = "start",
                        "End" = "end",
                        "Strand" = "strand"
          )%>%
          filter(Chromosome %in% as.character(1:25))
        
        file_entry$methylation_data_filtered <- df
      } else {
        warning("Missing or incomplete data for ", file_name)
        file_entry$methylation_data_filtered <- NULL
      }
      
      return(file_entry)
    }
  )
}

#------------------------------------------------------
# STEP 3: Data Preprocessing 
#------------------------------------------------------



for (organ_type_name in names(methylation_data_list)) {
  message("Processing organ: ", organ_type_name)
  
  methylation_data_list[[organ_type_name]] <- imap(
    methylation_data_list[[organ_type_name]],
    function(file_entry, file_name) {
      
      message("Processing file : ", file_name)
      
      if (!is.null(file_entry$methylation_data_filtered )) {
        df <- file_entry$methylation_data_filtered 
        
        # Step 1: Determine split point
        total_rows <- nrow(df )
        half_point <- floor(total_rows / 2)
        
        # Step 2: Split the full dataset into two halves by row
        methylation_data_part1 <- df [1:half_point, ]
        methylation_data_part2 <- df [(half_point + 1):total_rows, ]
        
        # Step 3: Define identifier columns and value columns
        
        value_columns <- setdiff(names(df ), id_columns)
        
        # Step 4: Melt each half to long format (wide to long transformation)
        melted_part1 <- melt(
          as.data.table(methylation_data_part1),
          id.vars = id_columns,
          measure.vars = value_columns,
          variable.name = "Sanger_new_ID",
          value.name = "Methylation_Level",
          verbose = TRUE
        )
        
        melted_part2 <- melt(
          as.data.table(methylation_data_part2),
          id.vars = id_columns,
          measure.vars = value_columns,
          variable.name = "Sanger_new_ID",
          value.name = "Methylation_Level",
          verbose = TRUE
        )
        # Step 5: Concatenate both melted halves into a single long-format table
        meth_merged_long <- rbind(melted_part1, melted_part2)
        
        # Clean up to release memory
        rm( methylation_data_part1, methylation_data_part2,
            melted_part1, melted_part2); gc()
        
        # Merge methylation counts per sample and metadata
        meth_merged_long <- merge(meth_merged_long , sample_data, 
                                  by = "Sanger_new_ID", 
                                  all.x = TRUE)
        
        
        # Remove NA values
        meth_merged_long <- meth_merged_long[!is.na(Methylation_Level), ]
        
        
        file_entry$meth_merged_long  <- meth_merged_long 
      } else {
        warning("Missing or incomplete data for ", file_name)
        file_entry$meth_merged_long  <- NULL
      }
      
      return(file_entry)
    }
  )
}



#------------------------------------------------------
# STEP 4: Calculate R_Squared for all dataframes and mean methylation 
#------------------------------------------------------

for (organ_type_name in names(methylation_data_list)) {
  message("Processing organ: ", organ_type_name)
  
  methylation_data_list[[organ_type_name]] <- imap(
    methylation_data_list[[organ_type_name]],
    function(file_entry, file_name) {
      
      message("Processing file : ", file_name)
      
      if (!is.null(file_entry$meth_merged_long)) {
        df <- file_entry$meth_merged_long
        
        
        # Group data by probe for calculating R-squared and mean methylation
        # Fit separate linear regression models for each probe and extract R-squared val and methylation
        calculated_metrics <-
          df %>%
          group_by(Probe) %>%
          summarize(r_squared = summary(lm(Methylation_Level ~ Age))$r.squared,
                    mean_methylation = mean(Methylation_Level, na.rm = TRUE))
        
        
        
        file_entry$calculated_metrics <- calculated_metrics 
      } else {
        warning("Missing or incomplete data for ", file_name)
        file_entry$calculated_metrics  <- NULL
      }
      
      return(file_entry)
    }
  )
}



#------------------------------------------------------
# STEP 5: Create CpG summary table per organ group  
#------------------------------------------------------


# Ensure meth_merged has 'Chromosome', 'Start', and 'Probe' columns
# Ensure the calculated_metrics_list is named by organ (it is)



for (organ_type_name in names(methylation_data_list)) {
  message("Processing organ: ", organ_type_name)
  
  methylation_data_list[[organ_type_name]] <- imap(
    methylation_data_list[[organ_type_name]],
    function(file_entry, file_name) {
      
      message("Processing file : ", file_name)
      
      if (!is.null(file_entry$calculated_metrics)) {
        df <- file_entry$calculated_metrics
        df1 <- file_entry$methylation_data_filtered 
        
        #Subset original meth_merged for relevant Probes
        organ_df <- df1[df1$Probe %in% df$Probe, ]
        
        # Select one row per Probe to extract genomic coordinates
        coords_df <- organ_df %>%
          dplyr::select(Probe, Chromosome, Start) %>%
          distinct(Probe, .keep_all = TRUE)
        
        # Merge with calculated metrics
        meth_data_cpgs <- coords_df %>%
          left_join(df, by = "Probe") %>%
          dplyr::rename(Position = Start, Mean_Meth = mean_methylation)
        
        #  set row names
        rownames(meth_data_cpgs) <- meth_data_cpgs$Probe
        
        file_entry$meth_data_cpgs <- meth_data_cpgs
      } else {
        warning("Missing or incomplete data for ", file_name)
        file_entry$meth_data_cpgs  <- NULL
      }
      
      return(file_entry)
    }
  )
}




#------------------------------------------------------
# STEP 6: Perform DBSCAN Clustering Across Multiple Chromosomes and Epsilon Radii
#------------------------------------------------------
# This will create a list with multiple dataframes , one for each chromosome, wjere cl;ustering information for each cpg is located


# Define epsilon values and R² thresholds
epses <- c(22500,5000, 3000, 2000, 1500, 1000, 750, 500, 100, 50)
r2_thresholds <- c("nofilter","0.05","0.1", "0.2", "0.3")

# Initialise master list to hold results
clustered_meth_data_by_r2 <- list()


for (organ_type_name in names(methylation_data_list)) {
  message("Processing organ: ", organ_type_name)
  
  methylation_data_list[[organ_type_name]] <- imap(
    methylation_data_list[[organ_type_name]],
    function(file_entry, file_name) {
      
      message("Processing file : ", file_name)
      
      if (!is.null(file_entry$meth_data_cpgs)) {
        df <- file_entry$meth_data_cpgs
        
        # This level of the list will store clustering results for this threshold
        clustered_meth_data_by_r2 <- list()
        
        # Loop over R² thresholds
        for (r2_cutoff in r2_thresholds) {
          
          message(paste("Processing R² threshold:", r2_cutoff))
          
          # Subset data
          if (r2_cutoff == "nofilter"){
            cpg_data <- df 
          } else {
            
            cpg_data <- df %>%
              filter(r_squared >= r2_cutoff)
          }
          
          # Initialise list to hold chromosome-level results
          meth_data_chroms <- list()
          
          # Loop over chromosomes
          for (chrom in levels(as.factor(cpg_data$Chromosome))) {
            
            # Subset to chromosome
            chrom_data <- cpg_data %>% filter(Chromosome == chrom)
            
            # Skip if no data after filtering
            if (nrow(chrom_data) == 0) next
            
            # Apply DBSCAN over all epsilons
            for (id in epses) {
              dbdat <- dbscan(as.matrix(chrom_data$Position), eps = id)
              id_eps <- paste0("eps_", id)
              
              chrom_data[[id_eps]] <- dbdat$cluster
              
              message(paste0(
                ", R² ≥ ", r2_cutoff,
                ", Chromosome = ", chrom,
                ", Eps = ", id))
            }
            
            # Store chromosome-level data
            meth_data_chroms[[chrom]] <- chrom_data
          }
          
          # Combine chromosomes and store in organ-level slot
          clustered_meth_data_by_r2[[as.character(r2_cutoff)]]<-
            do.call(rbind, meth_data_chroms)
          
        }
        
        
        file_entry$clustered_meth_data_by_r2 <- clustered_meth_data_by_r2
      } else {
        warning("Missing or incomplete data for ", file_name)
        file_entry$clustered_meth_data_by_r2  <- list()
      }
      
      return(file_entry)
    }
  )
}
#You should see the following columns:
#"Chrom"     "Position"  "Mean_Meth" "eps_22500" "eps_3000"  "eps_2000"  "eps_1500"  "eps_1000"  "eps_750"   "eps_500"  
# "eps_200"   "eps_50"   



#------------------------------------------------------
# STEP 7: Extract and Summarise DBSCAN Cluster Regions Across Epsilon Thresholds
#------------------------------------------------------
# Extract the information from the meth_data_chroms for each eps value into 1 dataframe & assembling by cluster coordinate

# Final nested list: R² threshold → organ → epsilon summary
cluster_summary_by_r2 <- list()

for (organ_type_name in names(methylation_data_list)) {
  message("Processing organ: ", organ_type_name)
  
  methylation_data_list[[organ_type_name]] <- imap(
    methylation_data_list[[organ_type_name]],
    function(file_entry, file_name) {
      
      message("Processing file : ", file_name)
      
      
      
      if (!is.null(file_entry$clustered_meth_data_by_r2 )) {
        df <- file_entry$clustered_meth_data_by_r2 
        
        # Loop over R² thresholds
        for (r2_cutoff in r2_thresholds) {
          r2_key <- as.character(r2_cutoff)
          cluster_summary_by_r2[[r2_key]] <- list()
          
          meth_data <- df[[r2_key]]
          
          if (is.null(meth_data)) next
          
          setDT(meth_data)
          meth_data$Chromosome <- as.factor(meth_data$Chromosome)
          chrom_levels <- levels(meth_data$Chromosome)
          
          # Initialise list to hold summaries per epsilon
          eps_data <- vector("list", length(epses))
          names(eps_data) <- as.character(epses)
          
          for (id_eps in epses) {
            id_col <- paste0("eps_", id_eps)
            
            # Collect cluster summaries per chromosome
            cluster_chrom_list <- map(chrom_levels, function(chrom) {
              df <- meth_data[Chromosome == chrom, ]
              
              if (!(id_col %in% names(df))) return(NULL)
              
              cluster_ids <- unique(df[[id_col]])
              cluster_ids <- cluster_ids[cluster_ids != 0]  # Remove noise
              
              if (length(cluster_ids) == 0) return(NULL)
              
              # Cluster summaries
              cluster_df <- map_dfr(cluster_ids, function(cluster_id) {
                sub <- df[df[[id_col]] == cluster_id, ]
                if (nrow(sub) == 0) return(NULL)
                
                submin <- min(sub$Position)
                submax <- max(sub$Position)
                size <- submax - submin
                cpgs <- nrow(sub)
                submean <- mean(sub$Mean_Meth, na.rm = TRUE)
                chrCord <- paste0("Chr", chrom, ":", submin, "-", submax)
                
                tibble::tibble(
                  chr = chrom,
                  Start = submin,
                  End = submax,
                  Size = size,
                  CpGs = cpgs,
                  mean_meth = submean,
                  Cluster = cluster_id,
                  Eps = id_eps,
                  .rowname = chrCord
                )
              })
              
              return(cluster_df)
            })
            
            # Combine across chromosomes
            cluster_chrom <- bind_rows(cluster_chrom_list)
            if (!is.null(cluster_chrom)) {
              rownames(cluster_chrom) <- cluster_chrom$.rowname
              cluster_chrom$.rowname <- NULL
            }
            
            eps_data[[as.character(id_eps)]] <- cluster_chrom
          }
          
          cluster_summary_by_r2[[r2_key]]<- eps_data
          
        }
        
        
        
        file_entry$clustered_meth_data_by_r2_final <- cluster_summary_by_r2
      } else {
        warning("Missing or incomplete data for ", file_name)
        file_entry$clustered_meth_data_by_r2_final  <- list()
      }
      
      return(file_entry)
    }
  )
}
#------------------------------------------------------
# STEP 8: Save output files 
#------------------------------------------------------

# save full list 
saveRDS(methylation_data_list, paste0(output_dir,"/DBSCAN_Probe_output_all_list.RDS") )

#This saves each eps as it's own independent text file, which will be used to make clocks

for (organ in names(methylation_data_list)) {
  organ_data <- methylation_data_list[[organ]]
  
  for (file_name in names(organ_data)) {
    file_entry <- organ_data[[file_name]]
    
    # Parse filtering level from filename
    match <- str_match(file_name, "_(min\\d+|nofilter)\\.tsv$")
    filter_level <- ifelse(!is.na(match[, 2]), match[, 2], "unknown_filter")
    
    clustered_data <- file_entry$clustered_meth_data_by_r2_final
    
    if (!is.null(clustered_data)) {
      for (r2_threshold in names(clustered_data)) {
        df <- clustered_data[[r2_threshold]]
        
        for(id_eps in epses){
          print(id_eps)
          df_epse <- df[[as.character(id_eps)]]
          
          if (!is.null(df_epse) && nrow(df_epse) > 0) {
            # Construct output path
            output_dir <- file.path(eps_cluster_dir, organ, filter_level, r2_threshold)
            dir_create(output_dir, recurse = TRUE)
            
            output_path <- file.path(output_dir, paste0(file_path_sans_ext(file_name), "_clustered_eps_", r2_threshold,"_",id_eps, ".tsv"))
            
            write.table(df_epse, file = output_path, sep = "\t", quote = FALSE, row.names = TRUE)
          }
        }
      }
    }
  }
}
