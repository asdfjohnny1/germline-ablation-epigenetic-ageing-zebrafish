library(readr)


# Function to process each trajectory file
process_trajectory <- function(file_path) {
  # Read the CSV file
  data <- read_csv(file_path)
  
  # Re-naming columns
  names <- names(data)
  names <- gsub("x", "xFish", names)
  names <- gsub("y", "yFish", names)
  names(data) <- names
  
  # Calculate NA counts
  count_na <- function(column) {
    sum(is.na(column))
  }
  
  na_counts <- as.data.frame(sapply(data, count_na))
  
  # Calculate used frames without NA's
  calculate_total_row_without_na <- function(data_frame) {
    total_per_column <- apply(data_frame, 2, function(col) sum(!is.na(col)))
    return(total_per_column)
  }
  
  used_frames <- calculate_total_row_without_na(data)
  
  # Calculate hypotenuse distance in pixels
  ###calculate hyppothenus -We can use Pythagoras formula to calculate the distance the fish swim between each two coordinates.
  
  
  calculate_pythagorean_hypotenuse_pairs <- function(data_frame) {
    num_columns <- ncol(data_frame)
    
    # Initialize an empty list to store the hypotenuses
    hypotenuses_list <- list()
    
    # Iterate through each pair of adjacent columns
    for (i in seq(1, num_columns, 2)) {
      col1 <- data_frame[[i]]
      col2 <- data_frame[[i + 1]]
      
      # Initialize a vector to store the hypotenuses for this pair of columns
      hypotenuses <- numeric(length(col1))
      
      # Iterate through each pair of rows
      for (j in 2:length(col1)) {
        hypotenuses[j] <- sqrt((col1[j] - col1[j-1])^2 + (col2[j] - col2[j-1])^2)
      }
      
      # Append the hypotenuses to the list
      hypotenuses_list[[i]] <- hypotenuses
    }
    
    # Combine the hypotenuses into a data frame
    hypotenuses_df <- do.call(cbind, hypotenuses_list)
    
    # Set column names for the resulting data frame
    colnames(hypotenuses_df) <- paste0("Hypotenuse_", seq(1, num_columns, 2))
    
    return(hypotenuses_df)
  }
  
  hypothenuse_distance_pixels <- calculate_pythagorean_hypotenuse_pairs(data)
  
  output_directory <- "~/Library/CloudStorage/OneDrive-UniversityofEastAnglia/PhD/PhD experiments/Experiments/Epigenetic Clock/Longitudinal/Epigenetic_clock_videos//Results"
  file_name.h <- sub(".csv", "_hypothenuse.csv", basename(file_path))
  full_file_path.h <- file.path(output_directory, file_name.h)
  write.csv(hypothenuse_distance_pixels, file = full_file_path.h, row.names = FALSE)
  
  # Create the results dataframe
  results <- as.data.frame(na_counts)
  names(results) <- "na_frames"
  results$used_frames <- used_frames
  
  # Calculate time per second
  results$time_s <- results$used_frames / 30
  
  # Calculate distance traveled in pixels
  calculate_sum_per_column <- function(data_frame) {
    column_sums <- numeric(ncol(data_frame))
    for (i in 1:ncol(data_frame)) {
      column <- data_frame[[i]]
      column_sums[i] <- sum(column, na.rm = TRUE)
    }
    return(column_sums)
  }
  
  distance_pixels <- calculate_sum_per_column(as.data.frame(hypothenuse_distance_pixels))
  
  
  # Add distance in pixels
  results$distance_pixels <- distance_pixels
  
  # Calculate distance in mm
  results$distance_mm <- results$distance_pixels / 3
  
  # Calculate speed in mm per second
  results$speed_mm_per_seconds <- results$distance_mm / results$time_s
  
  # add some metadata 
  results$ID <- rownames(results)
  
  return(results)
  
  
}

# Set the working directory
setwd("~/Library/CloudStorage/OneDrive-UniversityofEastAnglia/PhD/PhD experiments/Experiments/Epigenetic Clock/Longitudinal/Epigenetic_clock_videos/Data")

# Get a list of trajectory files
trajectories.list <- list.files(pattern = "*.csv")



# Set the desired directory to save the files
output_directory <- "~/Library/CloudStorage/OneDrive-UniversityofEastAnglia/PhD/PhD experiments/Experiments/Epigenetic Clock/Longitudinal/Epigenetic_clock_videos/Results"

# Process each trajectory file and save results to CSV
for (file_path in trajectories.list) {
  # Process the trajectory and get results
  results <- process_trajectory(file_path)
  
  # Extract the file name for CSV naming
  file_name <- sub(".csv", "_GA.csv", basename(file_path))
  
  # Create the full path for saving the file
  full_file_path <- file.path(output_directory, file_name)
  
  # Save DataFrame to CSV
  write.csv(results, file = full_file_path, row.names = FALSE)
  
}


##########################################################################################################################################MAKING GRAPHS

# Set the working directory
setwd("~/Library/CloudStorage/OneDrive-UniversityofEastAnglia/PhD/PhD experiments/Experiments/Epigenetic Clock/Longitudinal/Epigenetic_clock_videos/Results")

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)  
library(shades)
library(RColorBrewer)
library(ggbeeswarm)
#devtools::install_github("psyteachr/introdataviz")
library(introdataviz)
library(ggpubr)
library(colorspace)
results.list<- list.files(pattern = "*.csv")
data <- lapply(results.list, read_csv)
names(data) <-results.list

# Extract "Block" and "Treatment" from the data frame names
merged_data <- bind_rows(data, .id = "data_frame_name") %>%
  mutate(data_frame_name = sub("(.csv)$", "", data_frame_name)) %>%
  separate(data_frame_name, into = c("Treatment","Treatment_fish","Fish_ID"), sep = "_")

#removing duplicate rows 
merged_data <- merged_data  %>%
  distinct(Fish_ID, .keep_all = TRUE)

#replace GA_with DND_1
 merged_data$Treatment[merged_data$Treatment == "GA"] <- "DND_1"



#pal <- colorRampPalette(c("#68627D", "#809A9B","#DCB979","#CB8B5B", "#6F93AE"))

okabe_ito <- c(
  "#E69F00", "#56B4E9", "#009E73", "#F0E442",
  "#0072B2", "#D55E00"
)
okabe_ito_faded <- desaturate(okabe_ito, amount = 0.3)
okabe_ito_palette <- colorRampPalette(okabe_ito_faded)



#plain confidence intervals

merged_data%>%
  ggplot(mapping=aes(y =distance_mm, x =factor(Treatment, levels = c("WT","DND_1")),  colour = Treatment))+
  geom_jitter(aes(shape = Treatment, color = Treatment), position = position_jitter(0.2),size = 3, alpha = 0.2, show.legend = FALSE) +
  stat_summary(aes(color = Treatment),fun.data="mean_se", geom = "errorbar",size = 0.8,width = 0.08 )+
  stat_summary(fun = mean, geom = 'point', size = 1, alpha = 1) +
  labs( color=NULL,y = "Total distance (mm)", x = "Treatment")+
  theme_classic2()+
  scale_colour_manual(values = okabe_ito_palette(5))

#half violin 
merged_data%>%
  ggplot(mapping=aes(y =distance_mm, x =factor(Treatment, levels = c("WT","DND_1")),  fill = Treatment, colour = Treatment))+
  geom_jitter(aes(shape = Treatment, color = Treatment), position = position_jitter(0.2),size = 3, alpha = 0.1, show.legend = FALSE) +
  introdataviz::geom_split_violin(alpha = .3, trim = FALSE) +
  stat_summary(fun.data = "mean_se", geom = "errorbar",size = 0.7,width = 0.08,)+
  stat_summary(fun = mean, geom = 'point', size = 1, alpha = 1) +
  scale_x_discrete(name = "Treatment") +
  scale_y_continuous(name = "Total distance (mm)") +
  scale_fill_manual(values = okabe_ito_palette(5))+
  scale_colour_manual(values = okabe_ito_palette(5))+
  theme_classic2()


#rain 
rain_height <- .1

merged_data%>%
  ggplot(mapping=aes(y=distance_mm, x="",  fill = Treatment,colour=Treatment))+
  # clouds
  introdataviz::geom_flat_violin(trim=FALSE, alpha = 0.4,
                                 position = position_nudge(x = rain_height+.05)) +
  # rain
  geom_jitter(aes(shape = Treatment, color = Treatment),size = 2, alpha = .5, show.legend = FALSE, 
              position = position_jitter(width = rain_height, height = 0)) +
  # boxplots
  geom_boxplot(width = rain_height, alpha = 0.4, show.legend = FALSE, 
               outlier.shape = NA,
               position = position_nudge(x = -rain_height*2)) +
  # mean and SE point in the cloud
  stat_summary(fun.data = "mean_se", geom = "errorbar",size = 0.8,width = 0.05,mapping = aes(color = Treatment), show.legend = FALSE,
               position = position_nudge(x = rain_height * 3))+
  stat_summary(fun = mean, geom = 'point', size = 1.5, alpha = 1,mapping = aes(color = Treatment), show.legend = FALSE,
               position = position_nudge(x = rain_height * 3)) +
  scale_y_continuous(name = "Total Distance (mm)")+
  coord_flip() +
  scale_fill_manual(values = okabe_ito_palette(5))+
  scale_colour_manual(values = okabe_ito_palette(5))+
  theme_classic2()

################## SPEED
merged_data%>%
  ggplot(mapping=aes(y =speed_mm_per_seconds, x =factor(Treatment, levels = c("WT","DND_1")),  colour = Treatment))+
  geom_jitter(aes(shape = Treatment, color = Treatment), position = position_jitter(0.2),size = 3, alpha = 0.2, show.legend = FALSE) +
  stat_summary(aes(color = Treatment),fun.data="mean_se", geom = "errorbar",size = 0.8,width = 0.1 )+
  stat_summary(fun = mean, geom = 'point', size = 1.5, alpha = 1) +
  labs( color=NULL,y = "Speed (mm/s)", x = "Treatment")+
  scale_colour_manual(values = okabe_ito_palette(5))+
  theme_classic2()

#half violin 
merged_data%>%
  ggplot(mapping=aes(y =speed_mm_per_seconds, x =factor(Treatment, levels = c("WT","DND_1")),  fill = Treatment, colour = Treatment))+
  geom_jitter(aes(shape = Treatment, color = Treatment), position = position_jitter(0.2),size = 3, alpha = 0.2, show.legend = FALSE) +
  introdataviz::geom_split_violin(alpha = .3, trim = FALSE) +
  stat_summary(fun.data = "mean_se", geom = "errorbar",size = 0.8,width = 0.1,)+
  stat_summary(fun = mean, geom = 'point', size = 1.5, alpha = 1) +
  scale_x_discrete(name = "Treatment") +
  scale_y_continuous(name = "Speed (mm/s)") +
  scale_fill_manual(values = okabe_ito_palette(5))+
  scale_colour_manual(values = okabe_ito_palette(5))+
  theme_classic2()

#rain 
rain_height <- .1

merged_data%>%
  ggplot(mapping=aes(y=speed_mm_per_seconds, x="",  fill = Treatment,colour=Treatment))+
  # clouds
  introdataviz::geom_flat_violin(trim=FALSE, alpha = 0.4,
                                 position = position_nudge(x = rain_height+.05)) +
  # rain
  geom_jitter(aes(shape = Treatment, color = Treatment),size = 2, alpha = .5, show.legend = FALSE, 
              position = position_jitter(width = rain_height, height = 0)) +
  # boxplots
  geom_boxplot(width = rain_height, alpha = 0.4, show.legend = FALSE, 
               outlier.shape = NA,
               position = position_nudge(x = -rain_height*2)) +
  # mean and SE point in the cloud
  stat_summary(fun.data = "mean_se", geom = "errorbar",size = 0.8,width = 0.05,mapping = aes(color = Treatment), show.legend = FALSE,
               position = position_nudge(x = rain_height * 3))+
  stat_summary(fun = mean, geom = 'point', size = 1.5, alpha = 1,mapping = aes(color = Treatment), show.legend = FALSE,
               position = position_nudge(x = rain_height * 3)) +
  scale_y_continuous(name = "Speed (mm/s)")+
  coord_flip() +
  scale_fill_manual(values = okabe_ito_palette(5))+
  scale_colour_manual(values = okabe_ito_palette(5))+
  theme_classic2()


##########################################################################################################################################MODELS

library(lme4)
library(car)
library(emmeans) 
library(influence.ME) # Influence diagnostics

## -----------------------------
## 0. adding information for the model 
## -----------------------------
#creating new variable unique ID
merged_data$observation <- 1:nrow(merged_data)

#adding recording times 
merged_data$time_collected <- c(9.45,10.00,10.18,10.58,11.14,11.31,12.03,13.28,13.45,14.02,14.19,14.36,14.54,15.12,15.30,16.25,16.43,17.00,17.17,10.58,11.16,11.33,11.50,12.07,12.24,13.56,14.13,14.20,14.46)
#adding days of recordings 
merged_data$collection_day <- "1.11.23"  # Initialize all rows to 2
merged_data$collection_day[1:20] <- "30.10.23"


## -----------------------------
## 1. Full model specification
## -----------------------------
model_full <- lm(
  distance_mm ~ Treatment + speed_mm_per_seconds,
  data = merged_data
)

## -----------------------------
## 2. Model diagnostics
## -----------------------------

# Residuals vs fitted
plot(model_full)  

# QQ plot for residuals
qqnorm(resid(model_full))
qqline(resid(model_full))

## -----------------------------
## 3. Model summary & Type III ANOVA
## -----------------------------
summary(model_full)
Anova(model_full, type = "III")

## -----------------------------
## 5. Optional: Model comparison
##    Compare with a reduced model without speed
## -----------------------------
model_nospeed <- lm(
  distance_mm ~ Treatment,
  data = merged_data,
  na.action = na.omit
)

anova(model_full, model_nospeed)  # LRT for effect of speed
summary(model_nospeed )
Anova(model_nospeed , type = "III")



#
#
model_speed <- lm(
  speed_mm_per_seconds ~ Treatment,
  data = merged_data,
  na.action = na.omit
)


anova(modelspeed,modelspeed.1)
anova(modelspeed.2,modelspeed.1)



#looking at output
summary(model_speed )
Anova(model_speed , Type = "III") #there is a significant difference 
