#!/usr/bin/env Rscript
library(vegan)
library(dplyr)
library(ggplot2)
library(tidyr) 

# ==========================================
# 1. SETUP & DATA LOADING
# ==========================================

# Load data
bacteria_matrix <- read.delim("./99_Original_Data/bacteria_final_normalized_count.tsv", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
fungi_matrix <- read.delim("./99_Original_Data/fungi_final_normalized_count.tsv", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
virus_matrix <- read.delim("./99_Original_Data/virus_final_normalized_count.tsv", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
metadata <- read.delim("./01_Processed_Data/cleaned_metadata.tsv", sep = "\t", header = TRUE, row.names = 2, check.names = FALSE)
# Preprocess matrices
bacteria_matrix <- t(bacteria_matrix)
virus_matrix <- t(virus_matrix)
# change fungi matrix rownames
rownames(fungi_matrix) <- gsub("_bracken", "", rownames(fungi_matrix))
# fillna for virus matrix
virus_matrix[is.na(virus_matrix)] <- 0 
# Calculate relative abundance for bacteria, virus and fungi matrices
bacteria_matrix <- bacteria_matrix / rowSums(bacteria_matrix)
fungi_matrix <- fungi_matrix / rowSums(fungi_matrix)
virus_matrix <- virus_matrix / rowSums(virus_matrix)
# Clean Metadata
metadata$Smoking_Status <- ifelse(metadata$Smoking_Status == "Never_Smoker", 1,
                                  ifelse(metadata$Smoking_Status == "Former_Smoker", 0,
                                         ifelse(metadata$Smoking_Status == "Current_Smoker", -1, NA)))
metadata$Sex <- ifelse(metadata$Sex == "F", 1, ifelse(metadata$Sex == "M", 0, NA))
metadata$Alcohol_Use <- ifelse(metadata$Alcohol_Use == "No_Alcohol", 1, ifelse(metadata$Alcohol_Use == "Alcohol_User", 0, NA))
metadata$Probiotics_Use <- ifelse(metadata$Probiotics_Use == "No", 1, ifelse(metadata$Probiotics_Use == "Yes", 0, NA))
metadata$Steroid <- ifelse(metadata$Steroid == "no", 1, ifelse(metadata$Steroid == "Solondo", 0, NA))
metadata$NSAIDs <- ifelse(metadata$NSAIDs == "No_NSAIDs", 1, ifelse(metadata$NSAIDs == "NSAIDs_User", 0, NA))

# Define columns
metadata_columns <- c(
  "Age", "Sex", "Height", "Weight", "BMI", "Alcohol_Use",
  "Smoking_Status", "Probiotics_Use",
  "ESR", "CRP", "WBC", "Plt",
  "RF", "Anti_ccp", "Steroid", "NSAIDs"
)

non_clinical_list <- c("Age", "Sex", "Height", "Weight", "BMI", "Alcohol_Use",
                       "Smoking_Status", "Probiotics_Use", "Steroid", "NSAIDs")

data_list <- list("Bacteria" = bacteria_matrix, "Fungi" = fungi_matrix, "Virus" = virus_matrix)

# ==========================================
# 2. CALCULATION LOOP
# ==========================================
# We collect ALL results into one list first
all_results_list <- list()

for (dataset_name in names(data_list)) {
  cat(paste0("Processing: ", dataset_name, "...\n"))
  
  current_matrix <- data_list[[dataset_name]]
  common_samples <- intersect(rownames(current_matrix), rownames(metadata))
  
  if (length(common_samples) == 0) next
  
  mat_subset <- current_matrix[common_samples, ]
  meta_subset <- metadata[common_samples, ]
  distance_matrix <- vegan::vegdist(mat_subset, method = "bray")
  
  for (col in metadata_columns) {
    if (!col %in% colnames(meta_subset)) next
    metadata_vector <- meta_subset[[col]]
    
    if (sum(is.na(metadata_vector)) > (0.5 * length(metadata_vector))) next 
    
    valid_idx <- !is.na(metadata_vector)
    if(sum(valid_idx) < 3) next 
    
    dist_subset <- as.dist(as.matrix(distance_matrix)[valid_idx, valid_idx])
    vec_subset <- metadata_vector[valid_idx]
    
    set.seed(123)
    result <- tryCatch({
      adonis2(dist_subset ~ vec_subset, permutations = 999)
    }, error = function(e) return(NULL))
    
    if (!is.null(result)) {
      # Add result to list
      all_results_list[[length(all_results_list) + 1]] <- data.frame(
        column = col,
        p_value = result$`Pr(>F)`[1],
        r_squared = result$R2[1] * 100,
        dataset = dataset_name,
        stringsAsFactors = FALSE
      )
    }
  }
}

# Combine all results into one master Data Frame
combined_df <- do.call(rbind, all_results_list)

# ==========================================
# 3. PREPARE DATA FOR PLOTTING
# ==========================================

if (!is.null(combined_df) && nrow(combined_df) > 0) {
  
  # A. Add Category Column
  combined_df$Type <- ifelse(combined_df$column %in% non_clinical_list, "Non-Clinical", "Clinical")
  
  # B. Create Sorting Order based on BACTERIA R^2
  # 1. Extract Bacteria rows
  bacteria_order <- combined_df %>%
    filter(dataset == "Bacteria") %>%
    arrange(r_squared) %>% # Sort ascending (for coord_flip)
    pull(column)
  
  # 2. Identify any columns that might have stats for Fungi/Virus but failed for Bacteria
  #    and append them to the end so they don't disappear
  missing_cols <- setdiff(unique(combined_df$column), bacteria_order)
  final_order <- c(missing_cols, bacteria_order)
  
  # 3. Apply the Factor level to the main dataframe
  combined_df$column <- factor(combined_df$column, levels = final_order)
  
  # C. Create Star Label column
  combined_df$stars <- ifelse(combined_df$p_value < 0.05, "*", "")
  
  # ==========================================
  # 4. PLOTTING FUNCTION
  # ==========================================
  
  plot_grouped_results <- function(data_subset, plot_title, filename) {
    
    # Dynamic height calculation
    dynamic_height <- 2 + (length(unique(data_subset$column)) * 0.6)
    
    p <- ggplot(data_subset, aes(x = column, y = r_squared, fill = dataset)) +
      # Grouped bars (side by side)
      geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
      
      # Flip coordinates so vars are on Y axis
      coord_flip() +
      
      # Add Stars (must use group=dataset and position_dodge to align with bars)
      geom_text(aes(label = stars, group = dataset), 
                position = position_dodge(width = 0.8), 
                hjust = -0.2, vjust = 0.8, size = 5, color = "black") +
      
      # Custom Colors
      scale_fill_manual(values = c("Bacteria" = "#E41A1C", "Fungi" = "#377EB8", "Virus" = "#4DAF4A")) +
      
      labs(title = plot_title,
           x = "Metadata Variable",
           y = "R² (%)",
           fill = "Dataset") +
      
      theme_minimal() +
      theme(
        axis.text.y = element_text(size = 11, face = "bold"),
        legend.position = "bottom"
      ) +
      # Add enough space at the top (right in coord_flip) for the stars
      ylim(0, max(data_subset$r_squared) * 1.15)
    
    ggsave(filename, plot = p, width = 8, height = dynamic_height, limitsize = FALSE)
    print(paste("Saved:", filename))
  }
  
  # ==========================================
  # 5. GENERATE THE TWO PLOTS
  # ==========================================
  
  # 1. Clinical Plot
  clinical_data <- combined_df %>% filter(Type == "Clinical")
  if (nrow(clinical_data) > 0) {
    plot_grouped_results(clinical_data, 
                         "PERMANOVA R²: Clinical Variables (Sorted by Bacteria)", 
                         "./03_Output_Figures/1-D_permanova_combined_Clinical.png")
  }
  
  # 2. Non-Clinical Plot
  non_clinical_data <- combined_df %>% filter(Type == "Non-Clinical")
  if (nrow(non_clinical_data) > 0) {
    plot_grouped_results(non_clinical_data, 
                         "PERMANOVA R²: Non-Clinical Variables (Sorted by Bacteria)", 
                         "./03_Output_Figures/1-D_permanova_combined_NonClinical.png")
  }
  
} else {
  print("No results generated.")
}
