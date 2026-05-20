#!/usr/bin/env Rscript
.libPaths("/home/sebin595/R/MaAsLin2/4.4")
library(vegan)
library(dplyr)
library(ggplot2)
library(tidyr)

# ==========================================
# 1. SETUP & DATA LOADING
# ==========================================

# Load data
bacteria_matrix <- read.delim("./01_Processed_Data/bacteria_matrix_filtered.tsv", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
fungi_matrix    <- read.delim("./01_Processed_Data/fungi_matrix_filtered.tsv", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
virus_matrix    <- read.delim("./01_Processed_Data/virus_matrix_filtered.tsv", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
metadata        <- read.delim("./01_Processed_Data/cleaned_metadata_RA.tsv", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)

# Clean Metadata
metadata$Smoking_Status <- ifelse(metadata$Smoking_Status == "Never_Smoker", 1,
                                  ifelse(metadata$Smoking_Status == "Former_Smoker", 0,
                                         ifelse(metadata$Smoking_Status == "Current_Smoker", -1, NA)))
metadata$Sex            <- ifelse(metadata$Sex == "F", 1, ifelse(metadata$Sex == "M", 0, NA))
metadata$Alcohol_Use    <- ifelse(metadata$Alcohol_Use == "No_Alcohol", 1, ifelse(metadata$Alcohol_Use == "Alcohol_User", 0, NA))
metadata$Probiotics_Use <- ifelse(metadata$Probiotics_Use == "No", 1, ifelse(metadata$Probiotics_Use == "Yes", 0, NA))
metadata$Steroid        <- ifelse(metadata$Steroid == "no", 1, ifelse(metadata$Steroid == "Solondo", 0, NA))
metadata$NSAIDs         <- ifelse(metadata$NSAIDs == "No_NSAIDs", 1, ifelse(metadata$NSAIDs == "NSAIDs_User", 0, NA))

# Define columns
metadata_columns <- c(
  "Age", "Sex", "Height", "Weight", "BMI", "Alcohol_Use",
  "Smoking_Status", "Probiotics_Use",
  "DAS_28_ESR", "CDAI", "SDAI",
  "TJC.0.28", "SJC.0.28", "PtVAS", "PhVAS",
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
  
  # Subset the matrix to common samples
  mat_subset      <- current_matrix[common_samples, ]
  
  # --- NEW STEP: Total Sum Scaling (TSS) ---
  # This converts raw counts to relative abundance (row sums = 1)
  mat_subset_norm <- vegan::decostand(mat_subset, method = "total")
  
  meta_subset     <- metadata[common_samples, ]
  
  # Calculate Bray-Curtis distance on the NORMALIZED matrix
  distance_matrix <- vegan::vegdist(mat_subset_norm, method = "bray")
  
  for (col in metadata_columns) {
    if (!col %in% colnames(meta_subset)) next
    metadata_vector <- meta_subset[[col]]
    
    # Filter for missing data
    if (sum(is.na(metadata_vector)) > (0.5 * length(metadata_vector))) next
    
    valid_idx <- !is.na(metadata_vector)
    if (sum(valid_idx) < 3) next
    
    dist_subset <- as.dist(as.matrix(distance_matrix)[valid_idx, valid_idx])
    vec_subset  <- metadata_vector[valid_idx]
    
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
# 3–5. PREPARE DATA + PLOTTING
# ==========================================

# Make sure output directory exists
dir.create("./03_Output_Figures", recursive = TRUE, showWarnings = FALSE)

if (!is.null(combined_df) && nrow(combined_df) > 0) {
  
  # A. Add Category Column
  combined_df <- combined_df %>%
    mutate(
      Type  = if_else(column %in% non_clinical_list, "Non-Clinical", "Clinical"),
      stars = if_else(!is.na(p_value) & p_value < 0.05, "*", "")
    )
  
  # B. Define a stable sorting order based on Bacteria R^2
  bacteria_order <- combined_df %>%
    filter(dataset == "Bacteria") %>%
    group_by(column) %>%
    summarise(bact_r2 = max(r_squared, na.rm = TRUE), .groups = "drop") %>%
    arrange(bact_r2) %>%
    pull(column)
  
  all_cols     <- unique(combined_df$column)
  missing_cols <- setdiff(all_cols, bacteria_order)
  
  # Final order: keep "missing-from-bacteria" first, then bacteria-sorted
  final_order <- c(missing_cols, bacteria_order)
  
  combined_df <- combined_df %>%
    mutate(column = factor(column, levels = final_order))
  
  # C. Define Plotting Function
  plot_grouped_results <- function(data_subset, plot_title, filename,
                                   palette = c("Bacteria" = "#E41A1C", "Fungi" = "#377EB8", "Virus" = "#4DAF4A"),
                                   base_size = 8,
                                   width_per_var = 0.325, # Adjusted for height
                                   fixed_height = 3.5) {
    
    data_subset <- droplevels(data_subset)
    
    n_vars <- length(levels(data_subset$column))
    
    # Calculate dynamic height because of coord_flip
    height <- fixed_height
    dynamic_width  <- (n_vars * width_per_var)
    
    y_max <- max(data_subset$r_squared, na.rm = TRUE)
    y_max <- ifelse(is.finite(y_max) && y_max > 0, y_max * 1.18, 1)
    
    dodge <- position_dodge(width = 0.65)
    
    p <- ggplot(data_subset, aes(x = column, y = r_squared, fill = dataset)) +
      geom_col(position = dodge, width = 0.55, color = "black", linewidth = 0.15) +
      geom_text(
        data = subset(data_subset, stars == "*"),
        aes(label = stars, group = dataset),
        position = dodge,
        vjust = -0.4,
        size = 3.2,
        color = "black"
      ) +
      coord_flip() +
      scale_fill_manual(values = palette, drop = FALSE) +
      labs(
        title = plot_title,
        x = "Metadata Variable",
        y = expression(R^2 ~ "(%)"),
        fill = "Dataset"
      ) +
      coord_cartesian(ylim = c(0, y_max), clip = "off") +
      theme_minimal(base_size = base_size) +
      theme(
        legend.position = "bottom",
        legend.title = element_text(size = base_size - 1),
        legend.text  = element_text(size = base_size - 2),
        legend.key.size = grid::unit(0.38, "cm"),
        axis.text.y = element_text(size = base_size - 2, hjust = 1, vjust = 0.5),
        axis.text.x = element_text(size = base_size - 2, angle = 315, hjust = 0),
        plot.title  = element_text(face = "bold", size = base_size),
        axis.line.x = element_line(color = "black", linewidth = 0.4),
        axis.line.y = element_line(color = "black", linewidth = 0.4),
        plot.margin = margin(5.5, 14, 5.5, 5.5)
      )
    
    ggsave(filename, plot = p, width = dynamic_width, height = height,
           limitsize = FALSE, device = cairo_pdf)
    
    message("Saved: ", filename)
    return(p)
  }
  
  # D. Generate the two plots
  clinical_data <- combined_df %>% filter(Type == "Clinical")
  if (nrow(clinical_data) > 0) {
    plot_grouped_results(
      clinical_data,
      "PERMANOVA R²: Clinical Variables (Sorted by Bacteria)",
      "./03_Output_Figures/Figure_2E.pdf"
    )
  }
  
  non_clinical_data <- combined_df %>% filter(Type == "Non-Clinical")
  if (nrow(non_clinical_data) > 0) {
    plot_grouped_results(
      non_clinical_data,
      "PERMANOVA R²: Non-Clinical Variables (Sorted by Bacteria)",
      "./03_Output_Figures/Figure_2D.pdf"
    )
  }
  
} else {
  message("No results generated.")
}