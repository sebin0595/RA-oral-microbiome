#!/usr/bin/env Rscript
library(vegan)
library(dplyr)
library(ggplot2)
library(tidyr)

# 1. DATA LOADING ---------------------------------------------------------

pathway_matrix <- read.delim(
  "./99_Original_Data/pathabundance_merged_filtered_final.tsv",
  sep = "\t", header = TRUE, row.names = 1, check.names = FALSE
)

metadata <- read.delim(
  "./01_Processed_Data/cleaned_metadata_RA.tsv",
  sep = "\t", header = TRUE, row.names = 1, check.names = FALSE
)

# preprocessing 1: remove '_Abundance' suffix and transpose
colnames(pathway_matrix) <- sub("_Abundance$", "", colnames(pathway_matrix))
pathway_matrix <- t(pathway_matrix)
pathway_matrix <- pathway_matrix[rownames(metadata), , drop = FALSE]
# preprocessing 2: convert to relative abundance
pathway_matrix <- pathway_matrix / rowSums(pathway_matrix)
# 2. METADATA RECODING ----------------------------------------------------

metadata$Smoking_Status <- ifelse(metadata$Smoking_Status == "Never_Smoker", 1,
                           ifelse(metadata$Smoking_Status == "Former_Smoker", 0,
                           ifelse(metadata$Smoking_Status == "Current_Smoker", -1, NA)))
metadata$Sex           <- ifelse(metadata$Sex == "F", 1,
                           ifelse(metadata$Sex == "M", 0, NA))
metadata$Alcohol_Use   <- ifelse(metadata$Alcohol_Use == "No_Alcohol", 1,
                           ifelse(metadata$Alcohol_Use == "Alcohol_User", 0, NA))
metadata$Probiotics_Use <- ifelse(metadata$Probiotics_Use == "No", 1,
                            ifelse(metadata$Probiotics_Use == "Yes", 0, NA))
metadata$Steroid       <- ifelse(metadata$Steroid == "no", 1,
                           ifelse(metadata$Steroid == "Solondo", 0, NA))
metadata$NSAIDs        <- ifelse(metadata$NSAIDs == "No_NSAIDs", 1,
                           ifelse(metadata$NSAIDs == "NSAIDs_User", 0, NA))

metadata_columns <- c(
  "Age", "Sex","Height", "Weight", "BMI", "Alcohol_Use",
  "Smoking_Status", "Probiotics_Use",
  "DAS_28_ESR", "CDAI", "SDAI",
  "TJC.0.28", "SJC.0.28", "PtVAS", "PhVAS",
  "ESR", "CRP", "WBC", "Plt",
  "RF", "Anti_ccp", "Steroid", "NSAIDs"
)

non_clinical_list <- c(
  "Age", "Sex", "Height", "Weight", "BMI", "Alcohol_Use",
  "Smoking_Status", "Probiotics_Use", "Steroid", "NSAIDs"
)

# 3. PERMANOVA FOR SINGLE MATRIX -----------------------------------------

cat("Processing: Pathway...\n")

common_samples <- intersect(rownames(pathway_matrix), rownames(metadata))
if (length(common_samples) == 0) {
  stop("No overlapping samples between pathway_matrix and metadata.")
}

mat_subset  <- pathway_matrix[common_samples, ]
meta_subset <- metadata[common_samples, ]

# Bray–Curtis distance
distance_matrix <- vegan::vegdist(mat_subset, method = "bray")  # [web:47][web:48]

all_results_list <- list()

for (col in metadata_columns) {
  if (!col %in% colnames(meta_subset)) next
  
  metadata_vector <- meta_subset[[col]]
  
  # Skip if too many NAs
  if (sum(is.na(metadata_vector)) > 0.5 * length(metadata_vector)) next
  
  valid_idx <- !is.na(metadata_vector)
  if (sum(valid_idx) < 3) next
  
  dist_subset <- as.dist(as.matrix(distance_matrix)[valid_idx, valid_idx])
  vec_subset  <- metadata_vector[valid_idx]
  
  set.seed(123)
  result <- tryCatch({
    adonis2(dist_subset ~ vec_subset, permutations = 999)  # [web:42][web:48]
  }, error = function(e) NULL)
  
  if (!is.null(result)) {
    all_results_list[[length(all_results_list) + 1]] <- data.frame(
      column   = col,
      p_value  = result$`Pr(>F)`[1],
      r_squared = result$R2[1] * 100,   # % R² [web:56]
      dataset  = "Pathway",
      stringsAsFactors = FALSE
    )
  }
}

if (length(all_results_list) == 0) {
  stop("No PERMANOVA results generated.")
}

combined_df <- do.call(rbind, all_results_list)

# 4. PREPARE DATA FOR PLOTTING -------------------------------------------

combined_df$Type <- ifelse(combined_df$column %in% non_clinical_list,
                           "Non-Clinical", "Clinical")

# Order variables by R² (Pathway only)
pathway_order <- combined_df %>%
  arrange(r_squared) %>%
  pull(column)

combined_df$column <- factor(combined_df$column, levels = pathway_order)

combined_df$stars <- ifelse(combined_df$p_value < 0.05, "*", "")

# 5. PLOTTING FUNCTION (SINGLE DATASET) ----------------------------------

plot_results <- function(data_subset, plot_title, filename) {
  dynamic_height <- 2 + (length(unique(data_subset$column)) * 0.6)
  
  p <- ggplot(data_subset, aes(x = column, y = r_squared, fill = dataset)) +
    geom_col(width = 0.7) +                       # single dataset -> no dodge needed [web:46]  
    coord_flip() +
    geom_text(aes(label = stars),
              hjust = -0.2, vjust = 0.8, size = 5, color = "black") +
    scale_fill_manual(values = c("Pathway" = "#E41A1C")) +
    labs(
      title = plot_title,
      x = "Metadata Variable",
      y = "R² (%)",
      fill = "Dataset"
    ) +
    theme_minimal() +
    theme(
      axis.text.y = element_text(size = 11, face = "bold"),
      legend.position = "bottom"
    ) +
    ylim(0, max(data_subset$r_squared) * 1.15)
  
  ggsave(filename, plot = p, width = 5, height = dynamic_height, limitsize = FALSE)
  message("Saved: ", filename)
}

# 6. GENERATE CLINICAL & NON-CLINICAL PLOTS -------------------------------

clinical_data <- combined_df %>% filter(Type == "Clinical")
if (nrow(clinical_data) > 0) {
  plot_results(
    clinical_data,
    "PERMANOVA R²: Clinical Variables (Pathway)",
    "./03_Output_Figures/4-C_permanova_Pathway_Clinical.png"
  )
}

non_clinical_data <- combined_df %>% filter(Type == "Non-Clinical")
if (nrow(non_clinical_data) > 0) {
  plot_results(
    non_clinical_data,
    "PERMANOVA R²: Non-Clinical Variables (Pathway)",
    "./03_Output_Figures/4-C_permanova_Pathway_NonClinical.png"
  )
}


