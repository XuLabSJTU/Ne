# Load necessary libraries
library(readxl)
library(dplyr)
library(ppcor)
library(ape)
library(geiger)
library(treeplyr)
library(caper)
library(tidyverse)

# --- Define a reusable function for Analysis ---
# This avoids repetitive code for ATS, APA, and AS datasets
analyze_diversity <- function(file_path, focal_var = "Ne") {
  
  message(paste("### Processing Dataset:", file_path, "###"))
  
  # 1. Data Import and Pre-processing
  df <- read_excel(file_path) %>%
    mutate(
      Gsize = as.numeric(Gsize),
      # Calculate biological complexity (Non-repetitive genome size)
      complexity = Gsize * (1 - RePercent)
    ) %>%
    # Filter for specific tissues (Brain/Head)
    filter(tissue %in% c("brain", "head"))
  
  # 2. Filter out invalid values for the focal variable (Ne or dNdS)
  # Uses rlang to handle dynamic column names
  df_filtered <- df %>% filter(!!sym(focal_var) > 0)
  
  # 3. Partial Correlation (Spearman)
  # Controlling for complexity and Genome Size
  pcor_res <- pcor.test(
    df_filtered$Bmean, 
    df_filtered[[focal_var]], 
    df_filtered[, c("complexity", "Gsize")], 
    method = "spearman"
  )
  print("--- Partial Correlation Results ---")
  print(pcor_res)
  
  # 4. PGLS (Phylogenetic Generalized Least Squares) Analysis
  tree <- read.tree("Tree.newick")
  
  # Align tree and data
  merged_data <- make.treedata(tree = tree, data = df_filtered, name_column = "SpeciesTreeName")
  
  # Prepare caper-compatible object
  # Note: Ensure SpeciesTreeName matches the tip labels exactly
  caper_df <- as.data.frame(merged_data$dat)
  caper_tree <- merged_data$phy
  
  comp_data <- comparative.data(
    phy = caper_tree, 
    data = caper_df, 
    names.col = "SpeciesTreeName", 
    vcv = TRUE
  )
  
  # Construct Formula: Bmean ~ log2(focal_var) + log2(complexity) + log2(Gsize)
  # We use log2 transformation for biological scaling consistency
  pgls_formula <- as.formula(paste("Bmean ~ log2(", focal_var, ") + log2(complexity) + log2(Gsize)"))
  
  # Fit model with Maximum Likelihood (ML) estimation for Lambda
  pgls_model <- pgls(pgls_formula, data = comp_data, lambda = "ML")
  
  print("--- PGLS Model Summary ---")
  print(summary(pgls_model))
  
  return(pgls_model)
}

# --- Execute Analysis for each Dataset ---

# 1. ATS Analysis (Using dNdS_BUSCO)
ats_results <- analyze_diversity("ATS_diversityInfo.xlsx", focal_var = "dNdS_BUSCO")

# 2. APA Analysis (Using Ne)
apa_results <- analyze_diversity("APA_diversityInfo.xlsx", focal_var = "Ne")

# 3. AS Analysis (Using Ne)
as_results <- analyze_diversity("AS_diversityInfo.xlsx", focal_var = "Ne")