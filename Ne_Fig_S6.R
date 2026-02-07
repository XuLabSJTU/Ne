# ============================================================
# Spearman correlation + partial Spearman correlation
# and PGLS multiple regression (phylogenetically corrected)
# ============================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ape)
  library(treeplyr)
  library(caper)
  library(ppcor)
})

# -----------------------------
# User-defined paths (EDIT HERE)
# -----------------------------
ROOT_DIR  <- ""  # change if needed
DATA_FILE <- file.path(ROOT_DIR, "AS_diversityInfo.xlsx")
TREE_FILE <- file.path(ROOT_DIR, "PhylogeneticTree", "Tree.newick")  # your Tree.newick

# -----------------------------
# 1) Load and clean the dataset
# -----------------------------
AS_diversityInfo <- read_excel(DATA_FILE)

# Keep brain/head samples, remove non-positive cellType (to avoid log issues),
# and remove one outlier species (as in your original code).
df <- AS_diversityInfo %>%
  filter(tissue %in% c("brain", "head")) %>%
  filter(!is.na(cellType), !is.na(Bmean), !is.na(dNdS_BUSCO)) %>%
  filter(cellType > 0) %>%
  filter(SpeciesTreeName != "Anolis_carolinensis")

# -----------------------------
# 2) Spearman correlation
# -----------------------------
# Non-phylogenetic association between cellType and Bmean
sp <- cor.test(df$cellType, df$Bmean, method = "spearman", exact = FALSE)
print(sp)

# -----------------------------
# 3) Partial Spearman correlation (non-phylogenetic)
# -----------------------------
# Association between Bmean and cellType controlling for dNdS_BUSCO
# Note: this does NOT account for phylogenetic relatedness.
pc_sp <- pcor.test(df$Bmean, df$cellType, df$dNdS_BUSCO, method = "spearman")
print(pc_sp)

# ============================================================
# 4) PGLS multiple regression (phylogenetically corrected)
# ============================================================

# -----------------------------
# 4.1 Load phylogenetic tree
# -----------------------------
tree <- read.tree(TREE_FILE)

# -----------------------------
# 4.2 Match tree tips with species in the data
# -----------------------------
# make.treedata drops unmatched taxa and returns a pruned tree + matched data.
td <- make.treedata(tree = tree, data = df, name_column = "SpeciesTreeName")
mytree <- td$phy
mydata <- as.data.frame(td$dat)

# Create comparative.data object for caper::pgls
comp <- comparative.data(
  phy = mytree,
  data = mydata,
  names.col = "SpeciesTreeName",
  vcv = TRUE,
  na.omit = FALSE,
  warn.dropped = TRUE
)

# -----------------------------
# 4.3 Fit PGLS model
# -----------------------------
# Option A (recommended if cellType is count-like / highly skewed):
# use log2(cellType) to stabilize variance
use_log2_cellType <- TRUE

if (use_log2_cellType) {
  pgls_model <- pgls(Bmean ~ log2(cellType) + dNdS_BUSCO, data = comp, lambda = "ML")
} else {
  pgls_model <- pgls(Bmean ~ cellType + dNdS_BUSCO, data = comp, lambda = "ML")
}

# Print full model summary (includes estimated lambda, coefficients, etc.)
print(summary(pgls_model))
