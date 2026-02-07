# ============================================================
# Figure S3 (AS): Minor AS usage vs gene expression + proxy tests
# - Panel A: binned gene expression (TPM) vs minor AS usage
# - Panel B: tissue heatmap across species with significance marks
# - Panel C: proxy correlations (Spearman + PGLS) shown as dot plot
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(readxl)
  library(ggpubr)
  library(dplyr)
  library(reshape2)
  library(writexl)
  library(scales)
  library(ape)
  library(treeplyr)
  library(caper)
  library(tidyverse)
})

# -----------------------------
# User-defined paths (EDIT HERE)
# -----------------------------
ROOT_DIR <- ""
OUT_DIR  <- file.path(ROOT_DIR, "Figure")
TREE_FILE <- file.path(ROOT_DIR, "PhylogeneticTree", "Tree.newick")

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

# Load tree once
tree <- read.tree(TREE_FILE)

# ============================================================
# Panel A: binning genes by expression and plotting minor AS usage
# ============================================================

# Input directory for binning results (method2)
bin_dir <- file.path(ROOT_DIR, "AS")

geneMinorUsage <- read.table(file.path(bin_dir, "geneminorUsage"),
                             header = FALSE, quote = "", sep = "\t")
TPMlevel <- read.table(file.path(bin_dir, "TPMlevel"),
                       header = FALSE, quote = "", sep = "\t")

colnames(geneMinorUsage) <- c("gene_id", "MinorUsage")
colnames(TPMlevel)       <- c("gene_id", "TPM")

# Merge tables by gene_id
df_gene <- inner_join(geneMinorUsage, TPMlevel, by = "gene_id")

# ---- Binning function: approximately equal sum(TPM) per bin ----
bin_by_equal_tpm <- function(df, n_bins_init = 45, target_min = 50, target_max = 55) {
  n_bins <- n_bins_init
  repeat {
    df_sorted <- df[order(df$TPM, decreasing = TRUE), ]
    target_sum <- sum(df_sorted$TPM) / n_bins

    current_sum <- 0
    grp <- 1
    df_sorted$Group <- NA_integer_

    for (i in seq_len(nrow(df_sorted))) {
      current_sum <- current_sum + df_sorted$TPM[i]
      df_sorted$Group[i] <- grp
      if (current_sum > target_sum) {
        current_sum <- 0
        grp <- grp + 1
      }
    }

    k <- length(unique(df_sorted$Group))
    if (k >= target_min && k <= target_max) return(df_sorted)
    n_bins <- n_bins + 1
  }
}

# Summarise each bin
summarise_bins <- function(df, value_col = "MinorUsage") {
  df %>%
    group_by(Group) %>%
    summarise(
      BinMeanTPM   = mean(TPM),
      BinMeanValue = mean(.data[[value_col]]),
      sd           = sd(.data[[value_col]]),
      .groups = "drop"
    )
}

df_binned  <- bin_by_equal_tpm(df_gene, n_bins_init = 45, target_min = 50, target_max = 55)
bin_stats  <- summarise_bins(df_binned, value_col = "MinorUsage")

# Plot binned trend
MinorUsage_gene <- ggplot(bin_stats, aes(x = log10(BinMeanTPM), y = BinMeanValue)) +
  geom_errorbar(aes(ymin = BinMeanValue - sd / 20, ymax = BinMeanValue + sd / 20),
                width = 0.1) +
  geom_point(size = 2, shape = 19, color = "#3690bf") +
  geom_smooth(method = "lm", colour = "black", se = FALSE) +
  stat_cor(method = "spearman") +
  labs(x = "Gene expression level (log10(TPM))",
       y = "Usage of minor AS sites") +
  theme_bw() +
  coord_fixed() +
  theme(
    axis.text.x = element_text(size = 10, hjust = 0.5, colour = "black"),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    aspect.ratio = 1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# ============================================================
# Panel B: heatmap of tissue effects across species
# ============================================================

heat_dir <- file.path(ROOT_DIR, "AS", "26_AS_BinTPM_diversity")
AS_BinTPM_diversity   <- read_excel(file.path(heat_dir, "AS_BinTPM_diversity.xlsx"))
AS_BinTPM_diversity_P <- read_excel(file.path(heat_dir, "AS_BinTPM_diversity_P.xlsx"))
speciesTreeOrder      <- read_excel(file.path(ROOT_DIR, "PhylogeneticTree", "speciesTreeOrder.xlsx"))

# Merge to enforce a consistent phylogenetic order
AS_BinTPM_diversity2   <- inner_join(speciesTreeOrder, AS_BinTPM_diversity)
AS_BinTPM_diversity_P2 <- inner_join(speciesTreeOrder, AS_BinTPM_diversity_P)

# Expression matrix (SEF values)
expr_mat <- AS_BinTPM_diversity2 %>%
  select(Species, BrainSEF, OvarySEF, TestisSEF) %>%
  column_to_rownames("Species") %>%
  as.matrix()

# P-value matrix
p_mat <- AS_BinTPM_diversity_P2 %>%
  select(Species, BrainSEF, OvarySEF, TestisSEF) %>%
  column_to_rownames("Species") %>%
  as.matrix()

# Significance marks
sig_mat <- ifelse(p_mat < 0.05 & !is.na(p_mat), "*", "")

# Convert to long format for ggplot
data_long <- melt(expr_mat, varnames = c("Species", "Tissue"))
colnames(data_long) <- c("Species", "Tissue", "Expression")

sig_long <- melt(sig_mat, varnames = c("Species", "Tissue"))
colnames(sig_long) <- c("Species", "Tissue", "Significance")

data_long <- left_join(data_long, sig_long, by = c("Species", "Tissue"))

min_expr <- min(data_long$Expression, na.rm = TRUE)
max_expr <- max(data_long$Expression, na.rm = TRUE)

heatmap_plot <- ggplot(data_long, aes(x = Tissue, y = Species, fill = Expression)) +
  geom_tile(color = "black", linewidth = 0.25) +
  scale_fill_gradientn(
    colors = c("#6270B7", "#A6DAEF", "#FFFFFF", "#F18C25", "#E64825"),
    values = scales::rescale(c(min_expr, -1e-6, 0, 1e-6, max_expr)),
    limits = c(min_expr, max_expr),
    breaks = c(min_expr, 0, max_expr),
    labels = c(as.character(min_expr), "0", as.character(max_expr)),
    na.value = "white"
  ) +
  geom_text(aes(label = Significance), color = "black", vjust = 0.8, hjust = 0.5) +
  labs(x = "", y = "", fill = "Expression") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 10, hjust = 0.5, colour = "black"),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  scale_y_discrete(limits = rev(levels(factor(data_long$Species)))) +
  guides(fill = guide_colorbar(
    title = "Expression",
    title.position = "top",
    title.hjust = 0.5,
    barwidth = 1,
    barheight = 5,
    label.position = "right",
    ticks = TRUE
  ))

# If you want to display it:
# print(heatmap_plot)

# ============================================================
# Panel C: Proxy correlations (Spearman + PGLS) and dot plot
# ============================================================

# Read tissue-specific AS results
brain_dir  <- file.path(ROOT_DIR, "AS", "Brain")
tissue_dir <- file.path(ROOT_DIR, "AS", "TissueR")

brain  <- read_excel(file.path(brain_dir,  "AS_diversityInfo.xlsx")) %>%
  filter(tissue %in% c("brain", "head"))
Testis <- read_excel(file.path(tissue_dir, "AS_diversityInfo_Testis.xlsx"))
Ovary  <- read_excel(file.path(tissue_dir, "AS_diversityInfo_Ovary.xlsx"))

# ---- Spearman test helper ----
run_spearman <- function(df, x, y) {
  ct <- cor.test(df[[x]], df[[y]], method = "spearman", exact = FALSE)
  list(rho = unname(ct$estimate), p = ct$p.value)
}

# ---- Build comparative.data for PGLS ----
build_comp_data <- function(df, tree, name_col = "SpeciesTreeName") {
  td <- make.treedata(tree = tree, data = df, name_column = name_col)
  td$dat[[name_col]] <- td$phy$tip.label
  mydata <- as.data.frame(td$dat)
  mytree <- td$phy
  comparative.data(phy = mytree, data = mydata, names.col = name_col,
                   vcv = TRUE, na.omit = FALSE, warn.dropped = TRUE)
}

# ---- PGLS p-value helper (log2 transform for most predictors) ----
pgls_pvalue <- function(df, x, y, log2_x = TRUE) {
  df2 <- df %>% filter(!is.na(.data[[x]]), !is.na(.data[[y]]))
  comp <- build_comp_data(df2, tree)

  rhs <- if (log2_x) paste0("log2(", x, ")") else paste0("(", x, ")")
  fit <- pgls(as.formula(paste(y, "~", rhs)), data = comp, lambda = "ML")
  summary(fit)$coefficients[2, 4]
}

# Settings
y_vars  <- c("Hmean")
proxies <- c("Ne", "BodyLength", "Longevity", "dNdS_ortholog")
tissues <- list(brain = brain, Ovary = Ovary, Testis = Testis)

# Collect results
Result_tbl <- bind_rows(lapply(names(tissues), function(tt) {
  df <- tissues[[tt]]
  bind_rows(lapply(proxies, function(px) {

    # Spearman
    sp <- run_spearman(df, px, y_vars[1])

    # PGLS: use log2 for most proxies, but not for dNdS
    p_pgls <- pgls_pvalue(df, px, y_vars[1], log2_x = (px != "dNdS_ortholog"))

    tibble(
      proxies  = ifelse(px == "dNdS_ortholog", "dNdS", px),
      tissue   = tt,
      variables = y_vars[1],
      cor      = sp$rho,
      P        = sp$p,
      P_pgls   = p_pgls
    )
  }))
}))

print(Result_tbl)

# Export supplementary table (S29 Data)
write_xlsx(Result_tbl, file.path(OUT_DIR, "S29_Data.xlsx"))

# Encode shape/color based on significance
Result_color <- Result_tbl %>%
  mutate(
    shape = case_when(
      tissue == "brain"  ~ 1,
      tissue == "Ovary"  ~ 0,
      tissue == "Testis" ~ 2,
      TRUE ~ 1
    ),
    color = case_when(
      P_pgls < 0.05 ~ "red",
      P < 0.05 & P_pgls >= 0.05 ~ "black",
      TRUE ~ "grey"
    )
  )

tissue_color <- ggplot(Result_color,
                       aes(x = factor(proxies, levels = c("Ne", "Longevity", "BodyLength", "dNdS")),
                           y = cor, shape = factor(shape))) +
  geom_point(aes(color = color), size = 5) +
  scale_shape_manual(values = c("0" = 0, "1" = 1, "2" = 2)) +
  scale_color_manual(values = c("red" = "red", "black" = "black", "grey" = "grey60")) +
  theme_bw() +
  coord_fixed() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "", y = "Correlation between minor AS usage and proxy estimates") +
  theme(
    axis.text.x = element_text(size = 10, hjust = 0.5, colour = "black"),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    aspect.ratio = 1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# ============================================================
# Final figure assembly: two rows, one column
# ============================================================
ggarrange(MinorUsage_gene, tissue_color,
          nrow = 2, ncol = 1, align = "hv")