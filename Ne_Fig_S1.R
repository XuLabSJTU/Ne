# ============================================================
# Ne-related analyses for APA (Figure S2)
# - Cross-species PGLS (lambda = "ML") on a fixed phylogeny
# - Spearman correlation shown alongside PGLS
# - Multi-panel figure assembly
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
ROOT_DIR  <- ""
TREE_FILE <- file.path(ROOT_DIR, "PhylogeneticTree", "Tree.newick")
OUT_DIR   <- file.path(ROOT_DIR, "")

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

# -----------------------------
# Load phylogenetic tree once
# -----------------------------
tree <- read.tree(TREE_FILE)

# -----------------------------
# Taxonomic color palette
# -----------------------------
class_palette <- c(
  "Insecta"        = "#783a3e",
  "Mammalia"       = "#3690bf",
  "Chromadorea"    = "#afb13a",
  "Actinopteri"    = "#bf1920",
  "Branchiopoda"   = "#cea6b7",
  "Aves"           = "#bc368d",
  "Lepidosauria"   = "#c49510",
  "Ascidiacea"     = "#43bfed",
  "Chondrichthyes" = "#eb651b",
  "Crocodylia"     = "#399338"
)

# ============================================================
# Helper functions
# ============================================================

# Drop NA values for x and y columns
drop_na_xy <- function(df, x, y) {
  df %>% filter(!is.na(.data[[x]]), !is.na(.data[[y]]))
}

# Build comparative.data object for PGLS
# NOTE: Requires "SpeciesTreeName" column matching tree tip labels.
build_comp_data <- function(df, tree, name_col = "SpeciesTreeName") {
  td <- make.treedata(tree = tree, data = df, name_column = name_col)
  td$dat[[name_col]] <- td$phy$tip.label
  mydata <- as.data.frame(td$dat)
  mytree <- td$phy
  comparative.data(phy = mytree, data = mydata, names.col = name_col,
                   vcv = TRUE, na.omit = FALSE, warn.dropped = TRUE)
}

# Format p-values nicely for the plot title
fmt_p <- function(p, digits = 5) {
  if (is.na(p)) return("NA")
  if (p < 0.01) formatC(p, format = "e", digits = digits)
  else format(p, digits = digits)
}

# Spearman correlation summary
spearman_summary <- function(df, x, y) {
  ct <- cor.test(df[[x]], df[[y]], method = "spearman", exact = FALSE)
  list(rho = unname(ct$estimate), p = ct$p.value)
}

# Run PGLS and return the fitted model
run_pgls <- function(comp_data, x, y, log2_x = TRUE) {
  rhs <- if (log2_x) paste0("log2(", x, ")") else paste0("(", x, ")")
  fml <- as.formula(paste(y, "~", rhs))
  pgls(fml, data = comp_data, lambda = "ML")
}

# ============================================================
# General scatter plot with PGLS + Spearman annotations
# ============================================================
plot_with_pgls <- function(df, x, y, x_label, y_label, log2_x = TRUE, show_legend = FALSE) {

  df2  <- drop_na_xy(df, x, y)
  comp <- build_comp_data(df2, tree)

  fit <- run_pgls(comp, x, y, log2_x = log2_x)
  p_pgls <- summary(fit)$coefficients[2, 4]

  sp <- spearman_summary(df2, x, y)

  # x aesthetic: log2 transform for display if log2_x = TRUE
  p <- if (log2_x) {
    ggplot(df2, aes(x = log2(.data[[x]]), y = .data[[y]]))
  } else {
    ggplot(df2, aes(x = .data[[x]], y = .data[[y]]))
  }

  p +
    geom_point(aes(color = class), alpha = 1, size = 3, shape = 20) +
    geom_smooth(method = "lm", colour = "black", se = FALSE, linewidth = 1) +
    scale_color_manual(values = class_palette, na.value = "grey60") +
    labs(x = x_label, y = y_label) +
    ggtitle(
      paste0(
        "PGLS slope P = ", fmt_p(p_pgls),
        "; Spearman rho = ", format(sp$rho, digits = 5),
        ", P = ", fmt_p(sp$p)
      )
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(hjust = 0.5, colour = "black"),
      axis.text.y = element_text(hjust = 1, colour = "black"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position  = if (show_legend) "right" else "none",
      plot.title       = element_text(hjust = 0.5, size = 9)
    )
}

# ============================================================
# Simple scatter plot with Spearman correlation (no phylogeny)
# ============================================================
plot_simple_cor <- function(df, x, y, x_label, y_label) {
  ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point(aes(color = class), alpha = 1, size = 3, shape = 20) +
    geom_smooth(method = "lm", colour = "black", se = FALSE) +
    scale_color_manual(values = class_palette, na.value = "grey60") +
    stat_cor(method = "spearman") +
    theme_bw() +
    labs(x = x_label, y = y_label) +
    theme(
      axis.text.x = element_text(hjust = 0.5, colour = "black"),
      axis.text.y = element_text(hjust = 1, colour = "black"),
      legend.position = "none",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
}

# ============================================================
# (A) Cross-species Ne vs minor APA usage (3'end-seq)
# ============================================================
apa_tissue_dir <- file.path(ROOT_DIR, "APA", )
APA_diversityInfoMerge <- read_excel(file.path(apa_tissue_dir, "APA_diversityInfo.xlsx"))

CsuperpolyA <- plot_with_pgls(
  df = APA_diversityInfoMerge,
  x = "Ne",
  y = "Cmean",
  x_label = "log2(Ne)",
  y_label = "Minor APA usage",
  log2_x = TRUE
)
print(CsuperpolyA)

# ============================================================
# (B,C) Realseq vs RNA-seq correlations per sample
# ============================================================
real_dir <- file.path(ROOT_DIR, "Realseq_VS_RNAseq", "APA", "GSE116468")
minorUsage <- read_excel(file.path(real_dir, "minorUsage.xlsx"))
siteExp    <- read_excel(file.path(real_dir, "siteExp.xlsx"))

sample_levels <- c("SRR7457187", "SRR7457188", "SRR7457189")

cor_site <- ggplot(siteExp2, aes(x = factor(sample, levels = sample_levels), y = spearman)) +
  geom_point(size = 5, color = "black", shape = 16) +
  theme_bw() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "", y = "Correlation of abundance of each APA site between 3'end-seq and RNA-seq") +
  theme(
    axis.text.x = element_text(size = 10, hjust = 1, colour = "black", angle = 0),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

cor_minorUsage <- ggplot(minorUsage2, aes(x = factor(sample, levels = sample_levels), y = spearman)) +
  geom_point(size = 5, color = "black", shape = 16) +
  theme_bw() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "", y = "Correlation of usage of minor APA sites between 3'end-seq and RNA-seq") +
  theme(
    axis.text.x = element_text(size = 10, hjust = 1, colour = "black", angle = 0),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# ============================================================
# (D) Cross-species comparison: 3'end-seq vs RNA-seq metrics
# NOTE: Your original code used "CmeanPolyA " (trailing space) -> fixed here
# ============================================================
apa_comp_dir <- file.path(ROOT_DIR, "Realseq_VS_RNAseq", "APA")
APA <- read_excel(file.path(apa_comp_dir, "APA_diversity.xlsx"))

species_cor <- plot_simple_cor(
  df = APA,
  x = "CmeanPolyA",     # FIXED: removed trailing space
  y = "CmeanTAPAS",
  x_label = "Usage of minor APA sites using 3'end-seq",
  y_label = "Usage of minor APA sites using RNA-seq"
)
print(species_cor)

# ============================================================
# (E) Gene expression binning: minor APA usage vs expression
# ============================================================
bin_dir <- file.path(ROOT_DIR, "APA")
geneMinorUsage <- read.table(file.path(bin_dir, "geneMinorUsage"), header = FALSE, quote = "", sep = "\t")
TPMlevel       <- read.table(file.path(bin_dir, "TPMlevel"),       header = FALSE, quote = "", sep = "\t")
colnames(geneMinorUsage) <- c("gene_id", "MinorUsage")
colnames(TPMlevel)       <- c("gene_id", "TPM")

df_gene <- inner_join(geneMinorUsage, TPMlevel, by = "gene_id")

# Bin genes by TPM so each bin has approximately equal sum(TPM)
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

df_binned <- bin_by_equal_tpm(df_gene, n_bins_init = 45, target_min = 50, target_max = 55)
bin_stats <- summarise_bins(df_binned, value_col = "MinorUsage")

MinorUsage_gene <- ggplot(bin_stats, aes(x = log10(BinMeanTPM), y = BinMeanValue)) +
  geom_errorbar(aes(ymin = BinMeanValue - sd/20, ymax = BinMeanValue + sd/20), width = 0.1) +
  geom_point(size = 2, shape = 19, color = "#3690bf") +
  geom_smooth(method = "lm", colour = "black", se = FALSE) +
  stat_cor(method = "spearman") +
  labs(x = "Gene expression level (log10(TPM))", y = "Usage of minor APA sites") +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 10, hjust = 0.5, colour = "black"),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# ============================================================
# (F) Heatmap across tissues (Brain/Ovary/Testis) with significance marks
# ============================================================
heat_dir <- file.path(ROOT_DIR, "APA", )
APA_BinTPM_diversity    <- read_excel(file.path(heat_dir, "APA_diversity.xlsx"))
APA_BinTPM_diversity_P  <- read_excel(file.path(heat_dir, "APA_diversity_P.xlsx"))
speciesTreeOrder <- read_excel(file.path(ROOT_DIR, "PhylogeneticTree", "speciesTreeOrder.xlsx"))

APA_BinTPM_diversity2   <- inner_join(speciesTreeOrder, APA_BinTPM_diversity)
APA_BinTPM_diversity_P2 <- inner_join(speciesTreeOrder, APA_BinTPM_diversity_P)

minor_mat <- APA_BinTPM_diversity2 %>%
  select(Species, BrainMinor, OvaryMinor, TestisMinor) %>%
  column_to_rownames("Species") %>%
  as.matrix()

p_mat <- APA_BinTPM_diversity_P2 %>%
  select(Species, BrainMinor, OvaryMinor, TestisMinor) %>%
  column_to_rownames("Species") %>%
  as.matrix()

sig_mat <- ifelse(p_mat < 0.05 & !is.na(p_mat), "*", "")

data_long <- melt(minor_mat, varnames = c("Species", "Tissue"))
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
    title = "Expression", title.position = "top", title.hjust = 0.5,
    barwidth = 1, barheight = 5, label.position = "right", ticks = TRUE
  ))

# ============================================================
# (G) Proxy correlations table (Spearman + PGLS) and dot plot
# ============================================================
brain_dir  <- file.path(ROOT_DIR, "APA", "Brain")
tissue_dir <- file.path(ROOT_DIR, "APA", "TissueR")

brain  <- read_excel(file.path(brain_dir,  "APA_diversityInfo.xlsx")) %>%
  filter(tissue %in% c("brain", "head"))
Testis <- read_excel(file.path(tissue_dir, "APA_diversityInfo_Testis.xlsx"))
Ovary  <- read_excel(file.path(tissue_dir, "APA_diversityInfo_Ovary.xlsx"))

y_vars  <- c("Hmean")
proxies <- c("Ne", "BodyLength", "Longevity", "dNdS_ortholog")
tissues <- list(brain = brain, Ovary = Ovary, Testis = Testis)

# Spearman correlation for one x with multiple y's
run_spearman_set <- function(df, x, y_vars) {
  tibble(
    variables = y_vars,
    cor = sapply(y_vars, \(yy) spearman_summary(df, x, yy)$rho),
    P   = sapply(y_vars, \(yy) spearman_summary(df, x, yy)$p)
  )
}

# PGLS slope p-value
pgls_pvalue <- function(df, x, y, log2_x = TRUE) {
  df2  <- drop_na_xy(df, x, y)
  comp <- build_comp_data(df2, tree)
  fit  <- run_pgls(comp, x, y, log2_x = log2_x)
  summary(fit)$coefficients[2, 4]
}

Result_tbl <- bind_rows(lapply(names(tissues), function(tt) {
  df <- tissues[[tt]]
  bind_rows(lapply(proxies, function(px) {
    sp <- run_spearman_set(df, px, y_vars)
    sp %>%
      mutate(
        proxies = ifelse(px == "dNdS_ortholog", "dNdS", px),
        tissue  = tt,
        P_pgls  = sapply(y_vars, \(yy) pgls_pvalue(df, px, yy, log2_x = (px != "dNdS_ortholog")))
      )
  }))
})) %>%
  select(proxies, tissue, variables, cor, P, P_pgls)

print(Result_tbl)

# Export supplementary table (as requested by the journal)
write_xlsx(Result_tbl, file.path(OUT_DIR, "S22_Data.xlsx"))

# Color/shape encoding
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
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "", y = "Correlation between the minor APA usage and the estimated proxies") +
  theme(
    axis.text.x = element_text(size = 10, hjust = 0.5, colour = "black"),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# ============================================================
# Final multi-panel figure (3 rows x 2 columns)
# ============================================================
ggarrange(
  CsuperpolyA,  cor_site,
  cor_minorUsage, species_cor,
  MinorUsage_gene, tissue_color,
  nrow = 3, ncol = 2, align = "hv"
)