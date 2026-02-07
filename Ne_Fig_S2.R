# ============================================================
# Reproducible plotting code for Ne-related analyses (Fig. S1)
# - PGLS (caper::pgls, lambda = "ML") on a given phylogeny
# - Spearman correlation (non-parametric) for reference
# - Consistent ggplot theme and annotation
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
  library(rlang)
  library(tidyverse)
})

# -----------------------------
# User-defined paths (EDIT HERE)
# -----------------------------
TREE_PATH   <- "Tree.newick"
ROOT_DIR    <- ""
OUT_DIR     <- file.path(ROOT_DIR, "")

# Create output directory if not exists
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

# -----------------------------
# Load phylogenetic tree once
# -----------------------------
tree <- read.tree(TREE_PATH)

# -----------------------------
# Color palette for taxonomic classes
# (Add 'grey' for non-significant points if needed)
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
# Helper: safe NA filtering
# ============================================================
drop_na_xy <- function(df, x, y) {
  df %>% filter(!is.na(.data[[x]]), !is.na(.data[[y]]))
}

# ============================================================
# Helper: build comparative.data for PGLS
# IMPORTANT: requires a column named "SpeciesTreeName" matching tree tip labels
# ============================================================
build_comparative_data <- function(df, tree, name_col = "SpeciesTreeName") {
  td <- make.treedata(tree = tree, data = df, name_column = name_col)
  td$dat[[name_col]] <- td$phy$tip.label  # align names after pruning
  mydata <- as.data.frame(td$dat)
  mytree <- td$phy
  comparative.data(phy = mytree, data = mydata, names.col = name_col,
                   vcv = TRUE, na.omit = FALSE, warn.dropped = TRUE)
}

# ============================================================
# Helper: format p-values for plot title text
# ============================================================
fmt_p <- function(p, digits = 5) {
  if (is.na(p)) return("NA")
  if (p < 0.01) formatC(p, format = "e", digits = digits)
  else format(p, digits = digits)
}

# ============================================================
# Helper: compute Spearman rho and p-value
# ============================================================
spearman_summary <- function(df, x, y) {
  ct <- cor.test(df[[x]], df[[y]], method = "spearman", exact = FALSE)
  list(rho = unname(ct$estimate), p = ct$p.value)
}

# ============================================================
# Helper: run PGLS and return slope p-value (and model)
# - log2_x: whether to use log2(x) transform for predictor
# ============================================================
run_pgls <- function(comp_data, x, y, log2_x = TRUE) {
  rhs <- if (log2_x) paste0("log2(", x, ")") else x
  fml <- as.formula(paste(y, "~", rhs))
  fit <- pgls(fml, data = comp_data, lambda = "ML")
  fit
}

# ============================================================
# General plotting function: scatter + LM line + title annotations
# - x_transform: "log2" or "identity"
# ============================================================
plot_scatter_with_stats <- function(df, x, y,
                                    x_label, y_label,
                                    x_transform = c("log2", "identity"),
                                    show_legend = FALSE) {

  x_transform <- match.arg(x_transform)
  df <- drop_na_xy(df, x, y)

  # Build comparative data + run PGLS
  comp <- build_comparative_data(df, tree)
  fit  <- run_pgls(comp, x, y, log2_x = (x_transform == "log2"))

  # PGLS slope p-value (2nd coefficient row)
  p_pgls <- summary(fit)$coefficients[2, 4]

  # Spearman (on raw scale, as in your original code)
  sp <- spearman_summary(df, x, y)

  # Prepare ggplot mapping
  if (x_transform == "log2") {
    p <- ggplot(df, aes(x = log2(.data[[x]]), y = .data[[y]]))
    x_lab <- x_label
  } else {
    p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]]))
    x_lab <- x_label
  }

  p +
    geom_point(aes(color = class), alpha = 1, size = 3, shape = 20) +
    geom_smooth(method = "lm", colour = "black", se = FALSE, linewidth = 1) +
    scale_color_manual(values = class_palette, na.value = "grey50") +
    labs(x = x_lab, y = y_label) +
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
# (A) Example: Ne vs minor ATS usage (CAGE)
# ============================================================
cage_dir <- file.path(ROOT_DIR, "ATS/8_Aug_CAGEseq/3_CAGE_tissue")
ATS_diversityInfoCAGE <- read_excel(file.path(cage_dir, "ATS_diversityInfo.xlsx"))

CsuperCAGE <- plot_scatter_with_stats(
  df = ATS_diversityInfoCAGE,
  x = "Ne",
  y = "Csuper",
  x_label = "log2(Ne)",
  y_label = "MinorUsage",
  x_transform = "log2",
  show_legend = FALSE
)
print(CsuperCAGE)

# ============================================================
# (B,C) CAGE vs RNA-seq correlations per sample
# ============================================================
real_dir <- file.path(ROOT_DIR, "")
minorUsage <- read_excel(file.path(real_dir, "minorUsage.xlsx"))
siteExp    <- read_excel(file.path(real_dir, "siteExp.xlsx"))

siteExp2 <- subset(siteExp, cutoff == "CAGE10")
minorUsage2 <- subset(minorUsage, cutoff == "CAGE10")

sample_levels <- c("SRR11351697","SRR11351698","SRR11351699","SRR11351700","SRR11351701","SRR11351702","SRR11351703")

cor_site <- ggplot(siteExp2, aes(x = factor(sample, levels = sample_levels), y = spearman)) +
  geom_point(size = 5, color = "black", shape = 16) +
  theme_bw() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "", y = "Correlation of abundance of each ATS site between CAGE-seq and RNA-seq") +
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
  labs(x = "", y = "Correlation of usage of minor ATS sites between CAGE-seq and RNA-seq") +
  theme(
    axis.text.x = element_text(size = 10, hjust = 1, colour = "black", angle = 0),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# ============================================================
# (D) Cross-species comparison between CAGE-seq and RNA-seq metrics
# ============================================================
ats_dir <- file.path(ROOT_DIR, "/ATS")
ATS <- read_excel(file.path(ats_dir, "ATS_diversity.xlsx"))

species_cor <- ggplot(ATS, aes(x = CmeanTSS, y = CmeanSEASTAR)) +
  geom_point(aes(color = class), alpha = 1, size = 3, shape = 20) +
  geom_smooth(method = "lm", colour = "black", se = FALSE) +
  scale_color_manual(values = class_palette, na.value = "grey50") +
  stat_cor(method = "spearman") +
  theme_bw() +
  labs(x = "Usage of minor ATS sites using CAGE-seq",
       y = "Usage of minor ATS sites using RNA-seq") +
  theme(
    axis.text.x = element_text(hjust = 0.5, colour = "black"),
    axis.text.y = element_text(hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# ============================================================
# (E) Gene expression binning: minor ATS usage vs expression
# ============================================================
bin_dir <- file.path(ROOT_DIR, "")
geneMinorUsage <- read.table(file.path(bin_dir, "geneMinorUsage"), header = FALSE, quote = "", sep = "\t")
TPMlevel       <- read.table(file.path(bin_dir, "TPMlevel"),       header = FALSE, quote = "", sep = "\t")
colnames(geneMinorUsage) <- c("gene_id", "MinorUsage")
colnames(TPMlevel)       <- c("gene_id", "TPM")

Result_bin <- inner_join(geneMinorUsage, TPMlevel, by = "gene_id")

# Bin genes by TPM so that each bin has ~equal sum(TPM)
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

summarise_bins <- function(df, value_col, group_col = "Group", tpm_col = "TPM") {
  df %>%
    group_by(.data[[group_col]]) %>%
    summarise(
      BinMeanTPM   = mean(.data[[tpm_col]]),
      BinMeanValue = mean(.data[[value_col]]),
      sd           = sd(.data[[value_col]]),
      .groups = "drop"
    )
}

df_binned <- bin_by_equal_tpm(Result_bin, n_bins_init = 45, target_min = 50, target_max = 55)
bin_stats <- summarise_bins(df_binned, value_col = "MinorUsage")

MinorUsage_gene <- ggplot(bin_stats, aes(x = log10(BinMeanTPM), y = BinMeanValue)) +
  geom_errorbar(aes(ymin = BinMeanValue - sd/20, ymax = BinMeanValue + sd/20), width = 0.1) +
  geom_point(size = 2, shape = 19, color = "#3690bf") +
  geom_smooth(method = "lm", colour = "black", se = FALSE) +
  stat_cor(method = "spearman") +
  labs(x = "Gene expression level (log10(TPM))",
       y = "Usage of minor ATS sites") +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 10, hjust = 0.5, colour = "black"),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# ============================================================
# (F/G) Correlations with proxies (Ne/BodyLength/Longevity/dNdS) + export table
# ============================================================
phy_dir <- file.path(ROOT_DIR, "PhylogeneticTree")
brain_dir  <- file.path(ROOT_DIR, "")
tissue_dir <- file.path(ROOT_DIR, "")

brain  <- read_excel(file.path(brain_dir,  ".xlsx")) %>%
  filter(tissue %in% c("brain", "head"))
Testis <- read_excel(file.path(tissue_dir, ".xlsx"))
Ovary  <- read_excel(file.path(tissue_dir, ".xlsx"))

# Compute Spearman correlations for a set of proxies
run_spearman_set <- function(df, x, y_vars) {
  tibble(
    variables = y_vars,
    cor = sapply(y_vars, \(yy) spearman_summary(df, x, yy)$rho),
    P   = sapply(y_vars, \(yy) spearman_summary(df, x, yy)$p)
  )
}

# Extract PGLS slope p-value for a given x-y
pgls_pvalue <- function(df, x, y, log2_x = TRUE) {
  df2  <- drop_na_xy(df, x, y)
  comp <- build_comparative_data(df2, tree)
  fit  <- run_pgls(comp, x, y, log2_x = log2_x)
  summary(fit)$coefficients[2, 4]
}

# Targets
y_vars   <- c("Hmean")               # change here if needed
proxies  <- c("Ne", "BodyLength", "Longevity", "dNdS_ortholog")
tissues  <- list(brain = brain, Ovary = Ovary, Testis = Testis)

# Build results table
Result_tbl <- bind_rows(lapply(names(tissues), function(tt) {
  df <- tissues[[tt]]
  bind_rows(lapply(proxies, function(px) {
    sp <- run_spearman_set(df, px, y_vars)
    sp %>%
      mutate(
        proxies = ifelse(px == "dNdS_ortholog", "dNdS", px),
        tissue = tt,
        P_pgls = sapply(y_vars, \(yy) pgls_pvalue(df, px, yy, log2_x = (px != "dNdS_ortholog")))
      )
  }))
})) %>%
  select(proxies, tissue, variables, cor, P, P_pgls)

print(Result_tbl)

# Export as supplementary data
write_xlsx(Result_tbl, file.path(OUT_DIR, "S27_Data.xlsx"))

# ============================================================
# Color/shape encoding based on significance
# - grey: both non-significant
# - black: Spearman significant only
# - red: PGLS significant
# ============================================================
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
  labs(x = "", y = "Correlation between the minor usage and the estimated proxies") +
  theme(
    axis.text.x = element_text(size = 10, hjust = 0.5, colour = "black"),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# ============================================================
# Final multi-panel arrangement
# NOTE: Keep the layout the same as your original (3x2)
# ============================================================
ggarrange(
  cor_site, cor_minorUsage,
  species_cor, MinorUsage_gene,
  tissue_color, NULL,     # If you have a 6th plot, replace NULL
  nrow = 3, ncol = 2, align = "hv"
)
