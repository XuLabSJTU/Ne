## =========================
## Libraries
## =========================
library(ggplot2)
library(readxl)
library(ggpubr)
library(dplyr)
library(tidyverse)

library(ape)
library(treeplyr)
library(caper)

## =========================
## Input: tree + data tables
## =========================
tree <- read.tree(file = "Tree.newick")

APA_diversityInfoMerge <- read_excel("APA_diversityInfo.xlsx")
APA_diversityInfo <- read_excel("APA_diversityInfo.xlsx") %>%
  filter(tissue %in% c("brain", "head"))   # keep consistent with your original intent

Testis <- read_excel("APA_diversityInfo_Testis_V2.xlsx")
Ovary  <- read_excel("APA_diversityInfo_Ovary_V2.xlsx")

## =========================
## Helper: build comparative.data after matching tree tips
## =========================
make_comp_data <- function(tree, data, name_col = "SpeciesTreeName") {
  # Drop rows with missing species names (critical for matching)
  data <- data[!is.na(data[[name_col]]), , drop = FALSE]

  # Match tree tips and data via treeplyr
  merged <- make.treedata(tree = tree, data = data, name_column = name_col)

  # Ensure names column matches tip labels after pruning/reordering
  merged$dat[[name_col]] <- merged$phy$tip.label

  mydata <- as.data.frame(merged$dat)
  mytree <- merged$phy

  # caper::comparative.data creates the data structure for PGLS
  comparative.data(
    phy = mytree,
    data = mydata,
    names.col = name_col,
    vcv = TRUE,
    na.omit = FALSE,
    warn.dropped = TRUE
  )
}

## =========================
## Helper: format p-values nicely for titles
## =========================
fmt_p <- function(p, digits = 5) {
  if (is.na(p)) return("NA")
  if (p < 0.01) formatC(p, format = "e", digits = digits)
  format(p, digits = digits)
}

## =========================
## Spearman correlation helper (raw scale as in your original)
## =========================
spearman_label <- function(data, x, y) {
  # Spearman is computed on raw X and Y (your original behavior)
  ct <- suppressWarnings(cor.test(data[[x]], data[[y]], method = "spearman", exact = FALSE))
  rho <- unname(ct$estimate)
  p   <- ct$p.value
  paste0("Spearman = ", format(rho, digits = 5), "; P = ", fmt_p(p))
}

## =========================
## PGLS helper (returns model)
## =========================
fit_pgls <- function(comp_data, x, y, log2_x = TRUE) {
  # Build formula string
  rhs <- if (log2_x) paste0("log2(", x, ")") else paste0("(", x, ")")
  fml <- as.formula(paste(y, "~", rhs))

  pgls(fml, data = comp_data, lambda = "ML")
}

## =========================
## Plot function (generalized)
## - log2_x: whether to plot/fit using log2(x)
## - returns ggplot object
## =========================
pgls_scatter_plot <- function(data, tree,
                              x, y,
                              x_label, y_label,
                              log2_x = TRUE) {

  # Remove rows with NA in x/y (plotting & modeling)
  data2 <- data %>% filter(!is.na(.data[[x]]), !is.na(.data[[y]]))

  # Build comparative data for PGLS
  comp <- make_comp_data(tree, data2, name_col = "SpeciesTreeName")

  # Fit PGLS
  model <- fit_pgls(comp, x = x, y = y, log2_x = log2_x)

  # Print detailed model summary (kept from your original)
  print(summary(model))

  # P-value for slope (2nd coefficient)
  p_pgls <- summary(model)$coefficients[2, 4]

  # NOTE:
  # For PGLS objects, "R-squared" is not always a standard field.
  # Using cor(y, fitted)^2 as a robust pseudo-R2 for annotation.
  y_obs <- comp$data[[y]]
  y_fit <- fitted(model)
  pseudo_r2 <- suppressWarnings(cor(y_obs, y_fit, use = "complete.obs")^2)

  # Title text (PGLS + Spearman)
  title_txt <- paste0(
    "PGLS: R2 = ", format(pseudo_r2, digits = 5),
    "; P = ", fmt_p(p_pgls),
    " ; ",
    spearman_label(data2, x, y)
  )

  # X mapping for plot
  x_plot <- if (log2_x) log2(data2[[x]]) else data2[[x]]

  ggplot(data2, aes(x = x_plot, y = .data[[y]])) +
    geom_point(aes(color = class), alpha = 1, size = 3, shape = 20) +
    geom_smooth(method = "lm", colour = "black", se = FALSE, linewidth = 1) +
    ggtitle(title_txt) +
    theme_bw() +
    labs(x = x_label, y = y_label) +
    scale_color_manual(
      # Add grey explicitly if you ever need it later (safer)
      values = c(
        "Insecta" = "#783a3e",
        "Mammalia" = "#3690bf",
        "Chromadorea" = "#afb13a",
        "Actinopteri" = "#bf1920",
        "Branchiopoda" = "#cea6b7",
        "Aves" = "#bc368d",
        "Lepidosauria" = "#c49510",
        "Ascidiacea" = "#43bfed",
        "Chondrichthyes" = "#eb651b",
        "Crocodylia" = "#399338"
      )
    ) +
    theme(
      axis.text.x = element_text(hjust = 0.5, colour = "black"),
      axis.text.y = element_text(hjust = 1, colour = "black"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "none",
      plot.caption = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5, size = 3)
    )
}

## =========================
## Wrapper functions to keep your original naming
## =========================
Ne_plotFun <- function(data, X_value, Y_value, X_label, Y_label) {
  pgls_scatter_plot(data, tree, X_value, Y_value, X_label, Y_label, log2_x = TRUE)
}

dNdS_plotFun <- function(data, X_value, Y_value, X_label, Y_label) {
  # dN/dS is NOT log2 transformed in your original code
  pgls_scatter_plot(data, tree, X_value, Y_value, X_label, Y_label, log2_x = FALSE)
}

Longevity_plotFun <- function(data, X_value, Y_value, X_label, Y_label) {
  pgls_scatter_plot(data, tree, X_value, Y_value, X_label, Y_label, log2_x = TRUE)
}

BodyLength_plotFun <- function(data, X_value, Y_value, X_label, Y_label) {
  pgls_scatter_plot(data, tree, X_value, Y_value, X_label, Y_label, log2_x = TRUE)
}

cellType_plotFun <- function(data, X_value, Y_value, X_label, Y_label) {
  pgls_scatter_plot(data, tree, X_value, Y_value, X_label, Y_label, log2_x = TRUE)
}

## =========================
## Figure panels (your original intent)
## =========================
BsuperpolyA <- Ne_plotFun(APA_diversityInfoMerge, "Ne", "Cmean", "log2(Ne)", "Minor APA usage")

Ne_minorUsage_APA_BUSCO   <- Ne_plotFun(APA_diversityInfo, "Ne", "Bmean", "log2(Ne)", "Minor APA usage")
dNdS_minorUsage_APA_BUSCO <- dNdS_plotFun(APA_diversityInfo, "dNdS_BUSCO", "Bmean", "dNdS", "Minor APA usage")

## =========================
## Correlation tests (Spearman) for multiple y vars
## =========================
APArun_cor_tests <- function(data, x_var, y_vars) {
  # Returns a named list of results per y variable
  lapply(setNames(y_vars, y_vars), function(y_var) {
    test <- suppressWarnings(cor.test(data[[x_var]], data[[y_var]], method = "spearman", exact = FALSE))
    list(estimate = unname(test$estimate), p.value = test$p.value)
  })
}

## =========================
## PGLS p-value extractors (Ne/log2 vs dNdS raw)
## =========================
PGLS_p <- function(data, X_value, Y_value, log2_x = TRUE) {
  data2 <- data %>% filter(!is.na(.data[[X_value]]), !is.na(.data[[Y_value]]))
  comp  <- make_comp_data(tree, data2, name_col = "SpeciesTreeName")
  model <- fit_pgls(comp, x = X_value, y = Y_value, log2_x = log2_x)
  summary(model)$coefficients[2, 4]
}

## =========================
## Compute PGLS p-values (example: y = Bmean)
## =========================
Y_value <- "Bmean"

P_pgls <- c(
  PGLS_p(brain,  "Ne",          Y_value, log2_x = TRUE),
  PGLS_p(brain,  "BodyLength",  Y_value, log2_x = TRUE),
  PGLS_p(brain,  "Longevity",   Y_value, log2_x = TRUE),
  PGLS_p(brain,  "dNdS_BUSCO",  Y_value, log2_x = FALSE),

  PGLS_p(Ovary,  "Ne",          Y_value, log2_x = TRUE),
  PGLS_p(Ovary,  "BodyLength",  Y_value, log2_x = TRUE),
  PGLS_p(Ovary,  "Longevity",   Y_value, log2_x = TRUE),
  PGLS_p(Ovary,  "dNdS_BUSCO",  Y_value, log2_x = FALSE),

  PGLS_p(Testis, "Ne",          Y_value, log2_x = TRUE),
  PGLS_p(Testis, "BodyLength",  Y_value, log2_x = TRUE),
  PGLS_p(Testis, "Longevity",   Y_value, log2_x = TRUE),
  PGLS_p(Testis, "dNdS_BUSCO",  Y_value, log2_x = FALSE)
)

## =========================
## Spearman correlations (y = Bmean)
## =========================
y_vars <- c("Bmean")

brain_Ne         <- APArun_cor_tests(brain,  "Ne",         y_vars)
brain_BodyLength <- APArun_cor_tests(brain,  "BodyLength", y_vars)
brain_Longevity  <- APArun_cor_tests(brain,  "Longevity",  y_vars)
brain_dNdS       <- APArun_cor_tests(brain,  "dNdS_BUSCO", y_vars)

ovary_Ne         <- APArun_cor_tests(Ovary,  "Ne",         y_vars)
ovary_BodyLength <- APArun_cor_tests(Ovary,  "BodyLength", y_vars)
ovary_Longevity  <- APArun_cor_tests(Ovary,  "Longevity",  y_vars)
ovary_dNdS       <- APArun_cor_tests(Ovary,  "dNdS_BUSCO", y_vars)

testis_Ne         <- APArun_cor_tests(Testis, "Ne",         y_vars)
testis_BodyLength <- APArun_cor_tests(Testis, "BodyLength", y_vars)
testis_Longevity  <- APArun_cor_tests(Testis, "Longevity",  y_vars)
testis_dNdS       <- APArun_cor_tests(Testis, "dNdS_BUSCO", y_vars)

## =========================
## Assemble result table
## =========================
num_proxies <- 4
num_tissues <- 3
num_y_vars  <- length(y_vars)

proxies <- rep(rep(c("Ne", "BodyLength", "Longevity", "dNdS"), each = num_y_vars), times = num_tissues)
tissue  <- rep(c("brain", "Ovary", "Testis"), each = num_proxies * num_y_vars)
variables <- rep(y_vars, times = num_proxies * num_tissues)

cor_values <- c(
  sapply(brain_Ne,         `[[`, "estimate"),
  sapply(brain_BodyLength, `[[`, "estimate"),
  sapply(brain_Longevity,  `[[`, "estimate"),
  sapply(brain_dNdS,       `[[`, "estimate"),

  sapply(ovary_Ne,         `[[`, "estimate"),
  sapply(ovary_BodyLength, `[[`, "estimate"),
  sapply(ovary_Longevity,  `[[`, "estimate"),
  sapply(ovary_dNdS,       `[[`, "estimate"),

  sapply(testis_Ne,         `[[`, "estimate"),
  sapply(testis_BodyLength, `[[`, "estimate"),
  sapply(testis_Longevity,  `[[`, "estimate"),
  sapply(testis_dNdS,       `[[`, "estimate")
)

p_values <- c(
  sapply(brain_Ne,         `[[`, "p.value"),
  sapply(brain_BodyLength, `[[`, "p.value"),
  sapply(brain_Longevity,  `[[`, "p.value"),
  sapply(brain_dNdS,       `[[`, "p.value"),

  sapply(ovary_Ne,         `[[`, "p.value"),
  sapply(ovary_BodyLength, `[[`, "p.value"),
  sapply(ovary_Longevity,  `[[`, "p.value"),
  sapply(ovary_dNdS,       `[[`, "p.value"),

  sapply(testis_Ne,         `[[`, "p.value"),
  sapply(testis_BodyLength, `[[`, "p.value"),
  sapply(testis_Longevity,  `[[`, "p.value"),
  sapply(testis_dNdS,       `[[`, "p.value")
)

Result <- data.frame(
  proxies = proxies,
  tissue = tissue,
  variables = variables,
  cor = cor_values,
  P = p_values,
  P_pgls = P_pgls
)

## =========================
## Assign color/shape based on (Spearman P, PGLS P)
## =========================
Result_color <- Result %>%
  rowwise() %>%
  mutate(
    # shape encodes tissue (as in your original: Ovary=0, brain=1, Testis=2)
    shape = case_when(
      tissue == "brain"  ~ 1,
      tissue == "Ovary"  ~ 0,
      tissue == "Testis" ~ 2,
      TRUE ~ NA_real_
    ),
    # color encodes significance:
    # red: PGLS significant; black: Spearman significant only; grey: none
    color = case_when(
      P_pgls < 0.05 ~ "red",
      P < 0.05 & P_pgls >= 0.05 ~ "black",
      TRUE ~ "grey"
    )
  ) %>%
  ungroup()

tissue_color <- ggplot(
  Result_color,
  aes(
    x = factor(proxies, levels = c("Ne", "Longevity", "BodyLength", "dNdS")),
    y = cor,
    shape = factor(shape)
  )
) +
  geom_point(aes(color = color), size = 5) +
  scale_shape_manual(values = c("0" = 0, "1" = 1, "2" = 2)) +
  scale_color_manual(values = c("red" = "red", "black" = "black", "grey" = "grey")) +
  theme_bw() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = "", y = "Correlation between minor APA usage and estimated proxies") +
  theme(
    axis.text.x = element_text(size = 10, hjust = 0.5, colour = "black"),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

## =========================
## Combine panels
## =========================
## IMPORTANT:
## Your original ggarrange uses objects that are not defined in the pasted code:
## Ne_minorUsage, Longevity_minorUsage, BodyLength_minorUsage, dNdS_minorUsage
## Replace them with the objects you actually created above.
ggarrange(
  BsuperpolyA,
  Ne_minorUsage_APA_BUSCO,
  dNdS_minorUsage_APA_BUSCO,
  Ne_minorUsage_APA_all,
  dNdS_minorUsage_APA_all,
  tissue_color,
  nrow = 2, ncol = 3, align = "hv"
)
