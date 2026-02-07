## =========================================================
## Libraries
## =========================================================
library(ggplot2)
library(readxl)
library(ggpubr)
library(dplyr)
library(tidyverse)

library(ape)
library(treeplyr)
library(caper)

## =========================================================
## Load phylogeny
## =========================================================
tree <- read.tree(file = "Tree.newick")

## =========================================================
## Helper: build comparative.data after matching data to tree tips
## =========================================================
make_comp_data <- function(tree, data, name_col = "SpeciesTreeName") {
  # Keep rows with valid species names
  data <- data %>% filter(!is.na(.data[[name_col]]))

  # Match tree tips with the data; tree may be pruned automatically
  merged <- make.treedata(tree = tree, data = data, name_column = name_col)

  # Ensure names column exactly equals the (possibly pruned) tip labels
  merged$dat[[name_col]] <- merged$phy$tip.label

  comparative.data(
    phy = merged$phy,
    data = as.data.frame(merged$dat),
    names.col = name_col,
    vcv = TRUE,
    na.omit = FALSE,
    warn.dropped = TRUE
  )
}

## =========================================================
## Helper: formatting p-values for display
## =========================================================
fmt_p <- function(p, digits = 5) {
  if (is.na(p)) return("NA")
  if (p < 0.01) return(formatC(p, format = "e", digits = digits))
  format(p, digits = digits)
}

## =========================================================
## Helper: Spearman correlation label (computed on raw x and y)
## =========================================================
spearman_label <- function(data, x, y) {
  ct <- suppressWarnings(cor.test(data[[x]], data[[y]], method = "spearman", exact = FALSE))
  rho <- unname(ct$estimate)
  paste0("Spearman = ", format(rho, digits = 5), "; P = ", fmt_p(ct$p.value))
}

## =========================================================
## Helper: fit PGLS model (log2 transform on x is optional)
## =========================================================
fit_pgls <- function(comp_data, x, y, log2_x = TRUE) {
  rhs <- if (log2_x) paste0("log2(", x, ")") else paste0("(", x, ")")
  fml <- as.formula(paste(y, "~", rhs))
  pgls(fml, data = comp_data, lambda = "ML")
}

## =========================================================
## Unified plotting function:
## - phylogeny-corrected regression (PGLS)
## - title includes PGLS pseudo-R2 + P-value and Spearman rho + P-value
## =========================================================
pgls_scatter_plot <- function(data, tree, x, y, x_label, y_label, log2_x = TRUE) {

  # Remove NA in x/y
  data2 <- data %>% filter(!is.na(.data[[x]]), !is.na(.data[[y]]))

  # Build comparative data and fit PGLS
  comp  <- make_comp_data(tree, data2, name_col = "SpeciesTreeName")
  model <- fit_pgls(comp, x = x, y = y, log2_x = log2_x)

  # Print full PGLS summary (same behavior as your original code)
  print(summary(model))

  # P-value for slope term (2nd coefficient)
  p_pgls <- summary(model)$coefficients[2, 4]

  # Robust pseudo-R2 for PGLS (works even if r.squared is unavailable)
  y_obs <- comp$data[[y]]
  y_fit <- fitted(model)
  pseudo_r2 <- suppressWarnings(cor(y_obs, y_fit, use = "complete.obs")^2)

  # Plot x-axis values (log2 transform optional)
  x_plot <- if (log2_x) log2(data2[[x]]) else data2[[x]]

  title_txt <- paste0(
    "PGLS: R2 = ", format(pseudo_r2, digits = 5),
    "; P = ", fmt_p(p_pgls),
    " ; ",
    spearman_label(data2, x, y)
  )

  ggplot(data2, aes(x = x_plot, y = .data[[y]])) +
    geom_point(aes(color = class), alpha = 1, size = 3, shape = 20) +
    geom_smooth(method = "lm", colour = "black", se = FALSE, linewidth = 1) +
    ggtitle(title_txt) +
    theme_bw() +
    labs(x = x_label, y = y_label) +
    scale_color_manual(values = c(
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
    )) +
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

## =========================================================
## Wrappers (keep your original function names)
## =========================================================
Ne_plotFun <- function(data, X_value, Y_value, X_label, Y_label) {
  pgls_scatter_plot(data, tree, X_value, Y_value, X_label, Y_label, log2_x = TRUE)
}

dNdS_plotFun <- function(data, X_value, Y_value, X_label, Y_label) {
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

## =========================================================
## Load AS datasets
## =========================================================
AS_diversityInfo <- read_excel("AS_diversityInfo.xlsx") %>%
  filter(tissue %in% c("brain", "head"))

Testis <- read_excel("AS_diversityInfo_Testis.xlsx")
Ovary  <- read_excel("AS_diversityInfo_Ovary.xlsx")

## Define "brain" dataset used later (in your original code it was assumed to exist)
brain <- AS_diversityInfo

## =========================================================
## Scatter plots (AS; brain/head; BUSCO)
## =========================================================
Ne_minorUsage_AS_BUSCO   <- Ne_plotFun(AS_diversityInfo, "Ne", "Bmean", "log2(Ne)", "Minor AS usage")
dNdS_minorUsage_AS_BUSCO <- dNdS_plotFun(AS_diversityInfo, "dNdS_BUSCO", "Bmean", "dNdS", "Minor AS usage")

## These four are required in your final ggarrange()
Ne_minorUsage        <- Ne_plotFun(brain, "Ne", "Bmean", "log2(Ne)", "Minor AS usage")
Longevity_minorUsage <- Longevity_plotFun(brain, "Longevity", "Bmean", "log2(Longevity)", "Minor AS usage")
BodyLength_minorUsage <- BodyLength_plotFun(brain, "BodyLength", "Bmean", "log2(BodyLength)", "Minor AS usage")
dNdS_minorUsage      <- dNdS_plotFun(brain, "dNdS_BUSCO", "Bmean", "dNdS", "Minor AS usage")

## =========================================================
## Spearman test helper (returns named list)
## =========================================================
ASrun_cor_tests <- function(data, x_var, y_vars) {
  lapply(setNames(y_vars, y_vars), function(y_var) {
    test <- suppressWarnings(cor.test(data[[x_var]], data[[y_var]], method = "spearman", exact = FALSE))
    list(estimate = unname(test$estimate), p.value = test$p.value)
  })
}

## =========================================================
## Extract PGLS slope p-value (log2 optional)
## =========================================================
PGLS_p <- function(data, X_value, Y_value, log2_x = TRUE) {
  data2 <- data %>% filter(!is.na(.data[[X_value]]), !is.na(.data[[Y_value]]))
  comp  <- make_comp_data(tree, data2, name_col = "SpeciesTreeName")
  model <- fit_pgls(comp, x = X_value, y = Y_value, log2_x = log2_x)
  summary(model)$coefficients[2, 4]
}

## =========================================================
## Compute PGLS p-values for each tissue × proxy (y = Bmean)
## =========================================================
Y_value <- "Bmean"

P_pgls <- c(
  PGLS_p(brain,  "Ne",         Y_value, log2_x = TRUE),
  PGLS_p(brain,  "BodyLength", Y_value, log2_x = TRUE),
  PGLS_p(brain,  "Longevity",  Y_value, log2_x = TRUE),
  PGLS_p(brain,  "dNdS_BUSCO", Y_value, log2_x = FALSE),

  PGLS_p(Ovary,  "Ne",         Y_value, log2_x = TRUE),
  PGLS_p(Ovary,  "BodyLength", Y_value, log2_x = TRUE),
  PGLS_p(Ovary,  "Longevity",  Y_value, log2_x = TRUE),
  PGLS_p(Ovary,  "dNdS_BUSCO", Y_value, log2_x = FALSE),

  PGLS_p(Testis, "Ne",         Y_value, log2_x = TRUE),
  PGLS_p(Testis, "BodyLength", Y_value, log2_x = TRUE),
  PGLS_p(Testis, "Longevity",  Y_value, log2_x = TRUE),
  PGLS_p(Testis, "dNdS_BUSCO", Y_value, log2_x = FALSE)
)

## =========================================================
## Spearman correlations (y = Bmean)
## =========================================================
y_vars <- c("Bmean")

brain_Ne         <- ASrun_cor_tests(brain,  "Ne",         y_vars)
brain_BodyLength <- ASrun_cor_tests(brain,  "BodyLength", y_vars)
brain_Longevity  <- ASrun_cor_tests(brain,  "Longevity",  y_vars)
brain_dNdS       <- ASrun_cor_tests(brain,  "dNdS_BUSCO",  y_vars)

ovary_Ne         <- ASrun_cor_tests(Ovary,  "Ne",         y_vars)
ovary_BodyLength <- ASrun_cor_tests(Ovary,  "BodyLength", y_vars)
ovary_Longevity  <- ASrun_cor_tests(Ovary,  "Longevity",  y_vars)
ovary_dNdS       <- ASrun_cor_tests(Ovary,  "dNdS_BUSCO",  y_vars)

testis_Ne         <- ASrun_cor_tests(Testis, "Ne",         y_vars)
testis_BodyLength <- ASrun_cor_tests(Testis, "BodyLength", y_vars)
testis_Longevity  <- ASrun_cor_tests(Testis, "Longevity",  y_vars)
testis_dNdS       <- ASrun_cor_tests(Testis, "dNdS_BUSCO",  y_vars)

## =========================================================
## Assemble results table
## =========================================================
proxies   <- rep(c("Ne", "BodyLength", "Longevity", "dNdS"), times = 3)
tissue    <- rep(c("brain", "Ovary", "Testis"), each = 4)
variables <- rep("Bmean", times = 12)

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

## =========================================================
## Assign plotting aesthetics (shape by tissue; color by significance)
## =========================================================
Result_color <- Result %>%
  mutate(
    shape = case_when(
      tissue == "brain"  ~ 1,
      tissue == "Ovary"  ~ 0,
      tissue == "Testis" ~ 2,
      TRUE ~ NA_real_
    ),
    # red = PGLS significant; black = Spearman significant only; grey = not significant
    color = case_when(
      P_pgls < 0.05 ~ "red",
      P < 0.05 & P_pgls >= 0.05 ~ "black",
      TRUE ~ "grey"
    )
  )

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
  labs(x = "", y = "Correlation between the minor AS usage and the estimated proxies") +
  theme(
    axis.text.x = element_text(size = 10, hjust = 0.5, colour = "black"),
    axis.text.y = element_text(size = 10, hjust = 1, colour = "black"),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

## =========================================================
## Combine panels
## =========================================================
ggarrange(
  Ne_minorUsage,
  Longevity_minorUsage,
  BodyLength_minorUsage,
  dNdS_minorUsage,
  tissue_color,
  nrow = 2, ncol = 3, align = "hv"
)
