# Load necessary libraries
library(ggplot2)
library(readxl)
library(ggpubr)
library(rlang)
library(dplyr)
library(reshape2)
library(writexl)
library(gridExtra)
library(scales)
library(ape)         # Phylogenetic tree handling
library(geiger)      # Comparative methods
library(treeplyr)
library(caper)       # PGLS analysis
library(tidyverse)
library(ppcor)
# library(piecewiseSEM)
library(phylopath)
library(nlme)

# Read phylogenetic tree
tree <- read.tree(file = "Tree.newick")

# Read diversity info datasets
ATS_diversityInfoCAGE <- read_excel("ATS_diversityInfo.xlsx")
AS_diversityInfoCAGE  <- read_excel("AS_diversityInfo.xlsx")
APA_diversityInfoCAGE <- read_excel("APA_diversityInfo.xlsx")

#==============================
# Function for plotting PGLS and Spearman correlation
#==============================
dNdS_plotFun <- function(data, X_value, Y_value, X_label, Y_label) {
  
  # Remove rows with missing values
  data <- data[!is.na(data[[X_value]]) & !is.na(data[[Y_value]]), ]
  
  # Merge phylogenetic tree and data
  merge <- make.treedata(tree = tree, data = data, name_column = "SpeciesTreeName")
  merge$dat$SpeciesTreeName <- merge$phy$tip.label
  mydata <- as.data.frame(merge$dat)
  mytree <- merge$phy
  
  # Create comparative data object for PGLS
  merge2 <- comparative.data(
    phy = mytree, 
    data = mydata, 
    names.col = "SpeciesTreeName", 
    vcv = TRUE, 
    na.omit = FALSE, 
    warn.dropped = TRUE
  )
  
  # Fit PGLS model
  model.pgls <- pgls(as.formula(paste(Y_value, "~ (", X_value, ")")), data = merge2, lambda = "ML")
  slope <- coefficients(model.pgls)[2]
  intercept <- coefficients(model.pgls)[1]
  
  # Print full summary of PGLS model
  print(summary(model.pgls))
  
  # Calculate predicted y-values for plotting line
  x_min <- min(data[[X_value]], na.rm = TRUE)
  x_max <- max(data[[X_value]], na.rm = TRUE)
  y_start <- intercept + slope * x_min
  y_end   <- intercept + slope * x_max
  
  # Function to generate PGLS equation string with R^2 and P-value
  lm_eqn <- function(m) {
    r_squared <- summary(m)$r.squared
    p_value   <- summary(m)$coefficients[2, 4]
    if (p_value < 0.01) {
      paste("=", format(r_squared, digits = 5), "P =", formatC(p_value, format = "e", digits = 5))
    } else {
      paste("=", format(r_squared, digits = 5), "P =", format(p_value, digits = 5))
    }
  }
  
  # Function to generate Spearman correlation string
  spearmanCor <- function(data) {
    cor_test_result <- cor.test(data[[X_value]], data[[Y_value]], method = "spearman", exact = FALSE)
    cor_value <- cor_test_result$estimate
    p_value   <- cor_test_result$p.value
    if (p_value < 0.01) {
      paste("Spearman =", format(cor_value, digits = 5), "P =", formatC(p_value, format = "e", digits = 5))
    } else {
      paste("Spearman =", format(cor_value, digits = 5), "P =", format(p_value, digits = 5))
    }
  }
  
  # Create ggplot scatterplot with regression line and colored points by class
  ggplot(data, aes(x = .data[[X_value]], y = .data[[Y_value]])) +
    geom_point(aes(color = class), alpha = 1, size = 3, shape = 20) +
    geom_smooth(method = "lm", colour = "black", se = FALSE, linewidth = 1) +
    #geom_text(aes(label = Species), vjust = -1, size = 3) +
    #geom_segment(aes(x = x_min, y = y_start, xend = x_max, yend = y_end), color = "red", linewidth = 1) +
    ggtitle(substitute(
      paste("PGLS:", pgls_eq, ";", spearman), 
      list(pgls_eq = lm_eqn(model.pgls), spearman = spearmanCor(data))
    )) +
    theme_bw() +
    labs(x = X_label, y = Y_label) +
    scale_color_manual(values = c(
      "Insecta" = "#783a3e", "Mammalia" = "#3690bf", "Chromadorea" = "#afb13a", 
      "Actinopteri" = "#bf1920", "Branchiopoda" = "#cea6b7", "Aves" = "#bc368d", 
      "Lepidosauria" = "#c49510", "Ascidiacea" = "#43bfed", "Chondrichthyes" = "#eb651b", 
      "Crocodylia" = "#399338"
    )) +
    theme(
      axis.text.x = element_text(hjust = 0.5, colour = "black"),
      axis.text.y = element_text(hjust = 1, colour = "black"),
      plot.title = element_text(size = 10, hjust = 0.5),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_blank(),
      legend.position = "none",
      plot.caption = element_text(hjust = 0.5),
      panel.grid.minor = element_blank(),
      plot.subtitle = element_text(hjust = 0.5, size = 10)
    )
}

#==============================
# Filter ATS data for brain or head tissues and remove selected species
#==============================
ATS_diversityInfo <- subset(ATS_diversityInfoCAGE, tissue %in% c("brain", "head"))

# Remove specific species from the analysis
excluded_species <- c(
  "Homo_sapiens", "Macaca_mulatta", "Mus_musculus", "Rattus_norvegicus",
  "Gallus_gallus", "Danio_rerio", "Drosophila_melanogaster", 
  "Aedes_aegypti", "Caenorhabditis_elegans"
)

ATS_diversityInfo <- ATS_diversityInfo[!ATS_diversityInfo$SpeciesTreeName %in% excluded_species, ]

#==============================
# Plot PGLS and Spearman correlation for ATS minor usage vs dN/dS (BUSCO)
#==============================
dNdS_minorUsage_ATS_BUSCO <- dNdS_plotFun(
  ATS_diversityInfo, 
  X_value = "dNdS_BUSCO", 
  Y_value = "Bmean", 
  X_label = "dNdS", 
  Y_label = "Minor ATS usage"
)

print(dNdS_minorUsage_ATS_BUSCO)
