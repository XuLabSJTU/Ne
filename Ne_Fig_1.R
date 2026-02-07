# ============================================================
# Figure 1 pipeline (Tree + heatmaps + PGLS scatter plots)
# Polished version with English comments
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
  library(geiger)
  library(treeplyr)
  library(caper)
  library(pheatmap)
  library(grid)
  library(rotl)
})

# -----------------------------
# 0) User-defined paths (EDIT)
# -----------------------------
ROOT_DIR  <- ""
TREE_DIR  <- file.path(ROOT_DIR, "PhylogeneticTree")
FIG_DIR   <- file.path(ROOT_DIR, "Figure")

# Helper: read xlsx from TREE_DIR unless otherwise specified
read_tree_xlsx <- function(fname) read_excel(file.path(TREE_DIR, fname))

# ============================================================
# Part A) Build and plot an Open Tree of Life (OTL) subtree
# ============================================================

setwd(TREE_DIR)

species_names <- c(
  "Apis mellifera mellifera",
  "Bombus terrestris terrestris",
  "Bos taurus",
  "Caenorhabditis briggsae",
  "Caenorhabditis elegans",
  "Canis lupus familiaris",
  "Carlito syrichta",
  "Chlorocebus sabaeus",
  "Clupea harengus",
  "Daphnia pulex",
  "Drosophila melanogaster",
  "Drosophila pseudoobscura pseudoobscura",
  "Ficedula albicollis",
  "Gorilla gorilla",
  "Heliconius melpomene",
  "Homo sapiens",
  "Macaca mulatta",
  "Microcebus murinus",
  "Mus musculus",
  "Ornithorhynchus anatinus",
  "Pan troglodytes troglodytes",
  "Pongo abelii",
  "Pristionchus pacificus",
  "Rattus norvegicus",
  "Aedes aegypti",
  "Anas platyrhynchos",
  "Anolis carolinensis",
  "Anopheles gambiae",
  "Anoplophora glabripennis",
  "Apteryx owenii",
  "Astyanax mexicanus",
  "Calidris pugnax",
  "Callithrix jacchus",
  "Capra hircus cretica",
  "Cricetulus barabensis griseus",
  "Culicoides sonorensis",
  "Danio rerio",
  "Dendroctonus ponderosae",
  "Dromaius novaehollandiae",
  "Drosophila simulans",
  "Drosophila yakuba",
  "Gallus gallus",
  "Gambusia affinis",
  "Heterocephalus glaber",
  "Ictalurus punctatus",
  "Manacus vitellinus",
  "Mastacembelus armatus",
  "Melitaea cinxia",
  "Melopsittacus undulatus",
  "Monodelphis domestica",
  "Mustela putorius furo",
  "Oryctolagus cuniculus",
  "Parus major",
  "Phascolarctos cinereus",
  "Poecilia mexicana",
  "Sarcophilus harrisii",
  "Scophthalmus maximus",
  "Seriola dumerili",
  "Solenopsis invicta",
  "Sphenodon punctatus",
  "Sus scrofa",
  "Tribolium castaneum",
  "Ursus americanus",
  "Xiphophorus maculatus",
  "Anser brachyrhynchus",
  "Ciona intestinalis",
  "Ciona savignyi",
  "Acromyrmex echinatior",
  "Acyrthosiphon pisum",
  "Apis cerana",
  "Apis florea",
  "Athalia rosae",
  "Blattella germanica",
  "Bombyx mori",
  "Callorhinchus milii",
  "Camponotus floridanus",
  "Cephus cinctus",
  "Ceratitis capitata",
  "Cimex lectularius",
  "Crocodylus porosus",
  "Cryptotermes secundus",
  "Drosophila grimshawi",
  "Drosophila suzukii",
  "Equus caballus",
  "Halyomorpha halys",
  "Harpegnathos saltator",
  "Leptinotarsa decemlineata",
  "Linepithema humile",
  "Loxodonta africana",
  "Lucilia cuprina",
  "Megachile rotundata",
  "Musca domestica",
  "Nasonia vitripennis",
  "Onthophagus taurus",
  "Orussus abietinus",
  "Pogonomyrmex barbatus",
  "Polistes canadensis",
  "Polistes dominula",
  "Trichogramma pretiosum",
  "Zootermopsis nevadensis"
)

# Match species names to OpenTree taxonomy (TNRS)
taxa <- tnrs_match_names(names = species_names)

# Create a lookup table for matched taxa (optional, useful for debugging)
treeResult <- data.frame(taxa)
treeResult$ott_name <- unique_name(taxa)
treeResult$ott_id   <- taxa$ott_id

# Build the induced subtree from the list of ott_ids
tree_otl <- tol_induced_subtree(ott_ids = ott_id(taxa))

# Clean tip labels: remove OTT ids and underscores for readability
tree_otl$tip.label <- strip_ott_ids(tree_otl$tip.label, remove_underscores = TRUE)

# Add branch lengths (OTL tree often has no explicit branch lengths)
tree_with_lengths <- compute.brlen(tree_otl)

# Plot the tree
plot(tree_with_lengths,
     cex = 0.5,
     label.offset = 1,
     no.margin = TRUE,
     font = 1,
     show.tip.label = TRUE)

# ============================================================
# Part B/C) Heatmaps aligned to a fixed species order
# ============================================================

# ---------- B1) Heatmap: RNA-seq reads across datasets ----------
speciesTreeOrder   <- read_tree_xlsx("speciesTree.xlsx")
speciesRNAseqReads <- read_tree_xlsx("speciesRNAseqReads.xlsx")

# Join by shared species field(s); ensure consistent ordering using speciesTreeOrder
reads_df <- inner_join(speciesTreeOrder, speciesRNAseqReads, by = intersect(names(speciesTreeOrder), names(speciesRNAseqReads)))

# Keep columns to display (edit if needed)
reads_df <- reads_df[, c("Species", "CAGE", "polyA", "brain", "ovary", "testis")]

# Convert to matrix for pheatmap
rownames(reads_df) <- reads_df$Species
reads_mat <- as.matrix(reads_df[, -1])

# Define a custom color palette
reads_palette <- colorRampPalette(c("#C7D5C3", "#9AAD99", "#85A982", "#35704A"))(100)

# Draw heatmap (no clustering: preserve tree/order)
pheatmap(reads_mat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         fontsize = 8,
         cellwidth = 10,
         cellheight = 4,
         color = reads_palette,
         border_color = "black",
         na_col = "white",
         show_rownames = FALSE,
         show_colnames = FALSE)

# ---------- B2/C) Heatmap: species traits (one at a time) ----------
speciesTreeOrder2      <- read_tree_xlsx("speciesTree.xlsx")
SpeciesInfo_RNAseqInfo <- read_tree_xlsx("SpeciesInfo_RNAseqInfo.xlsx")

trait_df <- inner_join(speciesTreeOrder2, SpeciesInfo_RNAseqInfo,
                       by = intersect(names(speciesTreeOrder2), names(SpeciesInfo_RNAseqInfo)))

rownames(trait_df) <- trait_df$Species

# NOTE:
# Your original script overwrote (data2, color_palette) multiple times and only plotted once.
# Below is a clean helper that plots one trait (or a trait block) each time.

plot_trait_heatmap <- function(mat, palette,
                               cellwidth = 10, cellheight = 4,
                               show_rownames = FALSE, show_colnames = FALSE) {
  pheatmap(mat,
           cluster_rows = FALSE,
           cluster_cols = FALSE,
           fontsize = 8,
           cellwidth = cellwidth,
           cellheight = cellheight,
           color = palette,
           border_color = "black",
           na_col = "white",
           show_rownames = show_rownames,
           show_colnames = show_colnames)
}

# Example 1: Coding genes number (column 17 in your file)
coding_mat <- as.matrix(trait_df[, 17, drop = FALSE])
coding_pal <- colorRampPalette(c("#e8cbc0", "#636fa4"))(100)
plot_trait_heatmap(coding_mat, coding_pal)

# Example 2: BUSCO genes (column 18 in your file)
busco_mat <- as.matrix(trait_df[, 18, drop = FALSE])
busco_pal <- colorRampPalette(c("#fffbd5", "#b20a2c"))(100)
plot_trait_heatmap(busco_mat, busco_pal)

# Example 3: Ne (column 6 in your file)
ne_mat <- as.matrix(trait_df[, 6, drop = FALSE])
ne_pal <- colorRampPalette(c("#99CCFF", "#6699CC", "#006699", "#003366"))(100)
plot_trait_heatmap(ne_mat, ne_pal)

# Example 4: dN/dS (columns 8:9 in your file)
dnds_mat <- as.matrix(trait_df[, 8:9, drop = FALSE])
dnds_pal <- colorRampPalette(c("#CCCCFF", "#9999CC", "#9966CC", "#663399"))(100)
plot_trait_heatmap(dnds_mat, dnds_pal)

# Example 5: Longevity (column 14)
lon_mat <- as.matrix(trait_df[, 14, drop = FALSE])
lon_pal <- colorRampPalette(c("#BCD1BC", "#97D1A0", "#1E803D"))(100)
plot_trait_heatmap(lon_mat, lon_pal)

# Example 6: Body length (column 15)
bl_mat <- as.matrix(trait_df[, 15, drop = FALSE])
bl_pal <- colorRampPalette(c("#FFCC99", "#FF9966", "#FF6600"))(100)
plot_trait_heatmap(bl_mat, bl_pal)

# ============================================================
# Part D/E/F) PGLS scatter plots: Ne vs (Longevity / BodyLength / dN/dS / cellType)
# ============================================================

# Load your phylogenetic tree used for PGLS
tree <- read.tree(file.path(TREE_DIR, "Tree.newick"))

# Helper: format R^2 and P from a linear model-like object
format_r2_p <- function(model) {
  r2 <- summary(model)$r.squared
  p  <- summary(model)$coefficients[2, 4]
  if (!is.na(p) && p < 0.01) {
    paste("=", format(r2, digits = 5), "P =", formatC(p, format = "e", digits = 5))
  } else {
    paste("=", format(r2, digits = 5), "P =", format(p, digits = 5))
  }
}

# Helper: Spearman correlation text
format_spearman <- function(df, x, y) {
  ct <- cor.test(df[[x]], df[[y]], method = "spearman", exact = FALSE)
  rho <- unname(ct$estimate)
  p   <- ct$p.value
  if (!is.na(p) && p < 0.01) {
    paste("Spearman =", format(rho, digits = 5), "P =", formatC(p, format = "e", digits = 5))
  } else {
    paste("Spearman =", format(rho, digits = 5), "P =", format(p, digits = 5))
  }
}

# Core PGLS plotting function (replaces multiple near-duplicate functions)
# - x is log2(Ne) by default
# - y can be log2-transformed or rescaled (e.g., /365 or /100) before plotting
pgls_scatter <- function(df, tree, x_var, y_var,
                         x_label, y_label,
                         y_transform = function(v) v,
                         y_plot_transform = function(v) v,
                         x_transform = function(v) log2(v),
                         y_for_spearman = NULL) {

  # Drop NA rows
  df <- df %>%
    filter(!is.na(.data[[x_var]]), !is.na(.data[[y_var]]))

  # Prepare a working copy with transformed variables
  df2 <- df %>%
    mutate(
      x_tr = x_transform(.data[[x_var]]),
      y_tr = y_transform(.data[[y_var]])
    )

  # Build comparative.data for PGLS (do NOT overwrite species names)
  comp <- comparative.data(
    phy = tree,
    data = df2,
    names.col = "SpeciesTreeName",
    vcv = TRUE,
    na.omit = FALSE,
    warn.dropped = TRUE
  )

  # Fit PGLS on transformed variables
  pgls_model <- pgls(y_tr ~ x_tr, data = comp, lambda = "ML")
  print(summary(pgls_model))

  # Spearman computed on raw variables unless specified otherwise
  spearman_text <- if (is.null(y_for_spearman)) {
    format_spearman(df2, x_var, y_var)
  } else {
    format_spearman(df2, x_var, y_for_spearman)
  }

  # Plot (you can choose to log-transform y in the plotting layer)
  ggplot(df2, aes(x = x_tr, y = y_plot_transform(y_tr))) +
    geom_point(aes(color = class), alpha = 1, size = 3, shape = 20) +
    geom_smooth(method = "lm", colour = "black", se = FALSE, linewidth = 1) +
    labs(x = x_label, y = y_label) +
    ggtitle(substitute(
      paste("PGLS", pgls_eq, ";", spearman),
      list(pgls_eq = format_r2_p(pgls_model),
           spearman = spearman_text)
    )) +
    scale_color_manual(values = c(
      "Insecta" = "#783a3e", "Mammalia" = "#3690bf", "Chromadorea" = "#afb13a",
      "Actinopteri" = "#bf1920", "Branchiopoda" = "#cea6b7", "Aves" = "#bc368d",
      "Lepidosauria" = "#c49510", "Ascidiacea" = "#43bfed",
      "Chondrichthyes" = "#eb651b", "Crocodylia" = "#399338"
    )) +
    theme_bw() +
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

# Load trait table (already loaded above as SpeciesInfo_RNAseqInfo in heatmap section)
# Ensure SpeciesTreeName exists; if not, edit accordingly.
df_traits <- SpeciesInfo_RNAseqInfo

# (1) Ne vs Longevity (convert days to years: /365), plot as log2(years)
Ne_Longevity <- pgls_scatter(
  df = df_traits, tree = tree,
  x_var = "Ne", y_var = "Longevity",
  x_label = "log2(Ne)", y_label = "Longevity (years)",
  y_transform = function(v) v / 365,
  y_plot_transform = function(v) log2(v)
)

# (2) Ne vs BodyLength (convert cm to m if needed: /100), plot as log2(m)
Ne_BodyLength <- pgls_scatter(
  df = df_traits, tree = tree,
  x_var = "Ne", y_var = "BodyLength",
  x_label = "log2(Ne)", y_label = "Body length (m)",
  y_transform = function(v) v / 100,
  y_plot_transform = function(v) log2(v)
)

# (3) Ne vs cellType (plot log2(cellType))
Ne_cellType <- pgls_scatter(
  df = df_traits, tree = tree,
  x_var = "Ne", y_var = "cellType",
  x_label = "log2(Ne)", y_label = "cellType",
  y_transform = function(v) v,
  y_plot_transform = function(v) log2(v)
)

# (4) Ne vs dNdS variables (no y log transform here)
Ne_dNdS <- pgls_scatter(
  df = df_traits, tree = tree,
  x_var = "Ne", y_var = "dNdS",
  x_label = "log2(Ne)", y_label = "dN/dS",
  y_transform = function(v) v,
  y_plot_transform = function(v) v
)

Ne_dNdS_ortholog <- pgls_scatter(
  df = df_traits, tree = tree,
  x_var = "Ne", y_var = "dNdS_ortholog",
  x_label = "log2(Ne)", y_label = "dN/dS (ortholog)",
  y_transform = function(v) v,
  y_plot_transform = function(v) v
)

Ne_dNdS_BUSCO <- pgls_scatter(
  df = df_traits, tree = tree,
  x_var = "Ne", y_var = "dNdS_BUSCO",
  x_label = "log2(Ne)", y_label = "dN/dS (BUSCO)",
  y_transform = function(v) v,
  y_plot_transform = function(v) v
)

# Print plots (optional)
print(Ne_Longevity)
print(Ne_BodyLength)
print(Ne_cellType)
print(Ne_dNdS)
print(Ne_dNdS_ortholog)
print(Ne_dNdS_BUSCO)

# Example extra Spearman check (keep your original line, but make sure column exists)
# cor.test(df_traits$Ne, df_traits$dNdS_BUSCO999, method = "spearman", exact = FALSE)

# Combine selected panels into one figure
ggarrange(
  Ne_Longevity, Ne_BodyLength, Ne_dNdS_BUSCO, Ne_dNdS_ortholog,
  nrow = 4, ncol = 1, align = "hv"
)
