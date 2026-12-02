# =============================================================================
# report_helpers.R -- settings for the labelled occurrence Manhattan (13_manhattan_fuma_style.R) and the loci
# table (11_loci_table.R), plus the GWAS helpers shared with summary_stats/reporting/ (summary_stats/R/):
# thresholds and palette, distance clumping, figure caching, nearest-gene lookup (Ensembl v86), published
# kidney-stone loci (Cao 2025, Lovegrove 2025, GWAS Catalog), FUMA locus placement on GRCh38, the FUMA-labelled
# Manhattan, the IVW vs MR-MEGA inset, and the hand-curated locus label lists.
# Sourced after config_local.R; the calling script defines .rs (the harmonised rsID map) before use.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

# ---- settings ----
NEWMA_DIR <- DIR_META                           # occurrence meta-analysis working directory
FUMA_DIR  <- DIR_FUMA                           # FUMA SNP2GENE job folders
OUT       <- file.path(DIR_META, "plots")
REF_DIR   <- OM_REF                             # summary_stats/reference
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Cache key component for figures: a change rebuilds cached figures.
PLOT_VERSION   <- "1"

# ---- shared helpers (summary_stats/R/) ----
SS_R <- file.path(dirname(OM_DIR), "R")
source(file.path(SS_R, "gwas_core.R"))               # thresholds, palette, clumping, caching, gene lookup, label layout
source(file.path(SS_R, "gwas_manhattan.R"))          # published loci, FUMA loci on GRCh38, fuma_manhattan()
source(file.path(SS_R, "gwas_occurrence_labels.R"))  # hand-curated locus labels and known / novel lists
