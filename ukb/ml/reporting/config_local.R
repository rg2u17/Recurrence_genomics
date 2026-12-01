## config_local.R: folders read and written by the reporting scripts, relative to the ml/ working directory.
## The UK Biobank caches/outputs of both recurrence definitions come from the pipeline; aou_results/ holds the
## aggregate All of Us results exported from the workbench (see README, "Prepared inputs").

# UK Biobank, one entry per recurrence definition (folders written by config_<definition>.R)
UKB_SETS <- list(
  icd_pair = list(cache = "cache_icd_pair",
                  out   = "outputs_icd_pair"),
  original = list(cache = "cache_original",
                  out   = "outputs_original"))
ADHOC_DIR <- "figures_adhoc"   # run_eau_head_to_head_ukb.R, 01_recurrence_levels.R

# All of Us external validation (aou/notebooks/07_ml_external_validation.ipynb): aou_results/<model set>/
# holds that set's <name>__<model set>.csv exports, and aou_results/paired/ the comparison of the two sets.
AOU_MODEL_SETS  <- c(icd_pair = "icd_pair_ma", original = "original_ma")   # MODEL_SET labels in 07
AOU_PAIRED_FILE <- file.path("aou_results", "paired",
                             sprintf("aou_model_set_paired_%s_vs_%s.csv",
                                     AOU_MODEL_SETS[["original"]], AOU_MODEL_SETS[["icd_pair"]]))

# Figures and tables written by the reporting scripts
REPORT_DIR <- "report"
dir.create(REPORT_DIR, showWarnings = FALSE, recursive = TRUE)
