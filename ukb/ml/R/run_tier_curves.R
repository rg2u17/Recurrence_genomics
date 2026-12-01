## run_tier_curves.R: UK Biobank risk-group curves with 95% bands, from the caches and the
## models_slim cut-offs (no refitting). Writes the tier-curve figures to cfg$OUT_DIR.
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_tier_curves.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
source("R/ml_00_utils.R"); source("R/ml_21_km_by_tier.R")
source("R/ml_24_external_figures.R"); source("R/ml_27_tier_curves.R")
suppressMessages({ library(dplyr); library(ggplot2); library(survival); library(data.table) })
ag_df <- data.table::fread(file.path(cfg$CACHE_DIR, "04_ag_intervals.csv")) |> as.data.frame() |>
  dplyr::mutate(participant_id = as.character(participant_id))
preds <- readRDS(file.path(cfg$CACHE_DIR, "11_predictions.rds"))
ms <- file.path(cfg$OUT_DIR, "models_slim")
tier_curves(preds, ag_df, utils::read.csv(file.path(ms, "tier_cuts.csv")),
            utils::read.csv(file.path(ms, "operating_points.csv")))
