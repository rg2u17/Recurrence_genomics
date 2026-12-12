## run_collect_predictions.R: rebuilds <cfg$CACHE_DIR>/11_predictions.rds (every registry cell, test split) from the finished
## caches, as the pipeline's stage-11 collect_predictions() call does.
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_collect_predictions.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R")
load_ml_packages()
if (isTRUE(cfg$RUN_DL)) cfg$RUN_DL <- try_dl_setup()
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
preds <- collect_predictions(registry, clean_df, ag_df)
cat(cfg$CACHE_DIR, ":", nrow(preds), "rows,", length(unique(preds$key)), "cells,",
    paste(names(table(preds$kind)), table(preds$kind), collapse = " "), "\n")
