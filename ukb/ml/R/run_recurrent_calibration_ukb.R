## run_recurrent_calibration_ukb.R: steps 1-3 and the decision curves of ml_28 on the finished caches
## (no refitting). Writes recurrent_calibration_*.csv/.pdf, recurrent_recalibration_coefficients.csv,
## recurrent_dca.*, recurrent_count_calibration*.csv/.pdf to cfg$OUT_DIR. Env RC_B (bootstrap replicates,
## default 200), RC_M (Monte Carlo paths per participant for the count scale, default 1000).
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_recurrent_calibration_ukb.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_15_pwp_reporting.R"); source("R/ml_28_recurrent_calibration.R")
load_ml_packages()
cat("cache:", cfg$CACHE_DIR, "| outputs:", cfg$OUT_DIR, "\n")
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
B <- as.integer(Sys.getenv("RC_B", "200")); M <- as.integer(Sys.getenv("RC_M", "1000"))
res <- recurrent_calibration_ukb(registry, clean_df, ag_df, B = B, count_M = M)
print(subset(res$metrics, group == "All")[, c("label", "version", "metric", "est", "lo", "hi")], digits = 3)
if (!is.null(res$count)) print(res$count[, c("label", "metric", "est", "lo", "hi", "at_risk")], digits = 3)
cat("done:", cfg$OUT_DIR, "\n")
