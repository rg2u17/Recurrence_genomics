## run_uno_cindex_ukb.R: stratified C-index comparison with EAU (ml_29): Harrell's C with model and EAU CIs
## (primary) and Uno's C (sensitivity).
## Env UNO_B (default cfg$B_BOOT), UNO_KEYS (comma list; default all recurrent-event models).
## Refits only the EAU-only reference (as ml_25). Writes uno_delta_cindex.csv to cfg$OUT_DIR.
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_uno_cindex_ukb.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_29_uno_cindex.R")
load_ml_packages()
cat("cache:", cfg$CACHE_DIR, "| outputs:", cfg$OUT_DIR, "\n")
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
B    <- as.integer(Sys.getenv("UNO_B", as.character(cfg$B_BOOT)))
keys <- if (nzchar(Sys.getenv("UNO_KEYS"))) strsplit(Sys.getenv("UNO_KEYS"), ",")[[1]] else NULL
res <- uno_delta_cindex(registry, clean_df, ag_df, keys = keys, B = B)
print(as.data.frame(dplyr::select(res, key, primary, G5_all, G5_min_stratum,
                                  C_harrell_model, delta_harrell, C_uno_model, C_uno_eau,
                                  delta_uno, delta_uno_lo, delta_uno_hi, p_uno, p_uno_holm)), digits = 3)
cat("done:", cfg$OUT_DIR, "\n")
