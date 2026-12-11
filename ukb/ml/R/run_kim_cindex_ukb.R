## run_kim_cindex_ukb.R: sensitivity analysis, Kim's recurrent-event C-index (ml_30) of every recurrent-event
## model vs EAU, UK Biobank test split, whole follow-up and 5 y.
## Env KIM_KEYS (comma list), KIM_BCHECK (bootstrap SE check for the primary, default 200).
## Writes kim_delta_cindex.csv to cfg$OUT_DIR (aggregate only).
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_kim_cindex_ukb.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_30_kim_cindex.R")
load_ml_packages()
cat("cache:", cfg$CACHE_DIR, "| outputs:", cfg$OUT_DIR, "\n")
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
keys <- if (nzchar(Sys.getenv("KIM_KEYS"))) strsplit(Sys.getenv("KIM_KEYS"), ",")[[1]] else NULL
res <- kim_delta_cindex_ukb(registry, clean_df, ag_df, keys = keys,
                            B_check = as.integer(Sys.getenv("KIM_BCHECK", "200")))
print(as.data.frame(dplyr::select(res, tau, key, primary, n_participants, comparable_pairs,
                                  C_kim_model, C_kim_eau, delta_kim, delta_kim_lo, delta_kim_hi,
                                  p_kim_holm, se_check_boot)), digits = 3)
cat("done:", cfg$OUT_DIR, "\n")
