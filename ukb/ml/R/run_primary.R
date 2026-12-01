## run_primary.R: the primary analysis and two-threshold risk groups (ml_25_primary.R) on the
## finished caches. Reads 07b_clean_dr.csv, 04_ag_intervals.csv, 09_registry.rds and
## 10_holdout_metrics.csv from cfg$CACHE_DIR; writes 25_*.csv there and
## primary_delta_cindex.pdf / two_vs_one_cut*.pdf to cfg$OUT_DIR.
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_primary.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:10,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
load_ml_packages()
if (isTRUE(cfg$RUN_DL)) cfg$RUN_DL <- try_dl_setup()   # DeepHit/DeepSurv scoring

rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df       <- rd("04_ag_intervals.csv")
registry    <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
holdout_all <- data.table::fread(file.path(cfg$CACHE_DIR, "10_holdout_metrics.csv")) |> tibble::as_tibble()

pdc <- primary_delta_cindex(registry, clean_df, ag_df)
print(as.data.frame(pdc |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))))
primary_delta_plot(pdc)

tt <- two_threshold_groups(registry, clean_df, ag_df, holdout_all,
                           key = "pwp_gt_all_portable_prs_ag")   # the primary model
print(as.data.frame(tt$cuts)); print(as.data.frame(tt$comparison))
two_threshold_plots(tt)
cat("\nwrote", file.path(cfg$CACHE_DIR, "25_*.csv"), "and", file.path(cfg$OUT_DIR, "primary_delta_cindex.pdf / two_vs_one_cut*.pdf"), "\n")
