## run_category_cd.R: the UK Biobank category comparison on the time-dependent AUC from the caches
## (same calls as the stage-16-category chunk of recurrence_ml_pipeline.Rmd). Writes
## category_comparison*.pdf and category_comparison_binary_k1*.csv to cfg$OUT_DIR.
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_category_cd.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:10,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R")
source("R/ml_11_figures.R"); source("R/ml_16_category_comparison.R")
load_ml_packages()

rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
preds    <- readRDS(file.path(cfg$CACHE_DIR, "11_predictions.rds"))

rob_test <- recurrent_on_binary(registry, clean_df, ag_df, split = "test")
cc    <- category_comparison_binary(preds, k = 1L, recurrent = rob_test, method = "cd")
cc_cc <- category_comparison_binary(preds, k = 1L, recurrent = rob_test, method = "complete")
category_comparison_plot(cc, recurrent_models = c("pwp_gt", "pwp_tt", "xgb_ag"))
category_comparison_plot(cc, file = "category_comparison_all_models.pdf")

m <- merge(cc[, c("category", "stratum_label", "model", "label", "value")],
           cc_cc[, c("category", "stratum_label", "model", "label", "value")],
           by = c("category", "stratum_label", "model", "label"), suffixes = c("_cd", "_cc"))
cat(sprintf("\ntime-dependent vs complete-case: median |diff| %.4f, max %.4f over %d rows\n",
            median(abs(m$value_cd - m$value_cc)), max(abs(m$value_cd - m$value_cc)), nrow(m)))
print(table(cc$category, cc$stratum_label))
cat("wrote", file.path(cfg$OUT_DIR, c("category_comparison.pdf", "category_comparison_all_models.pdf",
    "category_comparison_binary_k1.csv", "category_comparison_binary_k1_completecase.csv")), sep = "\n  ")
