## run_nested_cv_primary.R: nested cross-validation of the primary model (PWP-GT + PRS) and its no-PRS
## version, added to nested_cv_{folds,summary}.csv from ml_13 (which covers the per-outcome winners).
## PWP-GT has no hyperparameters (pwp_grid is a single dummy row), so the inner search is a no-op: this
## is 5-fold participant-grouped CV of the whole procedure (MICE on the fold's training part, fit,
## Cindex_5y on the held-back fold) inside the training split, using the same outer folds as ml_13.
## The test split is not used.
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_nested_cv_primary.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_13_nested_cv.R")
load_ml_packages()
cat("cache:", cfg$CACHE_DIR, "| outputs:", cfg$OUT_DIR, "\n")
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
ho <- data.table::fread(file.path(cfg$CACHE_DIR, "10_holdout_metrics.csv")) |>
  dplyr::filter(test_cohort == "UKB (MA PRS)", split == "test", metric == "Cindex_5y")

keys <- intersect(c("pwp_gt_all_portable_prs_ag", "pwp_gt_all_portable_ag"), names(registry))
rows <- list()
for (k in keys) {
  ent <- registry[[k]]; ent$tag <- k
  vlog("nested CV (primary): ", k, level = "step")
  sc <- nested_cv_for_cell(ent, clean_df, ag_df)
  rows[[k]] <- tibble::tibble(tag = k, model = ent$model, label = ent$label, outcome = ent$outcome,
                              kind = ent$kind, metric = "Cindex_5y", outer_fold = seq_along(sc), value = sc)
}
new <- dplyr::bind_rows(rows)
summ_new <- new |>
  dplyr::group_by(tag, model, label, outcome, metric) |>
  dplyr::summarise(n_folds = sum(!is.na(value)), mean = mean(value, na.rm = TRUE),
                   sd = stats::sd(value, na.rm = TRUE), min = min(value, na.rm = TRUE),
                   max = max(value, na.rm = TRUE), .groups = "drop") |>
  dplyr::mutate(nested_cv = sprintf("%.3f +/- %.3f [%.3f-%.3f]", mean, sd, min, max)) |>
  dplyr::left_join(dplyr::transmute(ho, model, label, outcome, holdout = value),
                   by = c("model", "label", "outcome"))
print(as.data.frame(summ_new), digits = 3)

## merge into the existing files (replacing any earlier primary rows); keep a backup
ff <- file.path(cfg$OUT_DIR, "nested_cv_folds.csv"); fs <- file.path(cfg$OUT_DIR, "nested_cv_summary.csv")
for (f in c(ff, fs)) if (file.exists(f) && !file.exists(paste0(f, ".bak_pre_primary")))
  file.copy(f, paste0(f, ".bak_pre_primary"))
old_f <- if (file.exists(ff)) utils::read.csv(ff) else NULL
old_s <- if (file.exists(fs)) utils::read.csv(fs) else NULL
folds <- dplyr::bind_rows(old_f[!old_f$tag %in% keys, , drop = FALSE], new)
summ  <- dplyr::bind_rows(old_s[!old_s$tag %in% keys, , drop = FALSE], summ_new)
utils::write.csv(folds, ff, row.names = FALSE); utils::write.csv(summ, fs, row.names = FALSE)
nested_cv_plot(list(folds = folds, summary = summ))
cat("done:", cfg$OUT_DIR, "\n")
