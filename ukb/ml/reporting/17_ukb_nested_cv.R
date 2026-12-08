## 17_ukb_nested_cv.R: nested cross-validation inside the UK Biobank training split vs the single hold-out
## test split, both definitions. Outer 5 participant-grouped folds of the training split, the same folds for
## every model; inside each outer fold the whole procedure is repeated (imputation, a fresh 3-fold grid search
## where the model has hyperparameters, the final fit) and scored on the held-back participants. The primary
## model (PWP gap-time +/- PRS) has no hyperparameters, so for it this is 5-fold cross-validation of
## imputation plus fitting. DeepSurv and DeepHit are not nested.
## Reads outputs_<def>/nested_cv_summary.csv (R/ml_13_nested_cv.R, R/run_nested_cv_primary.R).
## Run from ukb/ml/: Rscript reporting/17_ukb_nested_cv.R
source("reporting/common.R")

both(function(s) outp(s, "nested_cv_summary.csv")) %>%
  mutate(primary = grepl("^pwp_gt_all_portable(_prs)?_ag$", tag), Outcome = outcome_label(outcome)) %>%
  arrange(definition, desc(primary), outcome) %>%
  transmute(Definition = definition, Outcome, Model = ml_lab(model, label), Metric = metric,
            `Nested CV, mean ± SD` = sprintf("%.3f ± %.3f", mean, sd),
            Range = sprintf("%.3f–%.3f", min, max), `Hold-out test` = f3(holdout)) %>%
  tab("Nested CV inside the training split vs the single hold-out test split. A hold-out outside the nested range suggests a favourable split.",
      align = "lllcccc") %>% collapse_rows(columns = 1, valign = "top") %>%
  save_tab("ukb_nested_cv")
