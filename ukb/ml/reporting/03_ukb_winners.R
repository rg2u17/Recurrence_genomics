## 03_ukb_winners.R: UK Biobank validation-selected winner per outcome (highest validation-split AUC or
## C-index among the all-feature sets, with and without PRS) and its test-split performance, for both
## definitions. Reads 10_holdout_metrics.csv from each cache.
## Run from ukb/ml/: Rscript reporting/03_ukb_winners.R
source("reporting/common.R")

winners <- both(function(s) {
  h <- cache(s, "10_holdout_metrics.csv") %>% filter(test_cohort == "UKB (MA PRS)")
  w <- h %>% filter(split == "validation", metric %in% c("AUC", "Cindex_5y"), !is.na(value),
                    label %in% c("all_portable", "all_portable_prs")) %>%
    group_by(outcome) %>% slice_max(value, n = 1, with_ties = FALSE) %>% ungroup() %>%
    transmute(model, label, outcome, val = value, vmetric = metric)
  te <- h %>% filter(split == "test") %>% select(model, label, outcome, metric, value, ci_lo, ci_hi)
  w %>%
    left_join(te %>% rename(vmetric = metric, test = value), by = c("model", "label", "outcome", "vmetric")) %>%
    left_join(te %>% filter(metric == "Calib_slope") %>% select(model, label, outcome, slope = value), by = c("model", "label", "outcome")) %>%
    left_join(te %>% filter(metric == "Brier_skill") %>% select(model, label, outcome, bss = value), by = c("model", "label", "outcome")) })
winners %>% arrange(outcome, definition) %>%
  transmute(Outcome = outcome_label(outcome), Definition = definition, Winner = ml_lab(model, label),
            Validation = f3(val), `Test (95% CI)` = ci(test, ci_lo, ci_hi),
            `Calibration slope` = ifelse(!is.na(slope) & abs(slope) > 10, sprintf("%.0f*", slope), f3(slope)),
            `Brier skill` = f3(bss)) %>%
  tab("Winner per outcome: AUC (binary outcomes) or Harrell's C at 5 years (recurrent events).", align = "lllcccc") %>%
  collapse_rows(columns = 1, valign = "top") %>%
  footnote(symbol = "Calibrated predictions span only a few tenths of a percentage point, so the slope is not interpretable.") %>%
  save_tab("ukb_winners")
