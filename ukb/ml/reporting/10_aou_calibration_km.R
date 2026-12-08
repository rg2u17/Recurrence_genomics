## 10_aou_calibration_km.R: All of Us calibration of the recurrent-event models: count scale (primary;
## PWP models, aou_recurrent_count_calibration exports) and 5-year risk of a further stone (as is and
## recalibrated; aou_recurrent_calibration exports); and 5-year Kaplan-Meier recurrence from the 1st stone
## by UK Biobank-frozen tier (aou_km_by_tier_5yr_risk exports).
## Run from ukb/ml/: Rscript reporting/10_aou_calibration_km.R
source("reporting/common.R")

## Count scale (primary recurrent-event calibration): mean number of further stones from each participant's
## first interval, predicted by the UK Biobank PWP models as is vs observed (Bonnett et al. 2025)
acc <- both(function(s) aou(s, "aou_recurrent_count_calibration"))
if (is.null(acc) || !nrow(acc)) {
  message("aou_recurrent_count_calibration exports not found (07_ml_external_validation cell 10g-ii)")
} else {
  acc %>% filter(grouping != "decile", !suppressed) %>%
    arrange(definition, key, factor(level, c("All", "Low", "Intermediate", "High")), horizon) %>%
    transmute(Definition = definition, Model = key_label(key), Group = level, Horizon = paste(horizon, "y"),
              Participants = n_participants, Observed = ci(observed, obs_lo, obs_hi, 2),
              Predicted = f3(predicted), `O/E (95% CI)` = ci(oe, oe_lo, oe_hi, 2),
              `Followed to horizon` = ifelse(is.na(n_complete), "—", format(n_complete, big.mark = ",")),
              `Bias (95% CI)` = ci(bias, bias_lo, bias_hi, 3), RMSPE = f3(rmspe), MAPE = f3(mape)) %>%
    tab("All of Us: mean number of further stones from each participant's first interval, UK Biobank models as is. Bias = mean predicted − observed, RMSPE and MAPE (Bonnett et al. 2025) among participants followed for the whole horizon.",
        align = "lllccccccccc") %>% collapse_rows(columns = 1:3, valign = "top") %>%
    save_tab("aou_recurrent_count_calibration")
}

## 5-year risk of a further stone (secondary)

both(function(s) aou(s, "aou_recurrent_calibration")) %>% filter(stratum == "all") %>%
  arrange(definition, key, factor(level, c("UKB model as is", "Recalibrated: stratum intercepts", "Recalibrated: intercepts + slope"))) %>%
  transmute(Definition = definition, Model = key_label(key), Version = level,
            `Cross-fitted` = ifelse(cross_fitted, "yes", "no"),
            `O/E (95% CI)` = ci(oe, oe_lo, oe_hi, 2), `Calibration-in-the-large` = ci(citl, citl_lo, citl_hi),
            `Slope (95% CI)` = ci(slope, slope_lo, slope_hi, 2), `Brier skill` = ci(brier_skill, bs_lo, bs_hi)) %>%
  tab("All of Us, all starting stones pooled. The recalibrated versions keep the UK Biobank linear predictor and refit All of Us intercepts (per starting stone) and slope, cross-fitted over 5 participant folds.",
      align = "lllcccccc") %>% collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("aou_recurrent_calibration")

both(function(s) aou(s, "aou_km_by_tier_5yr_risk")) %>% filter(from_event == 1, k == 1) %>%
  mutate(tier = sub(" \\(.*", "", tier),
         cell = ifelse(is.na(risk5), "suppressed", sprintf("%.1f (%.1f–%.1f)<br><small>n = %s</small>", risk5, lo95, hi95, format(n, big.mark = ",")))) %>%
  select(definition, key, tier, cell) %>%
  pivot_wider(names_from = tier, values_from = cell) %>%
  arrange(definition, key) %>%
  transmute(Definition = definition, Model = key_label(key), Low, Intermediate, High) %>%
  tab("5-year risk (%) of ≥1 further stone by UK Biobank-frozen tier, from the 1st stone, All of Us. Groups under 20 are suppressed at source.",
      align = "llccc", escape = FALSE) %>%
  collapse_rows(columns = 1, valign = "top") %>%
  save_tab("aou_km_by_tier")
