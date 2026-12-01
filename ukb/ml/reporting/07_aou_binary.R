## 07_aou_binary.R: All of Us external validation of the binary models (per-event and any-event):
## AUC against the UK Biobank test AUC, a table per definition, and calibration by model type.
## Reads the aou_external_validation_metrics exports.  Run from ukb/ml/: Rscript reporting/07_aou_binary.R
source("reporting/common.R")

ma <- both(function(s) aou(s, "aou_external_validation_metrics"))
me <- both(function(s) aou(s, "aou_external_validation_metrics", eur = TRUE))
p <- ggplot(ma, aes(ukb_test_value, auc, colour = definition)) +
  geom_abline(slope = 1, intercept = 0, colour = COL[["grey"]], linetype = 2) +
  geom_hline(yintercept = 0.5, colour = COL[["grey"]], linewidth = 0.3) +
  geom_linerange(aes(ymin = auc_lo, ymax = auc_hi), alpha = 0.45) +
  geom_point(aes(shape = ifelse(grepl("eventAny", key), "Any-event model", "Per-event model")), size = 2.3) +
  scale_colour_manual(values = DCOL, name = "Definition") +
  scale_shape_manual(values = c(`Any-event model` = 17, `Per-event model` = 16), name = NULL) +
  coord_equal(xlim = c(0.45, 0.78), ylim = c(0.45, 0.78)) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  labs(x = "AUC, UK Biobank test", y = "AUC, All of Us (IPCW)", title = "Every exported binary model loses discrimination in All of Us")
save_fig(p, "aou_binary_auc_vs_ukb", width = 7, height = 6)

for (s in names(DEFS)) {
  dn <- DEFS[[s]]
  ma %>% filter(definition == dn) %>% arrange(desc(auc)) %>%
    left_join(me %>% filter(definition == dn) %>% select(key, auc_eur = auc, auc_eur_lo = auc_lo, auc_eur_hi = auc_hi), by = "key") %>%
    transmute(Model = key_label(key),
              `n (events)` = sprintf("%s (%s)", format(n, big.mark = ",", trim = TRUE), format(n_pos, big.mark = ",", trim = TRUE)),
              `UKB AUC` = f3(ukb_test_value), `AoU AUC (95% CI)` = ci(auc, auc_lo, auc_hi),
              `AoU EUR AUC` = ci(auc_eur, auc_eur_lo, auc_eur_hi),
              `Calibration slope` = f3(calib_slope), `Calibration intercept` = f3(calib_intercept),
              `Brier skill` = f3(brier_skill)) %>%
    tab(sprintf("%s definition: binary models in All of Us (IPCW AUC, participant-clustered bootstrap CI). n counts rows (participant × starting stone).", dn),
        align = "lccccccc") %>%
    save_tab(paste0("aou_binary_", s))
}

## Calibration of the binary models
ma %>% mutate(type = ifelse(grepl("^glm", key), "Logistic", "Tree (RF / XGBoost)")) %>%
  group_by(Definition = definition, `Model type` = type) %>%
  summarise(Models = n(), `Calibration slope, median (range)` = sprintf("%.2f (%.2f to %.2f)", median(calib_slope), min(calib_slope), max(calib_slope)),
            `Calibration intercept, median` = f3(median(calib_intercept)),
            `Brier skill, median` = f3(median(brier_skill)), .groups = "drop") %>%
  tab("All of Us, UK Biobank models as is.", align = "llcccc") %>% collapse_rows(columns = 1, valign = "top") %>%
  save_tab("aou_binary_calibration")
