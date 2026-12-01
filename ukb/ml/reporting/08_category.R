## 08_category.R: modelling-category comparison (per-event, any-event, recurrent-event, EAU) on the
## 5-year cumulative/dynamic AUC (IPCW) by starting stone, UK Biobank test split and All of Us, plus
## the best per-event vs best single model and every model against EAU in All of Us. Reads
## category_comparison_binary_k1.csv and the aou_category_* exports.  Run from ukb/ml/: Rscript reporting/08_category.R
source("reporting/common.R")

cat_lab <- c(per_event = "Per-event", any_event = "Any-event", recurrent = "Recurrent-event", eau = "EAU")
catd <- both(function(s) bind_rows(
  outp(s, "category_comparison_binary_k1.csv") %>% mutate(cohort = "UK Biobank test"),
  aou(s, "aou_category_comparison") %>% mutate(cohort = "All of Us"))) %>%
  filter(category != "recurrent" | model %in% main_rec, category != "recurrent" | label %in% c("all_portable", "all_portable_prs")) %>%
  mutate(stratum_label = ifelse(is.na(stratum_label) | stratum_label %in% c("All transitions", "Any event"), "Any event", stratum_label),
         stratum_label = factor(stratum_label, c(paste0("From event ", 1:4), "Any event")),
         row = ifelse(category == "eau", "EAU high risk", paste0(cat_lab[category], ": ", ml_lab(model, label))),
         cohort = factor(cohort, c("UK Biobank test", "All of Us")))
row_order <- function(r) { cat0 <- match(sub(":.*", "", r), c("Recurrent-event", "Any-event", "Per-event", "EAU high risk"))
  unique(r[order(cat0, r, decreasing = c(FALSE, TRUE), method = "radix")]) }
cat_plot <- function(dn) catd %>% filter(definition == dn) %>%
  mutate(row = factor(row, row_order(unique(row)))) %>%
  ggplot(aes(value, row, colour = cohort)) +
  geom_vline(xintercept = 0.5, colour = COL[["grey"]], linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.55), size = 0.22) +
  facet_grid(. ~ stratum_label) +
  scale_colour_manual(values = c(`UK Biobank test` = COL[["UKB"]], `All of Us` = COL[["AoU"]]), name = NULL) +
  scale_x_continuous(breaks = c(0.5, 0.6, 0.7)) +
  labs(x = "Cumulative/dynamic AUC at 5 years (IPCW, 95% CI)", y = NULL,
       title = sprintf("%s definition: models by category and starting stone", dn))
save_fig(cat_plot("ICD-pair"), "category_comparison_icd_pair", width = 11, height = 7.5)
save_fig(cat_plot("Original"), "category_comparison_original", width = 11, height = 7.5)

## Best per-event vs best single model, and tests against EAU (All of Us)
both(function(s) aou(s, "aou_category_verdict")) %>%
  transmute(Definition = definition, `Starting stone` = ord[as.character(stratum)],
            `Best per-event model` = sprintf("%s, %s", ml_lab(model_per_event, label_per_event), ci(value_per_event, lo_per_event, hi_per_event)),
            `Best single model` = sprintf("%s (%s), %s", ml_lab(model_single, label_single), cat_lab[category_single], ci(value_single, lo_single, hi_single)),
            Gap = sg(gap), `Paired p` = pv(delong_p)) %>%
  tab("All of Us: the best per-event model against the best single (any-event or recurrent-event) model at each starting stone. Gap = per-event minus single.",
      align = "llllcc") %>% collapse_rows(columns = 1, valign = "top") %>%
  save_tab("aou_category_verdict")
both(function(s) aou(s, "aou_category_eau_tests")) %>%
  mutate(stratum_label = ifelse(stratum_label %in% c("All transitions", "Any event"), "Any event", stratum_label)) %>%
  group_by(Definition = definition, `Starting stone` = stratum_label) %>%
  summarise(`EAU AUC` = f3(first(auc_eau)), `Models tested` = n(),
            `Better than EAU (Holm p < 0.05)` = sum(p_adj < 0.05 & delta > 0),
            `Worse than EAU (Holm p < 0.05)` = sum(p_adj < 0.05 & delta < 0),
            `Largest gain` = sg(max(delta)), .groups = "drop") %>%
  tab("All of Us: every exported model against EAU high-risk status within each starting stone (5-year cumulative/dynamic AUC).",
      align = "llccccc") %>% collapse_rows(columns = 1, valign = "top") %>%
  save_tab("aou_category_eau_tests")
