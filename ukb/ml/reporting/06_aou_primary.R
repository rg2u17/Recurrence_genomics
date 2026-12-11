## 06_aou_primary.R: All of Us external validation of the recurrent-event models vs EAU, all ancestries and
## EUR, against the UK Biobank test split. Primary: stratified gap-time Harrell's C at 5 years
## (aou_primary_delta_cindex exports, 25_primary_delta_cindex.csv). Sensitivity: Kim's recurrent-event C
## (aou_kim_delta_cindex exports, kim_delta_cindex.csv). Also the primary model's two-cut-off rule with the UK
## Biobank-frozen cut-offs (aou_two_vs_one_cut exports).  Run from ukb/ml/: Rscript reporting/06_aou_primary.R
source("reporting/common.R")

## Sensitivity: Kim's recurrent-event C, whole follow-up, UK Biobank models as is
kk <- both(function(s) outp(s, "kim_delta_cindex.csv"))
ka <- both(function(s) bind_rows(aou(s, "aou_kim_delta_cindex"), aou(s, "aou_kim_delta_cindex", eur = TRUE)))
if (is.null(ka) || !nrow(ka) || is.null(kk) || !nrow(kk)) {
  message("aou_kim_delta_cindex exports or kim_delta_cindex.csv not found: no Kim's C table")
} else {
  ka %>% filter(tau == "whole follow-up") %>%
    left_join(kk %>% filter(tau == "whole follow-up") %>% select(definition, key, ukb_C = C_kim_model), by = c("definition", "key")) %>%
    arrange(definition, population != "all ancestries", desc(primary), desc(C_kim_model)) %>%
    transmute(Definition = definition, Population = population,
              Model = paste0(key_label(key), ifelse(primary, " ●", "")),
              `UKB C` = f3(ukb_C), `AoU C (95% CI)` = ci(C_kim_model, C_kim_model_lo, C_kim_model_hi),
              `EAU C` = f3(C_kim_eau), `ΔC vs EAU (95% CI)` = ci(delta_kim, delta_kim_lo, delta_kim_hi),
              `p (Holm)` = pv(ifelse(primary, p_kim, p_kim_holm))) %>%
    tab("Sensitivity analysis. Kim's recurrent-event C in All of Us, whole follow-up, UK Biobank models as is. ● primary model.",
        align = "lllccccc") %>%
    collapse_rows(columns = 1:2, valign = "top") %>%
    save_tab("aou_sensitivity_kim_cindex")
}

## Primary: stratified gap-time Harrell's C at 5 years
pd <- both(function(s) cache(s, "25_primary_delta_cindex.csv"))
pa <- both(function(s) bind_rows(aou(s, "aou_primary_delta_cindex"), aou(s, "aou_primary_delta_cindex", eur = TRUE)))
pa %>% left_join(pd %>% select(definition, key, ukb_C = C_model), by = c("definition", "key")) %>%
  arrange(definition, population != "all ancestries", desc(primary), desc(C_model)) %>%
  transmute(Definition = definition, Population = population,
            Model = paste0(key_label(key), ifelse(primary, " ●", "")),
            `UKB C` = f3(ukb_C), `AoU C (95% CI)` = ci(C_model, C_model_lo, C_model_hi),
            `EAU C` = f3(C_eau), `ΔC vs EAU (95% CI)` = ci(delta_C, delta_lo, delta_hi),
            p = pv(p), `p (Holm)` = pv(p_holm)) %>%
  tab(paste0("Primary analysis. Stratified gap-time Harrell's C at 5 years in All of Us. ",
             paste(unique(sprintf("%s: %s participants, %s intervals, %s events", pa$population,
                                  format(pa$n_participants, big.mark = ","), format(pa$n_intervals, big.mark = ","),
                                  format(pa$n_events, big.mark = ","))), collapse = "; "), ". ● primary model."),
      align = "lllcccccc") %>%
  collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("aou_primary_cindex")

p <- bind_rows(pd %>% filter(key %in% pa$key) %>% transmute(definition, key, pop = "UKB test", C = C_model, lo = C_model_lo, hi = C_model_hi),
          pa %>% transmute(definition, key, pop = ifelse(population == "EUR only", "AoU EUR", "AoU all"),
                           C = C_model, lo = C_model_lo, hi = C_model_hi)) %>%
  mutate(lab = key_label(key), pop = factor(pop, c("UKB test", "AoU all", "AoU EUR"))) %>%
  ggplot(aes(C, reorder(lab, C), colour = pop)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = COL[["grey"]]) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.3) +
  facet_wrap(~ definition) +
  scale_colour_manual(values = c(`UKB test` = COL[["UKB"]], `AoU all` = COL[["AoU"]], `AoU EUR` = COL[["EUR"]]), name = NULL) +
  labs(x = "Harrell's C at 5 years", y = NULL, title = "Recurrent-event discrimination: UK Biobank vs All of Us")
save_fig(p, "aou_primary_cindex", height = 4.6)

## Two cut-offs vs one (primary model)
both(function(s) bind_rows(aou(s, "aou_two_vs_one_cut"), aou(s, "aou_two_vs_one_cut", eur = TRUE))) %>%
  transmute(Definition = definition, Population = population, Comparison = comparison,
            `Two cut-offs` = ci(two_threshold, two_lo, two_hi), `Single Youden` = ci(youden, you_lo, you_hi),
            Difference = ci(difference, diff_lo, diff_hi), p = pv(p),
            `HR high vs low: two / one` = paste(hr_two, "/", hr_youden)) %>%
  tab("Primary model in All of Us with the UK Biobank-frozen cut-offs.", align = "lllccccc") %>%
  collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("aou_two_vs_one_cut")
