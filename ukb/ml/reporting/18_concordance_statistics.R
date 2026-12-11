## 18_concordance_statistics.R: the three concordance statistics for the recurrent-event models, each against
## EAU high risk, UK Biobank test split and All of Us (all ancestries and EUR), both definitions.
## - Kim's recurrent-event C (sensitivity; Kim, Schaubel & McCullough, Biometrics 2018): participant-level, whole
##   follow-up. A pair is comparable when the two participants' numbers of further stones differ over their
##   common follow-up window, and concordant when the one with more stones has the higher score at the first
##   interval. Tied scores count 1/2 and tied counts are not comparable (the c-statistic of Spain et al.,
##   Diagn Progn Res 2026). Exact leave-one-participant-out jackknife CI; the primary model is tested alone,
##   with Holm adjustment across the rest. UK Biobank: R/run_kim_cindex_ukb.R; All of Us: 07 cell 10e-iii.
## - Stratified gap-time Harrell's C at 5 years (primary; R/run_primary.R, All of Us 07 cell 10e).
## - Uno's censoring-weighted version of the stratified C (sensitivity; survival::concordance(timewt = "n/G2"),
##   same resamples as Harrell's). G(5) is the Kaplan-Meier probability of remaining uncensored 5 years after
##   an interval starts; when it is low, a few late pairs carry large weights. UK Biobank:
##   R/run_uno_cindex_ukb.R; All of Us: 07 cell 10e-ii.
## - The inference check for Kim's C (R/run_kim_jackknife_ukb.R): analytic U-statistic, participant bootstrap
##   and jackknife SEs for the primary model.
## Reads outputs_<def>/kim_delta_cindex.csv, uno_delta_cindex.csv, kim_se_check.csv;
## cache_<def>/25_primary_delta_cindex.csv; aou_results/<model set>/aou_{kim,uno}_delta_cindex{,_eur}__*.csv.
## Run from ukb/ml/: Rscript reporting/18_concordance_statistics.R
source("reporting/common.R")

show_keys <- c(PRIMARY_KEY, "pwp_gt_all_portable_ag", "pwp_tt_all_portable_prs_ag", "pwp_tt_all_portable_ag",
               "xgb_ag_all_portable_prs_ag", "xgb_ag_all_portable_ag")   # pre-specified recurrent-event models
with_aou <- function(u, a) bind_rows(mutate(u, cohort = "UK Biobank test"),
                                     if (!is.null(a) && nrow(a)) mutate(a, cohort = paste0("All of Us (", population, ")"))) %>%
  mutate(cohort = factor(cohort, unique(c("UK Biobank test", sort(unique(cohort))))))

## Uno's version of the stratified C
uk <- both(function(s) outp(s, "uno_delta_cindex.csv"))
ua <- both(function(s) bind_rows(aou(s, "aou_uno_delta_cindex"), aou(s, "aou_uno_delta_cindex", eur = TRUE)))
with_aou(uk, ua) %>% filter(key %in% show_keys) %>%
  arrange(definition, cohort, desc(primary), match(key, show_keys)) %>%
  transmute(Definition = definition, Cohort = as.character(cohort),
            `G(5)` = sprintf("%.2f", G5_all),
            Model = paste0(key_label(key), ifelse(primary, " ●", "")),
            `Harrell ΔC (95% CI)` = ci(delta_harrell, delta_harrell_lo, delta_harrell_hi),
            `Uno C` = f3(C_uno_model), `Uno C, EAU` = f3(C_uno_eau),
            `Uno ΔC (95% CI)` = ci(delta_uno, delta_uno_lo, delta_uno_hi),
            `p (Holm)` = pv(ifelse(primary, p_uno, p_uno_holm))) %>%
  tab(paste0("Sensitivity analysis. ΔC over EAU at 5 years, Harrell vs Uno, on the same bootstrap resamples. ● primary model (tested alone; ",
             "Holm across all other recurrent-event models). The pre-specified recurrent-event models are shown; ",
             "every model is in uno_delta_cindex.csv / aou_uno_delta_cindex.csv."),
      align = "llllccccc") %>%
  collapse_rows(columns = 1:3, valign = "top") %>%
  save_tab("uno_cindex")

## Kim's C, whole follow-up and first 5 years
kk <- both(function(s) outp(s, "kim_delta_cindex.csv"))
ka <- both(function(s) bind_rows(aou(s, "aou_kim_delta_cindex"), aou(s, "aou_kim_delta_cindex", eur = TRUE)))
with_aou(kk, ka) %>% filter(key %in% show_keys) %>%
  mutate(tau = factor(tau, c("whole follow-up", "5 y"))) %>%
  arrange(definition, cohort, tau, desc(primary), match(key, show_keys)) %>%
  transmute(Definition = definition, Cohort = as.character(cohort), Window = as.character(tau),
            Model = paste0(key_label(key), ifelse(primary, " ●", "")),
            Participants = format(n_participants, big.mark = ","),
            `Kim's C (95% CI)` = ci(C_kim_model, C_kim_model_lo, C_kim_model_hi),
            `EAU` = f3(C_kim_eau),
            `ΔC vs EAU (95% CI)` = ci(delta_kim, delta_kim_lo, delta_kim_hi),
            `p (Holm)` = pv(ifelse(primary, p_kim, p_kim_holm))) %>%
  tab(paste0("Sensitivity analysis. Kim's recurrent-event C-index, each model against EAU high risk at the first stone. ",
             "● primary model (tested alone; Holm across all other recurrent-event models). ",
             "The pre-specified recurrent-event models are shown; every model is in kim_delta_cindex.csv / aou_kim_delta_cindex.csv."),
      align = "lllllcccc") %>%
  collapse_rows(columns = 1:3, valign = "top") %>%
  save_tab("kim_cindex")

## Inference check for Kim's C, primary model, UK Biobank test split
sc_ <- both(function(s) outp(s, "kim_se_check.csv"))
if (!is.null(sc_) && nrow(sc_)) {
  sc_ %>% filter(!grepl("^spain_literal", method)) %>%
    mutate(method = recode(method, analytic = "Analytic U-statistic", bootstrap = "Participant bootstrap (B = 500)",
                           jk_loo = "Leave-one-out jackknife (reported)", jk_grouped10 = "Grouped jackknife, 10 groups",
                           jk_delete_d = "Delete-10% jackknife, 200 replicates")) %>%
    transmute(Definition = definition, Window = tau, Method = method,
              `SE, model C` = sprintf("%.4f", se_C_model), `SE, EAU C` = sprintf("%.4f", se_C_eau),
              `SE, ΔC` = sprintf("%.4f", se_delta)) %>%
    tab("Inference check, primary model, UK Biobank test split.", align = "lllccc") %>%
    collapse_rows(columns = 1:2, valign = "top") %>%
    save_tab("kim_se_check")
}

## The three statistics side by side, UK Biobank test split
pd <- both(function(s) cache(s, "25_primary_delta_cindex.csv"))
cmp <- bind_rows(
  pd %>% filter(key %in% show_keys) %>% transmute(definition, key, stat = "Harrell, stratified (primary)", d = delta_C, lo = delta_lo, hi = delta_hi),
  uk %>% filter(key %in% show_keys) %>% transmute(definition, key, stat = "Uno, stratified (sensitivity)", d = delta_uno, lo = delta_uno_lo, hi = delta_uno_hi),
  kk %>% filter(key %in% show_keys, tau == "whole follow-up") %>% transmute(definition, key, stat = "Kim, whole follow-up (sensitivity)", d = delta_kim, lo = delta_kim_lo, hi = delta_kim_hi))
p <- ggplot(cmp, aes(d, reorder(key_label(key), d), colour = stat)) +
  geom_vline(xintercept = 0, linetype = 2, colour = COL[["grey"]]) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.3) +
  facet_wrap(~ definition) +
  scale_colour_manual(values = c(`Harrell, stratified (primary)` = "#2f5d8a", `Uno, stratified (sensitivity)` = "#c0703a", `Kim, whole follow-up (sensitivity)` = "#2a7f62"), name = NULL) +
  labs(x = "Improvement in C over EAU (UK Biobank test)", y = NULL,
       title = "Three concordance statistics for the same models")
save_fig(p, "concordance_statistics", height = 4.2)
