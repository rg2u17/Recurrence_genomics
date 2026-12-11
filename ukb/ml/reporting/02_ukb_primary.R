## 02_ukb_primary.R: UK Biobank test split, recurrent-event models vs EAU high risk, for both definitions.
## Primary: stratified gap-time Harrell's C at 5 years and its paired difference from EAU
## (25_primary_delta_cindex.csv). Sensitivity: Kim's recurrent-event C over the whole of follow-up
## (kim_delta_cindex.csv, R/run_kim_cindex_ukb.R). Also the primary model's two-cut-off vs Youden comparison
## (25_two_vs_one_cut.csv).
## Run from ukb/ml/: Rscript reporting/02_ukb_primary.R
source("reporting/common.R")

## Sensitivity: Kim's recurrent-event C, whole follow-up, score at the first stone, vs EAU high risk at the first
## stone (leave-one-participant-out jackknife CI; primary model tested alone, Holm across the rest)
kk <- both(function(s) outp(s, "kim_delta_cindex.csv"))
if (is.null(kk) || !nrow(kk)) {
  message("kim_delta_cindex.csv not found: run R/run_kim_cindex_ukb.R")
} else {
  kp <- kk %>% filter(tau == "whole follow-up")
  ke <- kp %>% distinct(definition, C_kim_eau, C_kim_eau_lo, C_kim_eau_hi, n_participants) %>% distinct(definition, .keep_all = TRUE)
  kp %>%
    mutate(cell = sprintf("%s<br><small>ΔC %s (%s to %s), p<sub>Holm</sub> %s</small>",
                          ci(C_kim_model, C_kim_model_lo, C_kim_model_hi), sg(delta_kim), f3(delta_kim_lo), f3(delta_kim_hi),
                          pv(ifelse(primary, p_kim, p_kim_holm)))) %>%
    group_by(key) %>% mutate(o = max(c(C_kim_model[definition == "ICD-pair"], -1))) %>% ungroup() %>%
    select(key, primary, o, definition, cell) %>%
    pivot_wider(names_from = definition, values_from = cell, values_fill = "—") %>%
    arrange(desc(primary), desc(o)) %>%
    transmute(Model = paste0(key_label(key), ifelse(primary, " ●", "")),
              `ICD-pair: Kim's C (95% CI)` = `ICD-pair`, `Original: Kim's C (95% CI)` = Original) %>%
    tab(sprintf("Sensitivity analysis. Kim's recurrent-event C over the whole of follow-up, score at the first stone, and the paired difference from EAU high risk at the first stone (leave-one-participant-out jackknife CI). ● primary model, tested alone; Holm across the others. EAU: %s.",
                paste(sprintf("%s %s (%s participants)", ke$definition, ci(ke$C_kim_eau, ke$C_kim_eau_lo, ke$C_kim_eau_hi),
                              ke$n_participants), collapse = "; ")),
        align = "lcc", escape = FALSE) %>%
    save_tab("ukb_sensitivity_kim_cindex")
}

## Primary: stratified gap-time Harrell's C at 5 years vs EAU risk
pd <- both(function(s) cache(s, "25_primary_delta_cindex.csv"))
eau_c <- pd %>% distinct(definition, C_eau, C_eau_lo, C_eau_hi, n_participants, n_intervals, n_events)
pd %>%
  mutate(cell = sprintf("%s<br><small>ΔC %s, p<sub>Holm</sub> %s</small>",
                        ci(C_model, C_model_lo, C_model_hi), sg(delta_C), pv(p_holm))) %>%
  group_by(key) %>% mutate(o = max(c(C_model[definition == "ICD-pair"], -1))) %>% ungroup() %>%
  select(key, primary, o, definition, cell) %>%
  pivot_wider(names_from = definition, values_from = cell, values_fill = "—") %>%
  arrange(desc(primary), desc(o)) %>%
  transmute(Model = paste0(key_label(key), ifelse(primary, " ●", "")),
            `ICD-pair: C at 5 y (95% CI)` = `ICD-pair`, `Original: C at 5 y (95% CI)` = Original) %>%
  tab(sprintf("Primary analysis. Stratified gap-time Harrell's C at 5 years and the paired difference from EAU high-risk classification (participant-clustered bootstrap). ● primary model, tested alone; Holm across the others. EAU C: %s.",
              paste(sprintf("%s %s (%s participants, %s intervals, %s events)", eau_c$definition,
                            ci(eau_c$C_eau, eau_c$C_eau_lo, eau_c$C_eau_hi), eau_c$n_participants,
                            eau_c$n_intervals, eau_c$n_events), collapse = "; ")),
      align = "lcc", escape = FALSE) %>%
  save_tab("ukb_primary_cindex")

p <- pd %>% filter(model %in% main_rec, label %in% c("all_portable", "all_portable_prs")) %>%
  mutate(lab = ml_lab(model, label)) %>%
  ggplot(aes(C_model, reorder(lab, C_model), colour = definition)) +
  geom_vline(data = eau_c, aes(xintercept = C_eau, colour = definition), linetype = 2) +
  geom_vline(xintercept = 0.5, colour = COL[["grey"]], linewidth = 0.3) +
  geom_pointrange(aes(xmin = C_model_lo, xmax = C_model_hi), position = position_dodge(width = 0.55), size = 0.35) +
  scale_colour_manual(values = DCOL, name = "Definition") +
  labs(x = "Harrell's C at 5 years (UK Biobank test)", y = NULL,
       title = "Pre-specified recurrent-event models; dashed lines mark EAU high risk",
       caption = "Every other recurrent-event model is in the table above and in supplement S1.")
save_fig(p, "ukb_primary_cindex", height = 4)

## Two cut-offs vs one (primary model)
both(function(s) cache(s, "25_two_vs_one_cut.csv")) %>%
  transmute(Definition = definition, Comparison = comparison,
            `Two cut-offs` = ci(two_threshold, two_lo, two_hi),
            `Single Youden cut-off` = ci(youden, you_lo, you_hi),
            Difference = ci(difference, diff_lo, diff_hi), p = pv(p)) %>%
  tab("Primary model: risk groups from the rule-out + rule-in pair vs a single Youden cut-off (test split).", align = "llcccc") %>%
  collapse_rows(columns = 1, valign = "top") %>%
  save_tab("ukb_two_vs_one_cut")
