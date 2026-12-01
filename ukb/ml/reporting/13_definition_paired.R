## 13_definition_paired.R: All of Us paired comparison of the original vs ICD-pair model sets on the
## same participants and outcome (participant-clustered paired bootstrap, Holm within metric and
## population), and recurrence rate / gap-time hazard by stone number. Reads the paired export and the
## recurrent_event_rate_ratios_aou exports.  Run from ukb/ml/: Rscript reporting/13_definition_paired.R
source("reporting/common.R")

pr <- rd(AOU_PAIRED_FILE)
pr %>% arrange(population, metric, desc(primary), desc(delta)) %>%
  transmute(Population = population, Metric = sub(" \\(.*", "", metric),
            Model = paste0(key_label(key), ifelse(primary, " ●", "")),
            `n (events)` = sprintf("%s (%s)", format(n_participants, big.mark = ","), format(n_events, big.mark = ",")),
            Original = ci(value_a, a_lo, a_hi), `ICD-pair` = ci(value_b, b_lo, b_hi),
            `Δ (95% CI)` = ci(delta, delta_lo, delta_hi), p = pv(p), `p (Holm)` = pv(p_holm)) %>%
  tab("All of Us, original vs ICD-pair definition. ● primary model.", align = "lllcccccc") %>%
  collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("aou_definition_paired")

p <- pr %>% mutate(lab = key_label(key), metric = ifelse(grepl("C-index", metric), "C-index, recurrent events", "AUC, binary models"),
              sig = ifelse(p_holm < 0.05, "Holm p < 0.05", "not significant")) %>%
  ggplot(aes(delta, reorder(lab, delta), colour = sig)) +
  geom_vline(xintercept = 0, colour = COL[["grey"]], linetype = 2) +
  geom_pointrange(aes(xmin = delta_lo, xmax = delta_hi), size = 0.28) +
  facet_grid(metric ~ population, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c(`Holm p < 0.05` = "#2a7f62", `not significant` = COL[["grey"]]), name = NULL) +
  labs(x = "ICD-pair minus original (95% CI)", y = NULL, title = "Paired difference between definitions, All of Us")
save_fig(p, "aou_definition_paired", height = 7)

## Recurrence rate by stone number
both(function(s) aou(s, "recurrent_event_rate_ratios_aou")) %>%
  transmute(Definition = definition, Model = model, Comparison = term,
            `Ratio (95% CI)` = sprintf("%.2f (%.2f–%.2f)", RR, CI_low, CI_high), p) %>%
  tab("All of Us: recurrence rate (Poisson) and gap-time hazard (Cox) by stone number, relative to the 1st stone.", align = "lllcc") %>%
  collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("aou_rate_ratios")
