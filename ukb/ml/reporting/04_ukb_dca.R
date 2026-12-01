## 04_ukb_dca.R: UK Biobank decision curves (IPCW net benefit, >= 1 further stone within 5 years) for
## both definitions: binary models with the top 3 per panel, net benefit at chosen thresholds, the
## primary PWP model and the two-cut-off rule. Reads dca_*.csv and pwp_dca.csv from each output
## folder and 25_two_vs_one_cut_dca.csv from each cache.  Run from ukb/ml/: Rscript reporting/04_ukb_dca.R
source("reporting/common.R")

ukb_cmp <- c(`Follow-up all` = "Follow up all", `Follow-up none` = "Follow up none",
             `EAU high-risk` = "EAU high risk", `EAU + recurrent-disease >=2` = "EAU high risk or ≥2 stones",
             `EAU high risk or >= 2 stones` = "EAU high risk or ≥2 stones",
             `Follow up all` = "Follow up all", `Follow up none` = "Follow up none", `EAU high risk` = "EAU high risk")
dca_ukb <- both(function(s) {
  d  <- bind_rows(outp(s, "dca_any_event.csv"), outp(s, "dca_per_event.csv"))
  rk <- bind_rows(outp(s, "dca_any_event_model_rank.csv"), outp(s, "dca_per_event_model_rank.csv"))
  top <- rk %>% filter(rank <= 3) %>% select(facet, strategy, rank, auc_ipcw)
  d %>% left_join(top, by = c("facet", "strategy")) %>%
    filter(strategy %in% names(ukb_cmp) | !is.na(rank)) %>%
    mutate(panel = recode(facet, `Any event, >=1 subsequent` = "Any event (pooled)",
                          `1st event` = "1st stone", `2nd event` = "2nd stone", `3rd event` = "3rd stone", `4th event` = "4th stone"),
           panel = factor(panel, c("Any event (pooled)", "1st stone", "2nd stone", "3rd stone", "4th stone")),
           kind = ifelse(strategy %in% names(ukb_cmp), "comparator", "model"),
           strat = ifelse(kind == "comparator", unname(ukb_cmp[strategy]),
                          sprintf("%s (AUC %.3f)", sub(" - All features \\+ PRS", " + PRS", sub(" - All features \\(no PRS\\)", "", strategy)), auc_ipcw))) })

## Binary models, one figure per definition
save_fig(dca_plot(filter(dca_ukb, definition == "ICD-pair"), "UK Biobank test split, ICD-pair definition",
                  "≥1 further stone within 5 years; top 3 models per panel by IPCW AUC"),
         "ukb_dca_icd_pair", height = 7.5)
save_fig(dca_plot(filter(dca_ukb, definition == "Original"), "UK Biobank test split, original definition",
                  "≥1 further stone within 5 years; top 3 models per panel by IPCW AUC"),
         "ukb_dca_original", height = 7.5)

## Net benefit at chosen thresholds
dca_ukb %>% mutate(pt = round(threshold, 2)) %>% filter(pt %in% c(0.10, 0.20, 0.25, 0.30)) %>%
  group_by(definition, panel, pt) %>%
  mutate(ref = max(c(nb[strat == "Follow up all"], 0), na.rm = TRUE)) %>% ungroup() %>%
  filter(panel %in% c("Any event (pooled)", "1st stone"), !strat %in% c("Follow up all", "Follow up none")) %>%
  transmute(Definition = definition, Panel = panel, Strategy = strat, pt = sprintf("%d%%", round(100 * pt)), gain = sg(nb - ref)) %>%
  pivot_wider(names_from = pt, values_from = gain) %>%
  arrange(Definition, Panel) %>%
  tab("UK Biobank test split: gain in net benefit over the better of follow-up-all and follow-up-none. Positive means the strategy beats both defaults.",
      align = "lllcccc") %>%
  collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("ukb_dca_net_benefit")

## Primary model (PWP 5-year absolute risk on the test intervals) and the two-cut-off rule
line_dca <- function(d, model_cols, title, sub = NULL) {
  cmp <- d$series %in% names(CMP)
  ggplot(d, aes(pt, nb, colour = series, linetype = series)) +
    geom_hline(yintercept = 0, colour = "grey85") +
    geom_line(data = d[!cmp, ], linewidth = 0.7) + geom_line(data = d[cmp, ], linewidth = 0.7) +
    facet_wrap(~ definition) +
    scale_colour_manual(values = c(CMP, model_cols), name = NULL) +
    scale_linetype_manual(values = c(CMP_LT, setNames(rep(1, length(model_cols)), names(model_cols))), name = NULL) +
    scale_x_continuous(labels = function(x) paste0(round(100 * x), "%")) +
    coord_cartesian(ylim = c(-0.03, max(d$nb[d$series == "Follow up all"]) * 1.05)) +
    guides(colour = guide_legend(nrow = 2)) +
    labs(x = "Threshold probability", y = "Net benefit", title = title, subtitle = sub)
}
pw <- both(function(s) outp(s, "pwp_dca.csv")) %>% filter(pt <= 0.4 + 1e-9) %>%
  mutate(series = ifelse(strategy %in% names(ukb_cmp), unname(ukb_cmp[strategy]), sub(" \\(5-y risk\\)", "", strategy)))
pw_n <- pw %>% distinct(definition, n_participants, n_intervals, prevalence_ipcw)
save_fig(line_dca(pw, c(`PWP gap-time, all predictors + PRS` = MODEL_PAL[1], `PWP gap-time, all predictors` = MODEL_PAL[2]),
                  "PWP gap-time 5-year absolute risk, UK Biobank test intervals",
                  paste(sprintf("%s: %s participants, %s intervals, 5-y IPCW risk %.1f%%", pw_n$definition, pw_n$n_participants,
                                pw_n$n_intervals, 100 * pw_n$prevalence_ipcw), collapse = "  ·  ")),
         "ukb_dca_pwp", height = 4.4)

tc <- both(function(s) cache(s, "25_two_vs_one_cut_dca.csv")) %>% filter(pt <= 0.4 + 1e-9) %>%
  mutate(series = ifelse(strategy %in% names(ukb_cmp), unname(ukb_cmp[strategy]), strategy))
save_fig(line_dca(tc, c(`Discharge low tier (rule-out cut)` = MODEL_PAL[1], `Discharge below Youden cut` = MODEL_PAL[3]),
                  "Primary model: discharge the low tier (frozen rule-out cut) vs discharge below the Youden cut"),
         "ukb_dca_two_cut", height = 4.2)
