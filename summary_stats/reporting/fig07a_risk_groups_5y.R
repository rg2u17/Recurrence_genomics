# Figure 7A: KM-derived 5-year recurrence risk by PRS percentile cut-off (Updated MA, LDpred2-auto), low-risk groups
# (below the cut) and high-risk groups (at or above it), alone and with EAU low / high risk; plus the low-risk group
# table. Inputs: DIR_AOU_RES/prs_splits_lowrisk5y_recurrence_aou.csv, prs_splits_highrisk5y_recurrence_aou.csv
# (09_prs_case_control sections 10d, 10f). Outputs: DIR_FIGURES/prs/fig_recurrence_riskgroups_5y.*,
# recurrence_riskgroups_5y_values.csv, supp_recurrence_riskgroups_5y_by_ancestry*, recurrence_lowrisk_5y.csv.
# Run from summary_stats/reporting/: Rscript fig07a_risk_groups_5y.R
source("R/prs_helpers.R")

LR_F <- file.path(RES_DIR, "prs_splits_lowrisk5y_recurrence_aou.csv")
HR_F <- file.path(RES_DIR, "prs_splits_highrisk5y_recurrence_aou.csv")
HAVE_LR <- !SYNTHETIC && file.exists(LR_F)
HAVE_HR <- !SYNTHETIC && file.exists(HR_F)
if (!HAVE_LR) message("prs_splits_lowrisk5y_recurrence_aou.csv not found (09_prs_case_control section 10d): no output")

# Low-risk groups: 5-year risk = 1 - Kaplan-Meier at 5 years; first event (from the index stone, EAU at the index
# stone) and any event (every transition, EAU at its start, participant-clustered robust CI)
if (HAVE_LR) {
  lr <- read_csv(LR_F, show_col_types = FALSE) %>%
    mutate(panel = factor(PANEL_LAB[panel], PANEL_LAB), outcome = factor(outcome, c("First recurrence", "Any event"), labels = c("First event", "Any event")),
           eau = factor(eau, c("EAU any", "EAU low")))
  lr_t <- lr %>% filter(!scan | cut == 1) %>%
    mutate(group = ifelse(scan, "Everyone", group),
           group = factor(group, c("Everyone", "Not top 25% (bottom 75%)", "Not top 5% (bottom 95%)", "Q1-Q2 (bottom 40%)", "Q1 (bottom 20%)"))) %>%
    arrange(panel, outcome, eau, group) %>%
    transmute(Panel = as.character(panel), Outcome = as.character(outcome), EAU = as.character(eau), `PRS group` = as.character(group),
              `5-year risk` = ifelse(is.finite(risk5), sprintf("%.1f%% (%.1f–%.1f)", 100 * risk5, 100 * risk5_lo, 100 * risk5_hi), "–"),
              `< 20%` = ifelse(is.na(below_20), "–", ifelse(below_20_ci, "yes (CI)", ifelse(below_20, "point only", "no"))))
  write_csv(lr_t, file.path(OUT, "recurrence_lowrisk_5y.csv"))
}

# Low- and high-risk lines on one percentile axis, faceted by outcome; EAU low / high risk alone as green / red dashed
# reference lines labelled in the right margin
if (HAVE_LR && HAVE_HR) {
  hr5 <- read_csv(HR_F, show_col_types = FALSE) %>%
    mutate(panel = factor(PANEL_LAB[panel], PANEL_LAB), outcome = factor(outcome, c("First recurrence", "Any event"), labels = c("First event", "Any event")),
           eau = factor(eau, c("EAU any", "EAU high")))
  LH_COL <- c(`Low risk PRS` = "#56B4E9", `Low risk PRS + EAU low` = "#009E73",
              `High risk PRS` = "#CC79A7", `High risk PRS + EAU high` = "#C0392B")
  .lh <- function(panels) {
    d <- bind_rows(
      lr %>% filter(scan, panel %in% panels) %>%
        mutate(line = ifelse(eau == "EAU any", "Low risk PRS", "Low risk PRS + EAU low")),
      hr5 %>% filter(scan, panel %in% panels) %>%
        mutate(line = ifelse(eau == "EAU any", "High risk PRS", "High risk PRS + EAU high"))) %>%
      filter(is.finite(risk5)) %>% mutate(line = factor(line, names(LH_COL)), panel = droplevels(factor(panel)))
    eref <- bind_rows(
      lr %>% filter(scan, panel %in% panels, eau == "EAU low", abs(cut - 1) < 1e-9) %>%
        transmute(panel, outcome, ref = "EAU low risk alone", risk5, x = 0.15),
      hr5 %>% filter(scan, panel %in% panels, eau == "EAU high", abs(cut) < 1e-9) %>%
        transmute(panel, outcome, ref = "EAU high risk alone", risk5, x = 0.45)) %>%
      mutate(txt = sprintf("%s: %.1f%%", ref, 100 * risk5), panel = factor(panel, levels(d$panel)))
    hl <- bind_rows(d %>% filter(line == "Low risk PRS + EAU low", abs(cut - 0.05) < 1e-9),
                    d %>% filter(line == "High risk PRS + EAU high", abs(cut - 0.95) < 1e-9)) %>%
      mutate(txt = sprintf("%s\n%.1f%% (%.1f–%.1f)", ifelse(grepl("^Low", line), "Bottom 5% + EAU low", "Top 5% + EAU high"),
                           100 * risk5, 100 * risk5_lo, 100 * risk5_hi))
    er <- eref %>% mutate(lab = sprintf("%s %.1f%%", ifelse(grepl("low", ref), "EAU low", "EAU high"), 100 * risk5),
                          vj = ifelse(grepl("low", ref), 1.15, -0.25))
    ggplot(d, aes(cut, risk5, colour = line, fill = line)) +
      geom_hline(yintercept = 0.2, linetype = "dotted", colour = "grey20", linewidth = 0.6) +
      geom_hline(data = er, aes(yintercept = risk5, colour = ref), linetype = "dashed", linewidth = 0.6, show.legend = FALSE) +
      geom_ribbon(aes(ymin = risk5_lo, ymax = risk5_hi), alpha = 0.12, colour = NA) +
      geom_line(linewidth = 0.7) + geom_point(size = 0.9) +
      geom_text(data = er, aes(x = Inf, y = risk5, label = lab, colour = ref, vjust = vj), inherit.aes = FALSE,
                hjust = -0.05, size = 3, show.legend = FALSE) +
      geom_label(data = d %>% distinct(outcome), aes(x = -Inf, y = Inf, label = outcome), inherit.aes = FALSE,
                 hjust = -0.05, vjust = 1.25, size = 3.8, fontface = "bold", fill = "white", label.size = 0) +   # title inside
      facet_wrap(~outcome, ncol = 1) + coord_cartesian(clip = "off") +
      scale_colour_manual(values = c(LH_COL, `EAU low risk alone` = "#009E73", `EAU high risk alone` = "#C0392B"),
                          breaks = names(LH_COL), aesthetics = c("colour", "fill"), name = NULL) +
      scale_x_continuous(labels = scales::percent, breaks = seq(0, 1, 0.2), expand = expansion(mult = 0.03)) +
      scale_y_continuous(labels = scales::percent) +
      labs(x = "PRS percentile cut-off\nlow-risk = PRS < cut-off; high-risk = PRS ≥ cut-off",
           y = "KM-derived 5-year recurrence risk (95% CI)") + theme_bw(base_size = 11) +
      theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_blank(),
            strip.text = element_blank(), panel.spacing.y = unit(0, "lines"),   # panels joined
            plot.margin = margin(5.5, 75, 5.5, 5.5)) +
      guides(colour = guide_legend(nrow = 2))
  }
  p_lh <- .lh("Trans-ancestry")
  write_csv(bind_rows(lr %>% filter(scan, panel == "Trans-ancestry") %>% mutate(side = "low (below cut)"),
                      hr5 %>% filter(scan, panel == "Trans-ancestry") %>% mutate(side = "high (at or above cut)")) %>%
              transmute(outcome, side, eau, cut, risk5 = round(100 * risk5, 1), lo = round(100 * risk5_lo, 1), hi = round(100 * risk5_hi, 1)),
            file.path(OUT, "recurrence_riskgroups_5y_values.csv"))
  ggsave(file.path(OUT, "fig_recurrence_riskgroups_5y.pdf"), p_lh, width = 8, height = 8)
  ggsave(file.path(OUT, "fig_recurrence_riskgroups_5y.png"), p_lh, width = 8, height = 8, dpi = 300)
  LH_PANELS <- intersect(SUPP_ANC, levels(droplevels(lr$panel)))
  .save_by_anc(setNames(lapply(LH_PANELS, function(pn) .lh(pn) + labs(title = pn) + theme(plot.title = element_text(face = "bold"))), LH_PANELS),
               "supp_recurrence_riskgroups_5y_by_ancestry", 8, 8)
}
