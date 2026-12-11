# Figure 8: decision curves (any event, 5-year IPCW net benefit) of yes/no follow-up rules: EAU high risk, high-risk
# PRS, either, and following up everyone except a low-risk PRS with EAU low risk (Updated MA, LDpred2-auto).
# Inputs: DIR_AOU_RES/prs_splits_dca_recurrence_aou.csv (09_prs_case_control section 10c); bootstrap CIs of the
# de-escalation gain from prs_splits_dca_rule_boot_recurrence_aou.csv (section 10h), drawn when present. Outputs:
# DIR_FIGURES/prs/fig_recurrence_dca_rules.*, supp_recurrence_dca_rules_by_ancestry*,
# recurrence_dca_deescalation_gain_by_panel.csv. Run from summary_stats/reporting/: Rscript fig08_dca_rules.R
source("R/prs_helpers.R")

# decision-curve reference strategies named as in 02_recurrence_phenotype, and its 20% threshold line
.fu <- function(x) dplyr::recode(as.character(x), `Treat all` = "Follow-up all", `Treat none` = "Follow-up none")
DCA_REFS <- c("Follow-up all", "Follow-up none")
DCA_20 <- geom_vline(xintercept = 0.2, linetype = "dotted", colour = "grey20", linewidth = 0.6)
DCA_F <- file.path(RES_DIR, "prs_splits_dca_recurrence_aou.csv")
HAVE_DCA <- !SYNTHETIC && file.exists(DCA_F)
if (!HAVE_DCA) message("prs_splits_dca_recurrence_aou.csv not found (09_prs_case_control section 10c): no output")

if (HAVE_DCA) {
  dca_all <- read_csv(DCA_F, show_col_types = FALSE) %>% mutate(model = .fu(model))
  HAVE_RULES <- any(grepl("^Rule: ", dca_all$model))
  if (!HAVE_RULES) message("no follow-up rules in prs_splits_dca_recurrence_aou.csv: no output")
  DEESC <- c("Rule: all except low-risk PRS + EAU low (bottom 5%)", "Rule: all except low-risk PRS + EAU low (bottom 20%)")
}
if (HAVE_DCA && HAVE_RULES) {
  # columns "PRS Top/Bottom 20%" and "PRS Top/Bottom 5%", each with the matching high-risk rules (top cut) and
  # de-escalation rule (bottom cut + EAU low); row 1 net benefit, row 2 net benefit minus following up everyone
  F8_COL <- c(`Follow up everyone` = "grey55", `Follow up no one` = "grey75", `Follow up EAU high risk only` = "grey20",
              `Follow up high-risk PRS only` = "#7B3294", `Follow up EAU high risk or high-risk PRS` = "#009E73",
              `Follow up all except low-risk PRS + EAU low risk` = "#0072B2")
  # bootstrap 95% CIs for the de-escalation rules' net benefit minus following up everyone, at 10-30% (09_prs_case_control
  # section 10h): drawn as point ranges on the difference row only
  F8_BOOT_F <- file.path(RES_DIR, "prs_splits_dca_rule_boot_recurrence_aou.csv")
  F8_BOOT <- if (!SYNTHETIC && file.exists(F8_BOOT_F)) read_csv(F8_BOOT_F, show_col_types = FALSE) else NULL
  .f8_ci <- function(pan) {
    if (is.null(F8_BOOT)) return(NULL)
    F8_BOOT %>% filter(panel == pan) %>%
      transmute(threshold, nb = delta, lo = delta_lo, hi = delta_hi, ci_layer = TRUE,
                col = factor(ifelse(grepl("bottom 20%", rule), "PRS Top/Bottom 20%", "PRS Top/Bottom 5%"), c("PRS Top/Bottom 20%", "PRS Top/Bottom 5%")),
                row = factor("Net benefit minus following up everyone", c("Net benefit", "Net benefit minus following up everyone")))
  }
  .f8_ci_layer <- function(d) if (is.null(d) || !nrow(d)) NULL else
    geom_pointrange(data = d, aes(x = threshold, y = nb, ymin = lo, ymax = hi), inherit.aes = FALSE, show.legend = FALSE,
                    colour = F8_COL[["Follow up all except low-risk PRS + EAU low risk"]], size = 0.2, linewidth = 0.5)
  .f8_plot <- function(pan = "All ancestries", title = NULL) {   # pan: the notebook's panel name
  f8 <- bind_rows(lapply(list(c("Top 20%", "bottom 20%", "PRS Top/Bottom 20%"), c("Top 5%", "bottom 5%", "PRS Top/Bottom 5%")), function(k)
    dca_all %>% filter(panel == pan) %>%
      filter(model %in% c(DCA_REFS, "Rule: EAU high risk", paste0("Rule: PRS high (", k[1], ")"), paste0("Rule: EAU high or PRS high (", k[1], ")"),
                          paste0("Rule: all except low-risk PRS + EAU low (", k[2], ")"))) %>%
      mutate(col = k[3]))) %>% select(-any_of("split")) %>%
    mutate(rule = case_when(model == "Follow-up all" ~ "Follow up everyone", model == "Follow-up none" ~ "Follow up no one",
                            model == "Rule: EAU high risk" ~ "Follow up EAU high risk only",
                            grepl("^Rule: PRS high", model) ~ "Follow up high-risk PRS only",
                            grepl("^Rule: EAU high or", model) ~ "Follow up EAU high risk or high-risk PRS",
                            grepl("all except", model) ~ "Follow up all except low-risk PRS + EAU low risk"),
           rule = factor(rule, names(F8_COL)), col = factor(col, c("PRS Top/Bottom 20%", "PRS Top/Bottom 5%")))
  f8 <- f8 %>% left_join(f8 %>% filter(rule == "Follow up everyone") %>% select(col, threshold, nb_all = net_benefit),
                         by = c("col", "threshold")) %>%
    filter(threshold <= 0.5 + 1e-9) %>%
    tidyr::pivot_longer(c(net_benefit), names_to = "k", values_to = "nb") %>%
    bind_rows(., mutate(., nb = nb - nb_all, k = "diff")) %>%
    mutate(row = factor(ifelse(k == "diff", "Net benefit minus following up everyone", "Net benefit"),
                        c("Net benefit", "Net benefit minus following up everyone"))) %>%
    filter(!(row == "Net benefit" & nb < -0.02), !(row != "Net benefit" & rule == "Follow up no one"))
  ggplot(f8, aes(threshold, nb, colour = rule, linetype = rule %in% c("Follow up everyone", "Follow up no one"))) +
    geom_hline(yintercept = 0, colour = "grey80") + DCA_20 + geom_line(linewidth = 0.75) + .f8_ci_layer(.f8_ci(pan)) +
    ggh4x::facet_grid2(row ~ col, scales = "free_y", switch = "y") +
    # row 2 zoomed on the region around following up everyone (other strategies run off the scale there)
    ggh4x::facetted_pos_scales(y = list(row == "Net benefit" ~ scale_y_continuous(),
                                        row != "Net benefit" ~ scale_y_continuous(limits = c(-0.03, 0.03), oob = scales::oob_keep))) +
    scale_colour_manual(values = F8_COL, name = NULL) +
    scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "dashed"), guide = "none") +
    scale_x_continuous(labels = scales::percent, breaks = seq(0, 0.5, 0.1), limits = c(0, 0.5)) +
    labs(x = "Threshold 5-year recurrence risk (any event)", y = NULL, title = title) + theme_bw(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
          strip.text = element_text(face = "bold"), strip.placement = "outside", plot.title = element_text(face = "bold")) +
    guides(colour = guide_legend(ncol = 2))
  }
  p_f8 <- .f8_plot("All ancestries")
  ggsave(file.path(OUT, "fig_recurrence_dca_rules.pdf"), p_f8, width = 10, height = 8)
  ggsave(file.path(OUT, "fig_recurrence_dca_rules.png"), p_f8, width = 10, height = 8, dpi = 300)
  F8_PANELS <- intersect(SUPP_ANC, unique(dca_all$panel))
  .save_by_anc(setNames(lapply(F8_PANELS, function(pan) .f8_plot(pan, pan)), F8_PANELS), "supp_recurrence_dca_rules_by_ancestry", 10, 8)
  # the de-escalation gain over following up everyone, every panel
  write_csv(dca_all %>% filter(panel %in% c("All ancestries", F8_PANELS), threshold <= 0.5 + 1e-9,
                               model %in% c("Follow-up all", DEESC)) %>%
              select(panel, model, threshold, net_benefit) %>% tidyr::pivot_wider(names_from = model, values_from = net_benefit) %>%
              transmute(panel, threshold, deesc_bottom5_minus_all = .data[[DEESC[1]]] - `Follow-up all`,
                        deesc_bottom20_minus_all = .data[[DEESC[2]]] - `Follow-up all`),
            file.path(OUT, "recurrence_dca_deescalation_gain_by_panel.csv"))
}
