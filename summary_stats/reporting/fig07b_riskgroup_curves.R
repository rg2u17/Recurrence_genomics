# Figure 7B: Kaplan-Meier cumulative recurrence risk over the first 5 years for the low- and high-risk PRS / EAU groups
# (Updated MA, LDpred2-auto), first event and any event. Input: DIR_AOU_RES/prs_splits_riskgroup_curves_aou.csv
# (09_prs_case_control section 10f). Outputs: DIR_FIGURES/prs/fig_recurrence_riskgroup_curves.*,
# supp_recurrence_riskgroup_curves_by_ancestry*. Run from summary_stats/reporting/: Rscript fig07b_riskgroup_curves.R
source("R/prs_helpers.R")

CU_F <- file.path(RES_DIR, "prs_splits_riskgroup_curves_aou.csv")
if (SYNTHETIC || !file.exists(CU_F)) message("prs_splits_riskgroup_curves_aou.csv not found (09_prs_case_control section 10f): no output")
if (!SYNTHETIC && file.exists(CU_F)) {
  CU_SIDE <- c(Everyone = "both", `EAU low` = "Low risk", `Bottom 5%` = "Low risk", `Q1 + EAU low` = "Low risk",
               `Bottom 5% + EAU low` = "Low risk", `EAU high` = "High risk", `Top 5%` = "High risk", `Q5 + EAU high` = "High risk",
               `Top 5% + EAU high` = "High risk")
  CU_COL <- c(Everyone = "grey35", `EAU low` = "#a1d99b", `Bottom 5%` = "#7B3294", `Q1 + EAU low` = "#41ab5d",
              `Bottom 5% + EAU low` = "#00441b", `EAU high` = "#fdae6b", `Top 5%` = "#7B3294", `Q5 + EAU high` = "#e6550d",
              `Top 5% + EAU high` = "#7f2704")
  .curves_plot <- function(panels, show_panel = TRUE) {
    cu <- read_csv(CU_F, show_col_types = FALSE) %>%   # strip label "First event" (data label "First recurrence")
      mutate(panel = factor(PANEL_LAB[panel], PANEL_LAB),
             outcome = factor(outcome, c("First recurrence", "Any event"), labels = c("First event", "Any event"))) %>%
      filter(panel %in% panels, group %in% names(CU_SIDE))
    cu <- bind_rows(cu %>% filter(CU_SIDE[group] != "both") %>% mutate(side = CU_SIDE[group]),
                    cu %>% filter(CU_SIDE[group] == "both") %>% tidyr::crossing(side = c("Low risk", "High risk"))) %>%
      mutate(side = factor(side, c("Low risk", "High risk")), group = factor(group, names(CU_COL)),
             ltype = ifelse(group %in% c("Bottom 5%", "Top 5%"), "dashed", "solid"))
    lab5 <- cu %>% group_by(panel, outcome, side, group) %>% slice_max(time, n = 1) %>% ungroup() %>%
      mutate(txt = sprintf("%.0f%%", 100 * risk))
    # two legends, low-risk groups and high-risk groups; "Everyone" is in both panels, listed once (in the low-risk
    # legend) and drawn in grey in the high-risk panel by the second scale too
    LO_G <- c("Everyone", "EAU low", "Bottom 5%", "Q1 + EAU low", "Bottom 5% + EAU low")
    HI_G <- c("Everyone ", "EAU high", "Top 5%", "Q5 + EAU high", "Top 5% + EAU high")
    cu <- cu %>% mutate(g2 = ifelse(side == "High risk" & group == "Everyone", "Everyone ", as.character(group)))
    lab5 <- lab5 %>% mutate(g2 = ifelse(side == "High risk" & group == "Everyone", "Everyone ", as.character(group)))
    COL2 <- c(CU_COL[LO_G], setNames(CU_COL[c("Everyone", HI_G[-1])], HI_G))
    # legend keys only for the groups present (a group below the All of Us small-cell limit is absent in some ancestries)
    LO_P <- intersect(LO_G, unique(cu$g2)); HI_P <- intersect(HI_G[-1], unique(cu$g2))
    .lt <- function(g) ifelse(g %in% c("Bottom 5%", "Top 5%"), "dashed", "solid")
    .lay <- function(gs) list(
      geom_ribbon(data = cu %>% filter(g2 %in% gs), aes(ymin = lo, ymax = hi, fill = g2), alpha = 0.08, colour = NA),
      geom_step(data = cu %>% filter(g2 %in% gs), aes(colour = g2, linetype = ltype), linewidth = 0.7),
      ggrepel::geom_text_repel(data = lab5 %>% filter(g2 %in% gs), aes(label = txt, colour = g2), size = 2.8, show.legend = FALSE,
                               direction = "y", nudge_x = 0.25, hjust = 0, segment.size = 0.2, segment.colour = "grey60",
                               min.segment.length = 0, box.padding = 0.08, seed = 1))
    ggplot(cu, aes(time, risk)) +
      geom_hline(yintercept = 0.2, linetype = "dotted", colour = "grey20", linewidth = 0.5) +
      .lay(LO_G) +
      scale_colour_manual(values = COL2[LO_G], breaks = LO_P, aesthetics = c("colour", "fill"), name = "Low risk",
                          guide = guide_legend(order = 1, nrow = 2, title.position = "top",
                                               override.aes = list(linetype = .lt(LO_P)))) +
      ggnewscale::new_scale_colour() + ggnewscale::new_scale_fill() +
      .lay(HI_G) +
      scale_colour_manual(values = COL2[HI_G], breaks = HI_P, aesthetics = c("colour", "fill"), name = "High risk",
                          guide = guide_legend(order = 2, nrow = 2, title.position = "top",
                                               override.aes = list(linetype = .lt(HI_P)))) +
      # the main figure is trans-ancestry only (stated in the legend), so the strips show the side only
      (if (show_panel) facet_grid(outcome ~ interaction(side, panel, sep = ", ")) else facet_grid(outcome ~ side)) +
      scale_linetype_identity() +
      scale_x_continuous(breaks = 0:5, limits = c(0, 5.9)) + scale_y_continuous(labels = scales::percent) +
      labs(x = "Years since index stone", y = "KM-derived cumulative recurrence risk (95% CI)") + theme_bw(base_size = 11) +
      theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
            strip.text = element_text(face = "bold"), legend.title = element_text(face = "bold"),
            legend.background = element_rect(colour = "grey70", linewidth = 0.3), legend.box.spacing = unit(0.3, "cm"))
  }
  p_cu <- .curves_plot("Trans-ancestry", show_panel = FALSE)
  ggsave(file.path(OUT, "fig_recurrence_riskgroup_curves.pdf"), p_cu, width = 10, height = 7)
  ggsave(file.path(OUT, "fig_recurrence_riskgroup_curves.png"), p_cu, width = 10, height = 7, dpi = 300)
  CU_PANELS <- intersect(SUPP_ANC, unique(PANEL_LAB[read_csv(CU_F, show_col_types = FALSE)$panel]))
  .save_by_anc(setNames(lapply(CU_PANELS, function(pn) .curves_plot(pn, show_panel = FALSE) + labs(title = pn) +
                                 theme(plot.title = element_text(face = "bold"))), CU_PANELS),
               "supp_recurrence_riskgroup_curves_by_ancestry", 10, 7)
}
