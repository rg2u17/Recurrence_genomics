# Supplementary figure: raw recurrence by PRS (Updated MA, LDpred2-auto; within-ancestry percentiles), descriptive and
# unadjusted. (A) crude recurrence rate per 100 person-years from the first stone by PRS decile; (B) median gap time to
# the next stone (1 - Kaplan-Meier on gap time) by transition and PRS group (bottom 20%, middle 60%, top 20%), log scale;
# 95% CIs from 1,000 participant-level bootstrap replicates. A 25th-percentile version is written as a sensitivity.
# Inputs: DIR_AOU_RES/prs_splits_crude_rate_recurrence_aou.csv, prs_splits_gap_median_recurrence_aou.csv
# (09_prs_case_control section 10l). Outputs: DIR_FIGURES/prs/supp_recurrence_rate_gap_prs.{pdf,png},
# supp_recurrence_rate_gap_prs_p25.pdf, supp_recurrence_rate_gap_prs_by_ancestry*, supp_recurrence_rate_gap_prs_values.csv.
# Run from summary_stats/reporting/: Rscript fig_recurrence_rate_gap.R
source("R/prs_helpers.R")

RG_A_F <- file.path(RES_DIR, "prs_splits_crude_rate_recurrence_aou.csv")
RG_B_F <- file.path(RES_DIR, "prs_splits_gap_median_recurrence_aou.csv")
HAVE_RG <- !SYNTHETIC && file.exists(RG_A_F) && file.exists(RG_B_F)
if (!HAVE_RG) cat("09_prs_case_control section 10l outputs not found: raw rate / gap-time figure skipped.\n")
if (HAVE_RG) {
  RG_A <- read_csv(RG_A_F, show_col_types = FALSE); RG_B <- read_csv(RG_B_F, show_col_types = FALSE)
  RG_COL <- c(`Bottom 20%` = "#009E73", `Middle 60%` = "grey45", `Top 20%` = "#D55E00")   # as figure 9
  .rg_plot <- function(pn, title = NULL, pct = "median") {
    a <- RG_A %>% filter(panel == pn)
    dec <- a %>% filter(kind == "rate_per_100py", split == "Decile") %>%
      mutate(k = as.integer(sub("D", "", group)),
             grp = factor(ifelse(k <= 2, "Bottom 20%", ifelse(k >= 9, "Top 20%", "Middle 60%")), names(RG_COL)))
    if (!nrow(dec)) return(NULL)
    all_r <- a %>% filter(kind == "rate_per_100py", group == "Everyone")
    rr <- a %>% filter(kind == "rate_ratio", group == "Top 10% vs bottom 10%")
    pA <- ggplot(dec, aes(k, estimate, colour = grp)) +
      { if (nrow(all_r)) geom_hline(yintercept = all_r$estimate, linetype = "dashed", colour = "grey50") } +
      geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.35, linewidth = 0.6) +
      scale_x_continuous(breaks = 1:10, labels = paste0("D", 1:10)) +
      scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
      scale_colour_manual(values = RG_COL, name = "PRS group", drop = FALSE) +
      labs(x = "PRS decile (within ancestry)", y = "Recurrences per 100 person-years (95% CI)", title = "A. Crude recurrence rate",
           subtitle = if (nrow(rr)) sprintf("Rate ratio, top 10%% vs bottom 10%%: %.2f (%.2f–%.2f)", rr$estimate, rr$lo, rr$hi))
    b <- RG_B %>% filter(panel == pn, percentile == pct, split %in% c("Everyone", "PRS group")) %>%
      mutate(group = factor(group, c("Everyone", names(RG_COL))),
             x = transition_num + c(-0.225, -0.075, 0.075, 0.225)[as.integer(group)])   # manual dodge
    ylab_b <- if (pct == "median") "Median years to the next stone (95% CI)" else "Years until 25% have had the next stone (95% CI)"
    # log scale (gap times span ~1 to 20+ years); an upper limit or median not reached runs to the top with an arrow,
    # a median not reached is drawn dashed from its lower 95% limit ("at least this long") and labelled NR
    cap <- max(c(b$years, b$hi, b$lo), na.rm = TRUE) * 1.3
    flo <- min(c(b$years, b$lo), na.rm = TRUE) * 0.8
    bb <- b %>% filter(reached) %>% mutate(hi_plot = ifelse(hi_reached, hi, cap))
    nr <- b %>% filter(!reached, is.finite(lo))
    up <- bind_rows(bb %>% filter(!hi_reached), nr)
    pB <- ggplot(bb, aes(x, years, colour = group, shape = group)) +
      geom_linerange(aes(ymin = lo, ymax = hi_plot), linewidth = 0.6) +
      { if (nrow(nr)) geom_linerange(data = nr, aes(x = x, ymin = lo, ymax = cap, colour = group), inherit.aes = FALSE,
                                     linewidth = 0.6, linetype = "22", show.legend = FALSE) } +
      { if (nrow(up)) geom_segment(data = up, aes(x = x, xend = x, y = cap / 1.06, yend = cap, colour = group), inherit.aes = FALSE,
                                   arrow = arrow(length = unit(0.12, "cm")), linewidth = 0.6, show.legend = FALSE) } +
      geom_point(size = 2.2) +
      { if (nrow(nr)) geom_text(data = nr, aes(x = x, y = lo, label = "NR", colour = group), inherit.aes = FALSE,
                                size = 2.8, vjust = 1.6, show.legend = FALSE) } +
      scale_x_continuous(breaks = 1:4, labels = c("1st → 2nd", "2nd → 3rd", "3rd → 4th", "4th+ → next")) +
      scale_y_log10(limits = c(flo, cap), breaks = c(0.5, 1, 2, 5, 10, 20), expand = expansion(mult = c(0.02, 0.01))) +
      scale_colour_manual(values = c(Everyone = "black", RG_COL), name = NULL) +
      scale_shape_manual(values = c(Everyone = 4, `Bottom 20%` = 16, `Middle 60%` = 16, `Top 20%` = 16), name = NULL) +
      labs(x = "Transition (stone number)", y = paste(ylab_b, "(log scale)"), title = "B. Time between stones",
           subtitle = "NR = median not reached (dashed, from its lower 95% limit)")
    patchwork::wrap_plots(pA, pB, nrow = 1) + patchwork::plot_annotation(title = title) &
      theme_bw(base_size = 11) &
      theme(legend.position = "bottom", panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(size = 9, colour = "grey30"))
  }
  p_rg <- .rg_plot("All ancestries")
  .q_pdf <- function(p, f, w, h) {                                # quartz keeps the arrow / ≥ / – glyphs
    f <- file.path(OUT, f)
    if (capabilities("aqua")) grDevices::quartz(type = "pdf", file = f, width = w, height = h) else grDevices::pdf(f, width = w, height = h)
    print(p); invisible(dev.off()) }
  .q_pdf(p_rg, "supp_recurrence_rate_gap_prs.pdf", 12, 5)
  ggsave(file.path(OUT, "supp_recurrence_rate_gap_prs.png"), p_rg, width = 12, height = 5, dpi = 300)
  # sensitivity: 25th percentile instead of the median (the 1st -> 2nd median may not be reached)
  .q_pdf(.rg_plot("All ancestries", pct = "25th percentile"), "supp_recurrence_rate_gap_prs_p25.pdf", 12, 5)
  RG_PANELS <- intersect(SUPP_ANC, unique(RG_A$panel))
  .save_by_anc(setNames(lapply(RG_PANELS, function(pn) .rg_plot(pn, pn)), RG_PANELS), "supp_recurrence_rate_gap_prs_by_ancestry", 12, 5)
  .fmt <- function(e, l, h, ok = TRUE) ifelse(is.na(e), "not reached", sprintf("%.2f (%.2f–%s)", e, l, ifelse(ok & !is.na(h), sprintf("%.2f", h), "NR")))
  write_csv(bind_rows(
    RG_A %>% transmute(panel, part = "A", measure = kind, split, group, value = .fmt(estimate, lo, hi)),
    RG_B %>% transmute(panel, part = "B", measure = paste("gap", percentile), split = paste(split, transition, sep = " | "), group,
                       value = .fmt(ifelse(reached, years, NA), lo, hi, hi_reached))),
    file.path(OUT, "supp_recurrence_rate_gap_prs_values.csv"))
}
