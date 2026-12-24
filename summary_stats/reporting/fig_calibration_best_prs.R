# Supplementary figure: calibration of the best score (Updated MA, LDpred2-auto, learned combination), All of Us test
# set. Observed against mean predicted risk by decile of predicted risk; dashed line = perfect calibration.
# (A) occurrence: logistic models, null (age, sex, PC1-10) and null + PRS; observed = proportion of cases.
# (B) 5-year recurrence, any event: null + EAU and null + EAU + PRS; deciles formed over starting stones, observed =
# Kaplan-Meier. E/O and calibration slope as Supplementary Table 25. Deciles with fewer than 20 events or non-events are
# not exported (All of Us small-cell rule), so some ancestry panels show fewer than ten points.
# Inputs: DIR_AOU_RES/four_model_{occurrence,recurrence}_aou.csv, four_model_{occurrence,recurrence}_calib_aou.csv
# (09_prs_case_control section 9b). Outputs: DIR_FIGURES/prs/supp_calibration_best_prs.{pdf,png},
# supp_calibration_best_prs_by_ancestry.pdf and supp_calibration_best_prs_by_ancestry_{EUR,AMR,AFR}.png.
# Run from summary_stats/reporting/: Rscript fig_calibration_best_prs.R
source("R/prs_helpers.R")

CAL_SRC <- "ldp_newma_comb"
CAL_COL <- c(`Null` = "#4575b4", `Null + EAU` = "#4575b4", `Null + PRS` = "#d73027", `Null + EAU + PRS` = "#d73027")
.cal_panel <- function(cal, met, models, eo, sl, title, subtitle, xlab) {
  d <- cal %>% filter(model %in% models) %>% mutate(model = factor(model, models))
  if (!nrow(d)) return(NULL)
  lim <- range(c(d$predicted, d$observed), na.rm = TRUE); lim <- lim + c(-1, 1) * 0.06 * diff(lim); lim[1] <- max(0, lim[1])
  m <- met %>% filter(model %in% models) %>% mutate(model = factor(model, models)) %>% arrange(model)
  lab <- gsub("(?<=\\s)-(?=\\d)", "\u2212", paste(sprintf("%s: E/O %.2f, slope %.2f", m$model, m[[eo]], m[[sl]]), collapse = "\n"), perl = TRUE)
  ggplot(d, aes(predicted, observed, colour = model)) +
    geom_abline(linetype = "dashed", colour = "grey55") +
    geom_line(linewidth = 0.4) + geom_point(size = 1.8) +
    annotate("text", x = lim[1] + 0.03 * diff(lim), y = lim[2] - 0.03 * diff(lim), label = lab, hjust = 0, vjust = 1, size = 3.1, colour = "grey20", lineheight = 1.05) +
    scale_colour_manual(values = CAL_COL[models], name = NULL, drop = TRUE) +
    scale_x_continuous(labels = scales::label_percent(accuracy = 1)) + scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
    coord_equal(xlim = lim, ylim = lim, expand = FALSE) +
    labs(x = xlab, y = "Observed risk", title = title, subtitle = subtitle)
}
.cal_plot <- function(pn, title = NULL) {
  pA <- .cal_panel(X$occ_cal %>% filter(source == CAL_SRC, panel == pn), X$occ %>% filter(source == CAL_SRC, panel == pn),
                   c("Null", "Null + PRS"), "E_O", "cal_slope", "A. Kidney stone occurrence",
                   "Logistic model; observed = proportion of cases", "Predicted risk (decile mean)")
  pB <- .cal_panel(X$rec_cal %>% filter(source == CAL_SRC, panel == pn), X$rec %>% filter(source == CAL_SRC, panel == pn),
                   c("Null + EAU", "Null + EAU + PRS"), "E_O_5y", "cal_slope_5y", "B. 5-year recurrence (any event)",
                   "Deciles over starting stones; observed = Kaplan–Meier", "Predicted 5-year risk (decile mean)")
  ps <- Filter(Negate(is.null), list(pA, pB))
  if (!length(ps)) return(NULL)
  patchwork::wrap_plots(ps, nrow = 1) + patchwork::plot_annotation(title = title) &
    theme_bw(base_size = 11) &
    theme(legend.position = "bottom", panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 9, colour = "grey30"))
}
.q_pdf_cal <- function(p, f, w, h) {                               # quartz keeps the – and ≥ glyphs
  f <- file.path(OUT, f)
  if (capabilities("aqua")) grDevices::quartz(type = "pdf", file = f, width = w, height = h) else grDevices::pdf(f, width = w, height = h)
  print(p); invisible(dev.off()) }
p_calb <- .cal_plot("Trans-ancestry")
if (!is.null(p_calb)) {
  .q_pdf_cal(p_calb, "supp_calibration_best_prs.pdf", 9.5, 5.2)
  ggsave(file.path(OUT, "supp_calibration_best_prs.png"), p_calb, width = 9.5, height = 5.2, dpi = 300)
  CAL_PANELS <- intersect(SUPP_ANC, as.character(unique(X$occ_cal$panel)))
  .save_by_anc(setNames(lapply(CAL_PANELS, function(pn) .cal_plot(pn, pn)), CAL_PANELS), "supp_calibration_best_prs_by_ancestry", 9.5, 5.2)
}
