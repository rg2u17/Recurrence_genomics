# Figure 6: PRS odds and hazard ratios in the layout of Cao et al. 2025 Fig 4B (per SD; quintiles vs Q3; top 5% vs Q3),
# occurrence (OR vs null) and recurrence (PWP HR vs null + EAU), best score per GWAS source; supplementary: every
# score, and each ancestry. Inputs: see R/prs_helpers.R. Outputs: DIR_FIGURES/prs/fig_summary_cao_layout.*,
# supp_summary_cao_layout_*. Run from summary_stats/reporting/: Rscript fig06_prs_forest.R
source("R/prs_helpers.R")

CAO_CAT <- c(`Per SD` = "Per SD", `Q1 vs Q3` = "Q1", `Q2 vs Q3` = "Q2", Q3 = "Q3\n(ref)",
             `Q4 vs Q3` = "Q4", `Q5 vs Q3` = "Q5", `Top 5% vs Q3` = "Top 5%")
CAO_FAC <- c(`Per SD` = "Per SD", `Q1 vs Q3` = "Quintiles", `Q2 vs Q3` = "Quintiles", Q3 = "Quintiles",
             `Q4 vs Q3` = "Quintiles", `Q5 vs Q3` = "Quintiles", `Top 5% vs Q3` = "Top 5%")
CAO_FAC_LAB <- c(`Per SD` = "Per SD", Quintiles = "Quintiles, vs Q3", `Top 5%` = "Top 5%, vs Q3")
CAO_OUT_LAB <- c(occ = "Occurrence\n(vs null)", rec = "Recurrence\n(vs EAU)")
CAO_YLAB <- c(occ = "Odds ratio (95% CI)", rec = "Hazard ratio (95% CI)")
CAO_PUB_LAB <- "Cao et al. 2025, published PRS-CT"
# results (fill, circles) and references (dark grey triangles) in two separate, boxed legends, references first.
# EAU reference: high vs low risk (up-triangle) for per SD, Q4-Q5 and top 5%; its inverse, low vs high risk
# (down-triangle), for Q1-Q2; in the quintile panel one reference spans Q1-Q2 and one Q4-Q5.
RES_COL <- c(`UKB EUR` = "#E69F00", `Cao et al. 2025` = "#009E73", `Updated MA` = "#0072B2", `SPARE (EUR test set)` = "#CC79A7")
.eau_lab <- function(pan) if (pan == .TRANS) c(hi = "EAU only, high vs low risk", lo = "EAU only, low vs high risk") else
  c(hi = "EAU (null + EAU), high vs low risk", lo = "EAU (null + EAU), low vs high risk")
REF_SHP <- c(setNames(24, CAO_PUB_LAB), setNames(c(24, 25), .eau_lab(.TRANS)),
             setNames(c(24, 25), .eau_lab("other")))
SRC_COL <- c(setNames(rep("grey25", length(REF_SHP)), names(REF_SHP)), RES_COL)
# Recurrence reference in the trans-ancestry figure: EAU high risk alone, PWP gap-time, whole All of Us stone-former
# cohort (02_recurrence_phenotype: coxph(Surv(gap, event) ~ eau_high + strata(from_event_num) + cluster(participant_id))).
# Other ancestries use the estimate from the PRS models' own null + EAU model.
EAU_ONLY <- tibble(lab = "EAU only", est = 1.10, lo = 1.02, hi = 1.18)
# LDpred2-auto (the main figure's scores) circles, C+T triangles
METH_SHP <- c(Reference = 23, `C+T` = 24, `LDpred2-auto` = 21, `PRS-CSx` = 22)
# best score per GWAS source and outcome: trans-ancestry discrimination (occurrence dAUC; recurrence C, null + EAU + score)
CAO_BEST <- bind_rows(
  X$occ %>% filter(as.character(panel) == .TRANS, model == "Null + PRS", dataset %in% SUM_DS) %>% group_by(dataset) %>%
    slice_max(dAUC, n = 1, with_ties = FALSE) %>% ungroup() %>% transmute(src = as.character(dataset), method = as.character(method), out = "occ"),
  X$rec %>% filter(as.character(panel) == .TRANS, model == "Null + EAU + PRS", dataset %in% SUM_DS) %>% group_by(dataset) %>%
    slice_max(C_pwp, n = 1, with_ties = FALSE) %>% ungroup() %>% transmute(src = as.character(dataset), method = as.character(method), out = "rec"),
  if (!is.null(SP_FM0)) SP_FM0 %>% filter(model == "Null + EAU + PRS") %>% slice_max(C_pwp, n = 1, with_ties = FALSE) %>%
    transmute(src = SP_DS, method = unname(SP_METH[score]), out = "rec"))
print(CAO_BEST)
# horizontal slots within a category. all scores: the reference, then each method's sources, a gap between methods;
# best: the reference, then one slot per source
.slots <- function(best) {
  s <- if (best) tibble(src = c("Reference", SUM_DS, SP_DS), g = 1) else
    bind_rows(tibble(src = "Reference", method = "Reference"),
              expand_grid(method = c("C+T", "LDpred2-auto"), src = c(SUM_DS, SP_DS)),
              tibble(method = "PRS-CSx", src = SUM_DS)) %>% mutate(g = cumsum(method != lag(method, default = "")))
  s <- s %>% mutate(pos = row_number() - 1 + 0.9 * (g - 1), off = (pos - max(pos) / 2) / max(pos) * (if (best) 0.7 else 0.84))
  if (best) select(s, src, off) else select(s, src, method, off)
}
.cao_data <- function(pan, best) {
  sp <- if (pan %in% c(.TRANS, "EUR") && !is.null(SP_SPL0)) SP_SPL0 %>%
    transmute(src = SP_DS, method = unname(SP_METH[score]), split, out = "rec", est = HR_pwp, lo = HR_pwp_lo, hi = HR_pwp_hi)
  eau <- EAU_REF %>% filter(as.character(panel) == pan)
  d <- bind_rows(
    X$sp_occ %>% filter(as.character(panel) == pan) %>%
      transmute(src = as.character(dataset), method = as.character(method), split, out = "occ", est = OR, lo = OR_lo, hi = OR_hi),
    X$sp_rec %>% filter(as.character(panel) == pan) %>%
      transmute(src = as.character(dataset), method = as.character(method), split, out = "rec", est = HR_pwp, lo = HR_pwp_lo, hi = HR_pwp_hi),
    sp) %>% filter(split %in% names(CAO_CAT), is.finite(est), src %in% c(SUM_DS, SP_DS))
  if (best) d <- semi_join(d, CAO_BEST, by = c("src", "method", "out"))
  # reference: Cao's published PRS-CT (occurrence), EAU high risk (recurrence; the same estimate in every coding)
  ref <- bind_rows(
    CAO_REF %>% transmute(lab = CAO_PUB_LAB, split, out = "occ", est, lo, hi),
    {
      e <- if (pan == .TRANS) EAU_ONLY else if (nrow(eau)) tibble(est = eau$est, lo = eau$lo, hi = eau$hi) else NULL
      el <- .eau_lab(pan)
      if (!is.null(e)) bind_rows(
        tibble(lab = el[["hi"]], split = c("Per SD", "Top 5% vs Q3"), est = e$est, lo = e$lo, hi = e$hi),
        tibble(lab = el[["lo"]], split = "Q1 vs Q3", est = 1 / e$est, lo = 1 / e$hi, hi = 1 / e$lo, xg = 1.5),   # spans Q1-Q2
        tibble(lab = el[["hi"]], split = "Q4 vs Q3", est = e$est, lo = e$lo, hi = e$hi, xg = 4.5)) %>%          # spans Q4-Q5
        mutate(out = "rec")
    }) %>%
    mutate(src = "Reference", method = "Reference")
  d <- bind_rows(d %>% mutate(lab = src), ref)
  # the middle quintile: 1 by definition, one point per score present (as Cao's 40-60% (ref))
  d <- bind_rows(d, d %>% filter(src != "Reference") %>% distinct(src, method, lab, out) %>%
                   mutate(split = "Q3", est = 1, lo = NA_real_, hi = NA_real_))
  d %>% inner_join(.slots(best), by = intersect(c("src", "method"), names(.slots(best)))) %>%
    mutate(fac = CAO_FAC[split], lab = factor(lab, names(SRC_COL)), method = factor(method, names(METH_SHP)))
}
.cao_cell <- function(d, o, f, ylim, first_col, last_col, top_row, best) {
  if (!"xg" %in% names(d)) d$xg <- NA_real_
  dd <- d %>% filter(out == o, fac == f) %>%
    mutate(xc = match(split, names(CAO_CAT)[CAO_FAC == f]), x = ifelse(is.na(xg), xc + off, xg),
           x0 = ifelse(is.na(xg), xc - 0.45, xg - 0.95), x1 = ifelse(is.na(xg), xc + 0.45, xg + 0.95),
           row_lab = CAO_OUT_LAB[[o]], col_lab = CAO_FAC_LAB[[f]])
  rl <- dd %>% filter(src == "Reference"); rs <- dd %>% filter(src != "Reference")
  refs_all <- intersect(names(REF_SHP), as.character(unique(d$lab[d$src == "Reference"])))
  res_all  <- intersect(names(RES_COL), as.character(unique(d$lab[d$src != "Reference"])))
  cats <- unname(CAO_CAT[CAO_FAC == f]); n <- length(cats)
  g <- ggplot(dd, aes(x, est)) +
    geom_vline(xintercept = seq_len(n - 1) + 0.5, colour = "grey88", linewidth = 0.3) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
    # references: dotted line across the group, CI, dark grey triangle
    geom_segment(data = rl, aes(x = x0, xend = x1, y = est, yend = est), colour = "grey25", linetype = "dotted", linewidth = 0.6) +
    geom_errorbar(data = rl, aes(ymin = lo, ymax = hi), colour = "grey25", width = 0, linewidth = 0.6, na.rm = TRUE) +
    geom_point(data = bind_rows(rl, tibble(lab = factor(refs_all, levels(dd$lab)), x = NA_real_, est = NA_real_,
                                           row_lab = CAO_OUT_LAB[[o]], col_lab = CAO_FAC_LAB[[f]])),
               aes(shape = lab), fill = "grey25", colour = "grey10", size = 3, stroke = 0.3, na.rm = TRUE) +
    scale_shape_manual(values = REF_SHP, limits = refs_all, drop = FALSE, name = "Reference",
                       guide = guide_legend(order = 1, nrow = 1, override.aes = list(size = 3.5))) +
    ggnewscale::new_scale("shape") +
    # results
    geom_errorbar(data = rs, aes(ymin = lo, ymax = hi, colour = lab), width = 0, linewidth = if (best) 0.6 else 0.45,
                  na.rm = TRUE, show.legend = FALSE) +
    scale_colour_manual(values = SRC_COL, guide = "none") +
    { if (best) geom_point(data = bind_rows(rs, tibble(lab = factor(res_all, levels(dd$lab)), x = NA_real_, est = NA_real_,
                                                     row_lab = CAO_OUT_LAB[[o]], col_lab = CAO_FAC_LAB[[f]])),
                           aes(fill = lab), shape = 21, size = 2.8, stroke = 0.25, colour = "grey15", na.rm = TRUE)
      else geom_point(data = rs, aes(fill = lab, shape = method), size = 2, stroke = 0.25, colour = "grey15") } +
    scale_fill_manual(values = RES_COL, limits = res_all, drop = FALSE, name = "Results",
                      guide = guide_legend(order = 2, nrow = 1, override.aes = list(shape = 21, size = 3.5))) +
    { if (!best) scale_shape_manual(values = METH_SHP[names(METH_SHP) != "Reference"],
                                    limits = intersect(setdiff(names(METH_SHP), "Reference"), as.character(unique(d$method))),
                                    name = "Method", guide = guide_legend(order = 3, nrow = 1, override.aes = list(size = 3.5, fill = "grey70"))) } +
    facet_grid(row_lab ~ col_lab) +
    scale_x_continuous(breaks = seq_len(n), labels = cats, limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    scale_y_log10(limits = ylim, breaks = .log_breaks, labels = function(x) format(x, drop0trailing = TRUE)) +
    labs(x = NULL, y = if (first_col) CAO_YLAB[[o]] else NULL) + theme_bw(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          strip.background = element_rect(fill = "grey95"), strip.text = element_text(face = "bold"),
          legend.background = element_rect(fill = "white", colour = "grey55", linewidth = 0.3),   # a box round each legend
          legend.title = element_text(face = "bold"))
  if (!top_row) g <- g + theme(strip.text.x = element_blank(), strip.background.x = element_blank())
  if (top_row) g <- g + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())   # one set of x labels, under the bottom row
  if (!last_col) g <- g + theme(strip.text.y = element_blank(), strip.background.y = element_blank())
  if (!first_col) g <- g + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  g
}
.p_cao <- function(pan, best = TRUE, title = NULL) {
  d <- .cao_data(pan, best)
  cells <- list()
  for (o in c("occ", "rec")) {
    z <- d %>% filter(out == o); yl <- range(c(z$est, z$lo, z$hi, 1), na.rm = TRUE) * c(0.97, 1.03)   # one scale per row
    for (f in names(CAO_FAC_LAB))
      cells[[paste(o, f)]] <- .cao_cell(d, o, f, yl, first_col = f == "Per SD", last_col = f == "Top 5%", top_row = o == "occ", best)
  }
  patchwork::wrap_plots(cells, nrow = 2, widths = if (best) c(1.4, 5, 1.4) else c(1.6, 5, 1.6)) +
    patchwork::plot_layout(guides = "collect") + patchwork::plot_annotation(title = title) &
    theme(legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(0.6, "cm"),
          plot.title = element_text(face = "bold"))
}
p_cao <- .p_cao(.TRANS, best = TRUE)
ggsave(file.path(OUT, "fig_summary_cao_layout.pdf"), p_cao, width = 14, height = 8)                       # main: best score per source
ggsave(file.path(OUT, "fig_summary_cao_layout.png"), p_cao, width = 14, height = 8, dpi = 300)
p_cao_all <- .p_cao(.TRANS, best = FALSE)
ggsave(file.path(OUT, "supp_summary_cao_layout_all_scores.pdf"), p_cao_all, width = 16, height = 8)      # supplementary: every score
ggsave(file.path(OUT, "supp_summary_cao_layout_all_scores.png"), p_cao_all, width = 16, height = 8, dpi = 300)
CAO_PANELS <- intersect(SUPP_ANC, as.character(unique(X$sp_rec$panel)))
.save_by_anc(setNames(lapply(CAO_PANELS, function(pan) .p_cao(pan, TRUE, pan)), CAO_PANELS),
             "supp_summary_cao_layout_by_ancestry", 14, 8)
.save_by_anc(setNames(lapply(CAO_PANELS, function(pan) .p_cao(pan, FALSE, pan)), CAO_PANELS),
             "supp_summary_cao_layout_all_scores_by_ancestry", 16, 8)
