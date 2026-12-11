# Figures 6-11 with the ancestries side by side. Two versions of each: trans-ancestry + EUR (*_ta_eur) and every ancestry
# with enough data (*_all_ancestries: trans-ancestry, EUR, AFR, AMR and EAS; EAS has too few recurrences, so it appears
# in the occurrence parts of figures 6 and 10 only and the recurrence figures 7, 8, 9 and 11 stop at AMR). Same data,
# scores and references as the trans-ancestry figures; each ancestry is a row or column of one figure. Figure 10's value
# column is left out (values in the CSVs). Figure 9: an ancestry without section 10g's EAU-stratified curves carries the
# EAU low / high curves as dashed references on its "All stone formers" panel. Figures 7A, 7B and 8 need their own
# inputs (see those scripts) and are skipped without them.
# Sources fig06-fig09 and R/prs_auc_figure.R for their plotting functions, so it also rewrites figures 6-9.
# Outputs: DIR_FIGURES/prs/fig_*_{ta_eur,all_ancestries}.pdf/.png.
# Run from summary_stats/reporting/: Rscript fig_all_ancestries.R
for (.f in c("fig06_prs_forest.R", "fig07a_risk_groups_5y.R", "fig07b_riskgroup_curves.R", "fig08_dca_rules.R",
             "fig09_na_prs_eau.R")) source(.f)
source("R/prs_auc_figure.R")

ANC_SETS <- list(ta_eur = c(.TRANS, "EUR"), all_ancestries = c(.TRANS, "EUR", "AFR", "AMR", "EAS"))
REC_PANELS <- as.character(unique(X$rec$panel))                # ancestries with recurrence modelled (not EAS)
NOT_EST <- "Too few recurrences to model"
NB_PAN <- setNames(names(PANEL_LAB), PANEL_LAB)            # "Trans-ancestry" -> "All ancestries" (the notebook's panel names)
.save_one <- function(p, stem, w, h) {
  f <- file.path(OUT, paste0(stem, ".pdf"))
  if (capabilities("aqua")) grDevices::quartz(type = "pdf", file = f, width = w, height = h) else grDevices::pdf(f, width = w, height = h)
  if (inherits(p, "gtable")) { grid::grid.newpage(); grid::grid.draw(p) } else print(p)
  invisible(dev.off())
  ggsave(file.path(OUT, paste0(stem, ".png")), p, width = w, height = h, dpi = 300)
}
TH_ALL <- theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"), legend.title = element_text(face = "bold"))

# ---- figure 6: OR / HR forest, one row per ancestry, occurrence | recurrence ----------------------------------------
CAT_ALL <- names(CAO_CAT)                                   # Per SD, Q1-Q5 (Q3 ref), Top 5% on one axis
OUT_ALL <- c(occ = "Occurrence: odds ratio vs null (95% CI)", rec = "Recurrence: hazard ratio vs null + EAU (95% CI)")
.cao_all <- function(panels) {
  d <- bind_rows(lapply(panels, function(pan) .cao_data(pan, TRUE) %>% mutate(panel = pan)))
  if (!"xg" %in% names(d)) d$xg <- NA_real_
  d <- d %>% mutate(xc = match(split, CAT_ALL), x = ifelse(is.na(xg), xc + off, xg + 1),          # xg: quintile-panel units
                    x0 = ifelse(is.na(xg), xc - 0.45, xg + 1 - 0.95), x1 = ifelse(is.na(xg), xc + 0.45, xg + 1 + 0.95),
                    out_lab = factor(OUT_ALL[out], OUT_ALL), panel = factor(panel, panels))
  rl <- d %>% filter(src == "Reference"); rs <- d %>% filter(src != "Reference")
  miss <- tidyr::expand_grid(panel = factor(panels, panels), out = names(OUT_ALL)) %>%
    anti_join(rs %>% distinct(panel, out), by = c("panel", "out")) %>% mutate(out_lab = factor(OUT_ALL[out], OUT_ALL))
  rl <- rl %>% anti_join(miss, by = c("panel", "out"))          # no reference drawn where there are no results
  ggplot(d, aes(x, est)) +
    geom_vline(xintercept = c(2.5, 3.5, 4.5, 5.5), colour = "grey90", linewidth = 0.3) +
    geom_vline(xintercept = c(1.5, 6.5), colour = "grey60", linewidth = 0.4) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_segment(data = rl, aes(x = x0, xend = x1, y = est, yend = est), colour = "grey25", linetype = "dotted", linewidth = 0.5) +
    geom_errorbar(data = rl, aes(ymin = lo, ymax = hi), colour = "grey25", width = 0, linewidth = 0.5, na.rm = TRUE) +
    geom_point(data = rl, aes(shape = lab), fill = "grey25", colour = "grey10", size = 2.4, stroke = 0.3) +
    scale_shape_manual(values = REF_SHP, limits = intersect(names(REF_SHP), as.character(unique(rl$lab))), name = "Reference",
                       guide = guide_legend(order = 1, ncol = 2, override.aes = list(size = 3))) +
    geom_errorbar(data = rs, aes(ymin = lo, ymax = hi, colour = lab), width = 0, linewidth = 0.55, na.rm = TRUE, show.legend = FALSE) +
    scale_colour_manual(values = SRC_COL, guide = "none") +
    geom_point(data = rs, aes(fill = lab), shape = 21, size = 2.3, stroke = 0.25, colour = "grey15") +
    scale_fill_manual(values = RES_COL, limits = intersect(names(RES_COL), as.character(unique(rs$lab))), name = "Results",
                      guide = guide_legend(order = 2, ncol = 1, override.aes = list(size = 3))) +
    { if (nrow(miss)) geom_label(data = miss, aes(x = 4, y = 1, label = NOT_EST), inherit.aes = FALSE, colour = "grey35", size = 3.4,
                                 fill = "white", label.size = 0) } +
    ggh4x::facet_grid2(panel ~ out_lab, scales = "free_y", independent = "y") +
    scale_x_continuous(breaks = seq_along(CAT_ALL), labels = unname(CAO_CAT), limits = c(0.5, 7.5), expand = c(0, 0)) +
    scale_y_log10(breaks = .log_breaks, labels = function(x) format(x, drop0trailing = TRUE)) +
    labs(x = NULL, y = NULL) + TH_ALL + theme(panel.grid.major.x = element_blank())
}

# ---- figures 10 and 11: AUC / C of every model, one column per ancestry ------------------------------------------
OUT_LAB_ALL <- c(`Occurrence: AUC` = "Occurrence\nAUC (95% CI)",
                 `Recurrence: time-dependent AUC at 5 years` = "Recurrence (any event)\ntime-dependent AUC at 5 years (95% CI)",
                 `Recurrence: C-index` = "Recurrence\nPWP gap-time Harrell's C (95% CI)")
AUC_COL_ALL <- c(Reference = "grey25", `Cao et al. 2025` = "#009E73", `Updated MA` = "#0072B2", setNames("#CC79A7", SP_DS))
.fig10_all <- function(panels, metric = "tdAUC_5y", occ = TRUE) {
  tabs <- lapply(panels, function(pan) .fig10(pan, metric = metric, occ = occ)$tab %>% mutate(panel = pan))
  key <- function(t) paste(t$outcome, t$row)
  lv <- rev(unique(c(key(tabs[[1]]), unlist(lapply(tabs[-1], key)))))   # trans-ancestry row order in every column
  A <- bind_rows(tabs) %>%
    mutate(rowk = factor(paste(outcome, row), lv), outcome = factor(unname(OUT_LAB_ALL[outcome]), unname(OUT_LAB_ALL)),
           grp = factor(src, c("Reference", "Cao et al. 2025", "Updated MA", SP_DS)),
           ylab = ifelse(kind == "Reference model", row, method), panel = factor(panel, panels))
  nulls <- A %>% filter(kind == "Reference model") %>% select(panel, outcome, est, row) %>%
    inner_join(A %>% distinct(outcome, grp), by = "outcome", relationship = "many-to-many")
  one <- nlevels(droplevels(A$outcome)) == 1
  # an ancestry without an outcome (EAS recurrence): a note on that block's first row
  first <- A %>% filter(kind == "Reference model") %>% distinct(outcome, grp, rowk)
  miss <- tidyr::expand_grid(panel = factor(panels, panels), outcome = unique(A$outcome)) %>%
    anti_join(A %>% distinct(panel, outcome), by = c("panel", "outcome")) %>% inner_join(first, by = "outcome")
  ggplot(A, aes(est, rowk, colour = src)) +
    geom_vline(xintercept = 0.5, colour = "grey20", linewidth = 0.5) +
    geom_vline(data = nulls, aes(xintercept = est, linetype = row), colour = "grey40", linewidth = 0.4, show.legend = FALSE) +
    scale_linetype_manual(values = c(Null = "dashed", `Null + EAU` = "dotted"), guide = "none") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.5, orientation = "y", show.legend = FALSE) +
    geom_point(aes(shape = kind), size = 2, fill = "white", stroke = 0.7) +
    { if (nrow(miss)) geom_label(data = miss, aes(x = 0.5, y = rowk, label = NOT_EST), inherit.aes = FALSE, colour = "grey35",
                                 size = 3, fill = "white", label.size = 0) } +
    { if (one) ggh4x::facet_nested(grp ~ panel, scales = "free_y", space = "free_y", switch = "y",
                                   strip = ggh4x::strip_nested(text_y = list(element_text(angle = 0, hjust = 1, face = "bold", size = 9.5))))
      else ggh4x::facet_nested(outcome + grp ~ panel, scales = "free_y", space = "free_y", switch = "y",
                               nest_line = element_line(colour = "grey60"),
                               strip = ggh4x::strip_nested(text_y = list(element_text(angle = 90, face = "bold", size = 10),
                                                                         element_text(angle = 0, hjust = 1, face = "bold", size = 9.5)),
                                                           by_layer_y = TRUE)) } +
    scale_y_discrete(labels = setNames(A$ylab, as.character(A$rowk))) +
    scale_colour_manual(values = AUC_COL_ALL, name = "PRS source", breaks = intersect(setdiff(names(AUC_COL_ALL), "Reference"), unique(A$src)),
                        limits = names(AUC_COL_ALL), drop = FALSE) +
    scale_shape_manual(values = c(`Reference model` = 18, `Null + PRS` = 16, `Null + EAU + PRS` = 21), name = "Model",
                       breaks = c("Reference model", "Null + PRS", "Null + EAU + PRS"), labels = c("Reference", "Null + PRS", "Null + EAU + PRS"),
                       limits = c("Reference model", "Null + PRS", "Null + EAU + PRS"), drop = FALSE) +
    scale_x_continuous(breaks = seq(0.3, 0.9, 0.1), minor_breaks = seq(0.3, 0.9, 0.05)) +
    labs(x = if (one) sub("\n", ": ", levels(droplevels(A$outcome))) else if (metric == "C_pwp") "C-index (95% CI)" else "AUC (95% CI)",
         y = NULL) + TH_ALL +
    theme(strip.placement = "outside", strip.background.y = element_blank(), panel.spacing.y = unit(0.15, "lines"),
          panel.grid.minor.y = element_blank(), panel.grid.minor.x = element_line(colour = "grey95"),
          legend.box = "vertical", legend.box.just = "left") +
    guides(colour = guide_legend(order = 1, nrow = 1, title.position = "left", override.aes = list(shape = 16, size = 3)),
           shape = guide_legend(order = 2, nrow = 1, title.position = "left", override.aes = list(size = 3, colour = "grey20")))
}

# ---- figure 9: Nelson-Aalen by PRS group, one row per ancestry, strata across -------------------------------------
NA_STRATA <- c("All stone formers", "EAU low risk (first stone)", "EAU high risk (first stone)")
.na9_all <- function(panels) {
  zs <- lapply(panels, function(pan) .na9_data(pan))
  d <- bind_rows(lapply(seq_along(panels), function(i) zs[[i]]$d %>% mutate(strat = as.character(strat), panel = panels[i]))) %>%
    mutate(strat = factor(strat, NA_STRATA), panel = factor(panel, panels))
  # ancestries without the EAU-stratified curves: EAU low / high as dashed references on their "All stone formers" panel
  eref <- bind_rows(lapply(seq_along(panels), function(i) if (length(zs[[i]]$strat) == 1)
    zs[[i]]$eau %>% transmute(panel = panels[i], strat = "All stone formers", group = as.character(group), time, est))) %>%
    { if (nrow(.)) mutate(., strat = factor(strat, NA_STRATA), panel = factor(panel, panels)) else . }
  miss <- tidyr::expand_grid(panel = factor(panels, panels), strat = factor(NA_STRATA, NA_STRATA)) %>%
    anti_join(d %>% distinct(panel, strat), by = c("panel", "strat"))
  lab9 <- d %>% group_by(panel, strat, group) %>% slice_max(time, n = 1) %>% ungroup() %>% mutate(txt = sprintf("%.2f", est))
  ggplot(d, aes(time, est, colour = group, fill = group)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) + geom_step(linewidth = 0.7) +
    { if (nrow(eref)) list(geom_step(data = eref, aes(time, est, linetype = group), inherit.aes = FALSE, colour = "grey20", linewidth = 0.5),
                          scale_linetype_manual(values = c(`EAU low` = "dotted", `EAU high` = "dashed"), name = "EAU alone")) } +
    { if (nrow(miss)) geom_text(data = miss, aes(x = 5, y = 0.5, label = "EAU-stratified curves:\nsection 10g not run"),
                                inherit.aes = FALSE, colour = "grey45", size = 3.2) } +
    ggrepel::geom_text_repel(data = lab9, aes(label = txt), size = 2.8, direction = "y", nudge_x = 10.3 - lab9$time, hjust = 0,
                             box.padding = 0.15, force = 2, xlim = c(10.2, NA),   # labels in one column right of 10 y
                             segment.size = 0.2, segment.colour = "grey60", min.segment.length = 0, seed = 1, show.legend = FALSE) +
    facet_grid(panel ~ strat, drop = FALSE) +
    scale_colour_manual(values = NA_COL, aesthetics = c("colour", "fill"), name = "PRS group") +
    scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 11.2)) +
    labs(x = "Years since the first stone", y = "Mean cumulative recurrences (95% CI)") + TH_ALL
}

# ---- build and save every version ----------------------------------------------------------------------------------
ALL_DIMS <- list()                                          # stem -> c(width, height) per ancestry set
for (k in names(ANC_SETS)) {
  pans <- ANC_SETS[[k]]; n <- length(pans)
  .save_one(.cao_all(pans), paste0("fig_summary_cao_layout_", k), 14, 1.2 + 2.9 * n)
  .save_one(.fig10_all(pans), paste0("fig_auc_all_models_", k), max(11, 5 + 2.6 * n), 11)
  pans <- intersect(pans, REC_PANELS); n <- length(pans)        # recurrence figures: ancestries with recurrence modelled
  .save_one(.fig10_all(pans, metric = "C_pwp", occ = FALSE), paste0("fig_recurrence_c_index_all_models_", k), max(11, 5 + 2.6 * n), 7.5)
  .save_one(.na9_all(pans), paste0("fig_recurrence_na_prs_eau_", k), 12, 1.4 + 3 * n)
  if (exists(".lh")) {                                      # 7A: outcome rows, one column per ancestry
    p7a <- .lh(pans) + facet_grid(outcome ~ factor(panel, pans)) +
      theme(strip.text = element_text(face = "bold", margin = margin(4, 4, 4, 4)), strip.background = element_rect(fill = "grey95"),
            panel.spacing = unit(0.4, "lines"), plot.margin = margin(5.5, 75, 5.5, 5.5))
    # the in-panel outcome labels and right-margin EAU labels are for the one-column figure: drop them, label inside instead
    p7a$layers <- Filter(function(l) !inherits(l$geom, c("GeomLabel", "GeomText")), p7a$layers)
    er7 <- bind_rows(
      lr %>% filter(scan, panel %in% pans, eau == "EAU low", abs(cut - 1) < 1e-9) %>% transmute(panel, outcome, ref = "EAU low risk alone", risk5),
      hr5 %>% filter(scan, panel %in% pans, eau == "EAU high", abs(cut) < 1e-9) %>% transmute(panel, outcome, ref = "EAU high risk alone", risk5)) %>%
      mutate(lab = sprintf("%s %.1f%%", ifelse(grepl("low", ref), "EAU low", "EAU high"), 100 * risk5),
             vj = ifelse(grepl("low", ref), 1.3, -0.4))
    p7a <- p7a + geom_label(data = er7, aes(x = 1, y = risk5, label = lab, colour = ref, vjust = vj), inherit.aes = FALSE,
                            hjust = 1, size = 2.8, fill = scales::alpha("white", 0.85), label.size = 0, show.legend = FALSE) + theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5))
    .save_one(p7a, paste0("fig_recurrence_riskgroups_5y_", k), 2 + 3.2 * n, 8)
  }
  if (exists(".curves_plot")) {                              # 7B: one row per ancestry, outcome x side across
    p7b <- .curves_plot(pans, show_panel = TRUE) + ggh4x::facet_nested(rows = vars(panel = factor(panel, pans)), cols = vars(outcome, side))
    .save_one(p7b, paste0("fig_recurrence_riskgroup_curves_", k), 14, 1.8 + 3.1 * n)
  }
  if (exists(".f8_plot")) {                                  # 8: one row per ancestry, split x (net benefit, difference) across
    f8d <- bind_rows(lapply(pans, function(pn) .f8_plot(NB_PAN[[pn]])$data %>% mutate(panel = pn))) %>%
      mutate(panel = factor(panel, pans))
    p8 <- .f8_plot(NB_PAN[[pans[1]]]) %+% f8d
    # the CI layer of the first panel would repeat in every row: replace it with one carrying each ancestry's CIs
    p8$layers <- Filter(function(l) !("ci_layer" %in% names(l$data)), p8$layers)
    ci8d <- bind_rows(lapply(pans, function(pn) { x <- .f8_ci(NB_PAN[[pn]]); if (is.null(x)) NULL else mutate(x, panel = pn) }))
    if (nrow(ci8d)) p8 <- p8 + .f8_ci_layer(ci8d %>% mutate(panel = factor(panel, pans)))
    p8 <- p8 +
      ggh4x::facet_nested(panel ~ col + row, scales = "free_y", independent = "y",
                          labeller = labeller(row = c(`Net benefit` = "Net benefit",
                                                      `Net benefit minus following up everyone` = "Minus following up everyone"))) +
      ggh4x::facetted_pos_scales(y = list(row == "Net benefit" ~ scale_y_continuous(),
                                          row != "Net benefit" ~ scale_y_continuous(limits = c(-0.03, 0.03), oob = scales::oob_keep))) +
      scale_x_continuous(labels = scales::percent, breaks = seq(0, 0.5, 0.1), limits = c(0, 0.5)) +
      theme(axis.text.x = element_text(size = 8))
    .save_one(p8, paste0("fig_recurrence_dca_rules_", k), 15, 1.8 + 3 * n)
  }
}
message("Written: ", paste(list.files(OUT, pattern = "_(ta_eur|all_ancestries)\\.pdf$"), collapse = ", "))
