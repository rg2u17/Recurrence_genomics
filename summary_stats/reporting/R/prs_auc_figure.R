# Discrimination of every model for one ancestry panel: occurrence AUC and recurrence 5-year td-AUC (figure 10), or
# the recurrence PWP C-index alone (figure 11: metric = "C_pwp", occ = FALSE). Returns the plot (a gtable) and its
# values. Needs R/prs_helpers.R. Sourced by fig10_auc_all_models.R and fig11_recurrence_c_index.R.
.fig10 <- function(pan = .TRANS, title = NULL, metric = "tdAUC_5y", occ = TRUE) {
.auc_rows <- function(d, est, lo, hi, models) d %>% filter(as.character(panel) == pan, model %in% models) %>%
  transmute(dataset = as.character(dataset), method = as.character(method), model, est = .data[[est]], lo = .data[[lo]], hi = .data[[hi]])
a_occ <- .auc_rows(X$occ, "AUC", "AUC_lo", "AUC_hi", c("Null", "Null + PRS"))
a_rec <- .auc_rows(X$rec, metric, paste0(metric, "_lo"), paste0(metric, "_hi"), c("Null", "Null + EAU", "Null + PRS", "Null + EAU + PRS"))
a_sp <- if (!is.null(SP_FM0) && pan %in% c(.TRANS, "EUR")) SP_FM0 %>% filter(model %in% c("Null + PRS", "Null + EAU + PRS")) %>%
  transmute(dataset = SP_DS, method = unname(SP_METH[score]), model, est = .data[[metric]], lo = .data[[paste0(metric, "_lo")]],
            hi = .data[[paste0(metric, "_hi")]])
.auc_tab <- function(d, outcome) {
  ref <- d %>% filter(model %in% c("Null", "Null + EAU")) %>% distinct(model, .keep_all = TRUE) %>%
    mutate(row = model, kind = "Reference model", src = "Reference")
  sc <- d %>% filter(!model %in% c("Null", "Null + EAU")) %>%
    mutate(row = sprintf("%s, %s: %s", dataset, method, sub("^Null \\+ ", "+ ", model)), kind = model, src = dataset)
  bind_rows(ref, sc) %>% mutate(outcome = outcome, txt = sprintf("%.3f (%.3f–%.3f)", est, lo, hi))
}
a_rec <- bind_rows(a_rec, a_sp)
REC_NAME <- if (metric == "C_pwp") "Recurrence: C-index" else "Recurrence: time-dependent AUC at 5 years"
AUC <- bind_rows(if (occ) .auc_tab(a_occ, "Occurrence: AUC"),
                 if (nrow(a_rec)) .auc_tab(a_rec, REC_NAME) %>% filter(row != "Null"))   # recurrence reference: null + EAU only
# row order: reference models first, then source x method, without EAU before with
SRC_ORD <- c("Reference", "UKB EUR", "Cao et al. 2025", "Updated MA", SP_DS); METH_ORD <- c("C+T", "LDpred2-auto", "PRS-CSx")
# within each PRS source, rows ranked by AUC, lowest at the top and highest at the bottom
AUC <- AUC %>% mutate(o1 = match(src, SRC_ORD), o0 = match(row, c("Null", "Null + EAU"))) %>%
  arrange(outcome, o1, o0, est)
AUC_COL <- c(Reference = "grey25", `UKB EUR` = "#E69F00", `Cao et al. 2025` = "#009E73", `Updated MA` = "#0072B2", setNames("#CC79A7", SP_DS))
# one x scale for both outcomes (the 0.5 lines and the value column line up); nested left strips (outcome, then PRS
# source) so the row labels are just the scoring method; recurrence = any event (every transition)
OUT_LAB <- c(`Occurrence: AUC` = "Occurrence\nAUC (95% CI)",
             `Recurrence: time-dependent AUC at 5 years` = "Recurrence (any event)\ntime-dependent AUC at 5 years (95% CI)",
             `Recurrence: C-index` = "Recurrence\nPWP gap-time Harrell's C (95% CI)")
AUC_F <- AUC %>% mutate(outcome = factor(unname(OUT_LAB[outcome]), unname(OUT_LAB)),
                        grp = factor(ifelse(src == "Reference", "Reference", src), SRC_ORD),
                        ylab = ifelse(kind == "Reference model", row, method),
                        rowk = factor(paste(outcome, row), rev(unique(paste(outcome, row)))))
NULLS <- AUC_F %>% filter(kind == "Reference model")
XT <- max(AUC_F$hi, na.rm = TRUE) + 0.008
# occurrence and recurrence drawn as two stacked blocks with a clear gap between them; identical x limits keep the
# 0.5 lines and the value column aligned
XLIM <- c(min(0.445, floor(min(AUC_F$lo, na.rm = TRUE) * 100) / 100 - 0.005), XT + 0.075)   # ancestries with CIs below 0.45
.auc_one <- function(dd) { NULLS1 <- NULLS %>% filter(outcome %in% dd$outcome); ONE_OUT <- nlevels(droplevels(dd$outcome)) == 1
ggplot(dd, aes(est, rowk, colour = src)) +
  geom_vline(xintercept = 0.5, colour = "grey20", linewidth = 0.5) +   # no discrimination
  # the reference model's line in every source panel of its outcome (explicit outcome x source rows: ggh4x needs both)
  geom_vline(data = NULLS1 %>% select(outcome, est, row) %>% inner_join(dd %>% distinct(outcome, grp), by = "outcome",
                                                                       relationship = "many-to-many"),
             aes(xintercept = est, linetype = row), colour = "grey40", linewidth = 0.4, show.legend = FALSE) +
  scale_linetype_manual(values = c(Null = "dashed", `Null + EAU` = "dotted"), guide = "none") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.5, orientation = "y", show.legend = FALSE) +
  geom_point(aes(shape = kind), size = 2.2, fill = "white", stroke = 0.7) +
  geom_text(aes(x = XT, label = txt), hjust = 0, size = 3, colour = "grey15") +
  # one outcome only (C-index figure; EAS / MID / SAS occurrence pages): no outer outcome strip, the outcome goes in the
  # x-axis title instead
  { if (ONE_OUT) ggh4x::facet_nested(grp ~ ., scales = "free_y", space = "free_y", switch = "y",
                                     strip = ggh4x::strip_nested(text_y = list(element_text(angle = 0, hjust = 1, face = "bold", size = 9.5))))
    else ggh4x::facet_nested(outcome + grp ~ ., scales = "free_y", space = "free_y", switch = "y",
                      nest_line = element_line(colour = "grey60"),
                      strip = ggh4x::strip_nested(text_y = list(element_text(angle = 90, face = "bold", size = 10),
                                                                element_text(angle = 0, hjust = 1, face = "bold", size = 9.5)),
                                                  by_layer_y = TRUE)) } +
  scale_y_discrete(labels = setNames(dd$ylab, as.character(dd$rowk))) +
  scale_colour_manual(values = AUC_COL, name = "PRS source", breaks = intersect(setdiff(names(AUC_COL), "Reference"), unique(dd$src)),
                      limits = names(AUC_COL), drop = FALSE) +
  scale_shape_manual(values = c(`Reference model` = 18, `Null + PRS` = 16, `Null + EAU + PRS` = 21), name = "Model",
                     breaks = c("Reference model", "Null + PRS", "Null + EAU + PRS"),
                     labels = c("Reference", "Null + PRS", "Null + EAU + PRS"),
                     limits = c("Reference model", "Null + PRS", "Null + EAU + PRS"), drop = FALSE) +
  scale_x_continuous(breaks = seq(0.35, 0.85, 0.05), limits = XLIM, expand = c(0, 0)) +
  labs(x = if (ONE_OUT) sub("\n", ": ", levels(droplevels(dd$outcome))) else if (metric == "C_pwp") "C-index (95% CI)" else "AUC (95% CI)",
       y = NULL) + theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.spacing.y = unit(0.15, "lines"), legend.position = "bottom",
        strip.placement = "outside", strip.background = element_blank(),
        legend.title = element_text(face = "bold"), legend.box = "vertical", legend.box.just = "left") +
  guides(colour = guide_legend(order = 1, nrow = 1, title.position = "left", override.aes = list(shape = 16, size = 3)),
         shape = guide_legend(order = 2, nrow = 1, title.position = "left", override.aes = list(size = 3, colour = "grey20"))) }
# one plot (rows and strips aligned): ggh4x takes a vector of panel gaps -- a wide gap between A and B, with a rule
n_occ <- n_distinct(AUC_F$grp[AUC_F$outcome == levels(AUC_F$outcome)[1]]); n_pan <- n_distinct(paste(AUC_F$outcome, AUC_F$grp))
GAPS <- unit(ifelse(seq_len(n_pan - 1) == n_occ, 2.2, 0.15), "lines")
p_auc0 <- .auc_one(AUC_F) + theme(legend.position = "bottom", panel.spacing.y = GAPS) +
  labs(title = title) + theme(plot.title = element_text(face = "bold"))
n_out <- nlevels(droplevels(AUC_F$outcome))
# a full-width rule in the gap between A and B (drawn on the gtable so it runs under the strips too)
# occurrence only (EAS, MID, SAS): no B block, no rule
p_auc <- if (n_out < 2) ggplotGrob(p_auc0) else local({
  g <- ggplotGrob(p_auc0); lay <- g$layout[grepl("^panel", g$layout$name), ]
  pb <- sort(unique(lay$b)); pt <- sort(unique(lay$t))
  cand <- (pb[n_occ] + 1):(pt[n_occ + 1] - 1)                     # rows between the last A panel and the first B panel
  hh <- sapply(cand, function(r) grid::convertHeight(g$heights[r], "mm", valueOnly = TRUE))
  gap_row <- cand[which.max(hh)]
  g <- gtable::gtable_add_grob(g, grid::segmentsGrob(x0 = 0.02, x1 = 0.98, y0 = 0.5, y1 = 0.5,
                                                     gp = grid::gpar(col = "grey30", lwd = 1.2)),
                               t = gap_row, b = gap_row, l = 1, r = ncol(g), name = "ab-rule", clip = "off")
  # panel letters A / B: top-left, on the line of each block's "Reference" row (its first panel)
  for (k in 1:2) {
    row <- pt[c(1, n_occ + 1)[k]]
    g <- gtable::gtable_add_grob(g, grid::textGrob(c("A", "B")[k], x = grid::unit(2, "mm"), hjust = 0,
                                                   gp = grid::gpar(fontsize = 15, fontface = "bold")),
                                 t = row, b = row, l = 1, r = 1, name = paste0("tag", k), clip = "off")
  }
  g
})
list(g = p_auc, tab = AUC, n_rows = nrow(AUC))
}
