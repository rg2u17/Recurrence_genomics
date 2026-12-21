# EAU x PRS four groups (09_prs_case_control section 10k, with the participant-bootstrap CIs of 10k2) and the accuracy
# of the de-escalation rules (10j) and follow-up policies (10k2). Builds, in DIR_FIGURES/prs/:
#   fig12_eau_prs_groups.{pdf,png}: A. 5-year risk by EAU and PRS group; B. mean cumulative recurrences; C. decision curves
#   Table_21_EAU_PRS_groups.docx: recurrence by EAU risk group and PRS (all ancestries, top 20%)
#   Table_22_followup_accuracy.docx; Supplementary_Table_23c_followup_accuracy.docx (every ancestry, both cuts)
#   Supplementary_Table_23_rule_accuracy.docx (10j, every panel); Supplementary_Table_24_EAU_PRS_groups.docx (10k, every panel and cut)
# Inputs (All of Us test set, small-cell safe) in DIR_AOU_RES: prs_splits_eauprs_{metrics,pwp,mcf,counts,pwpdca}_recurrence_aou.csv
# (10k), prs_splits_rule_accuracy_recurrence_aou.csv (10j), prs_splits_dca_rule_boot_recurrence_aou.csv (10h),
# prs_splits_lowrisk5y_recurrence_aou.csv (10d); when present, prs_splits_{riskgroups_boot,eauprs_nacurve,eauprs_pwp_boot,
# eauprs_2plus_counts,followup_accuracy_boot}_recurrence_aou.csv (10k2).
# Run from summary_stats/reporting/: Rscript fig12_eau_prs_groups.R
source("../config.R")
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(flextable); library(officer) })
RES  <- DIR_AOU_RES
FIG  <- file.path(DIR_FIGURES, "prs"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
TAB  <- FIG
rd   <- function(f) fread(file.path(RES, f))
M  <- rd("prs_splits_eauprs_metrics_recurrence_aou.csv"); HR <- rd("prs_splits_eauprs_pwp_recurrence_aou.csv")
MC <- rd("prs_splits_eauprs_mcf_recurrence_aou.csv");     NN <- rd("prs_splits_eauprs_counts_recurrence_aou.csv")
PD <- rd("prs_splits_eauprs_pwpdca_recurrence_aou.csv");  J  <- rd("prs_splits_rule_accuracy_recurrence_aou.csv")
DCR <- rd("prs_splits_dca_rule_boot_recurrence_aou.csv")   # 10h: follow up all except low PRS + EAU low (bootstrap CIs)
LR  <- rd("prs_splits_lowrisk5y_recurrence_aou.csv")       # 10d (robust CIs): panel A rows when 10k2 is absent
# 10k2: one CI method throughout (participant bootstrap). When its files are present they are used in place of 10k's
# robust-SE HRs and Nelson-Aalen values, and add the second-stone-onwards analysis.
BOOT_F <- file.path(RES, "prs_splits_riskgroups_boot_recurrence_aou.csv"); HAVE_BOOT <- file.exists(BOOT_F)
NAC_F  <- file.path(RES, "prs_splits_eauprs_nacurve_recurrence_aou.csv");   FULL_B <- file.exists(NAC_F)
HRB_F  <- file.path(RES, "prs_splits_eauprs_pwp_boot_recurrence_aou.csv")
CUTMAP <- list(`top 20%` = c(top = "0.2", low = "0.8"), `top 5%` = c(top = "0.05", low = "0.95"))
if (HAVE_BOOT) {
  RB <- fread(BOOT_F)
  rb2m <- function(an) {
    x <- RB[analysis == an]
    out <- list(x[kind == "risk5" & side == "-", .(panel, type = "risk5", analysis, method = "KM", cut = "-", classifier = group, metric = "risk5", estimate, lo, hi)])
    for (ck in names(CUTMAP)) { cm <- CUTMAP[[ck]]
      out[[length(out) + 1]] <- x[kind == "risk5" & group %in% c(paste("Top", cm[["top"]]), paste("Bottom", cm[["low"]])) & eau %in% c("low", "high"),
        .(panel, type = "risk5", analysis, method = "KM", cut = ck, classifier = sprintf("EAU %s, PRS %s", eau, fifelse(startsWith(group, "Top"), "high", "low")),
          metric = "risk5", estimate, lo, hi)]
      dm <- setNames(c("PRS high minus low, within EAU low risk", "PRS high minus low, within EAU high risk", "EAU low/PRS high minus EAU high/PRS low",
                       "EAU low/PRS high minus all EAU high risk", "EAU high/PRS high minus EAU low/PRS low"),
                     c(sprintf("PRS top %s minus lower %s, within EAU low risk", cm[["top"]], cm[["low"]]), sprintf("PRS top %s minus lower %s, within EAU high risk", cm[["top"]], cm[["low"]]),
                       sprintf("EAU low + top %s minus EAU high + lower %s", cm[["top"]], cm[["low"]]), sprintf("EAU low + top %s minus all EAU high risk", cm[["top"]]),
                       sprintf("EAU high + top %s minus EAU low + lower %s", cm[["top"]], cm[["low"]])))
      out[[length(out) + 1]] <- x[kind == "risk_difference" & group %in% names(dm),
        .(panel, type = "risk5", analysis, method = "KM", cut = ck, classifier = dm[group], metric = "risk_difference", estimate, lo, hi)] }
    rbindlist(out)
  }
  M <- rbind(M, rb2m("Second stone onwards"), fill = TRUE)
  NN <- rbind(NN, rd("prs_splits_eauprs_2plus_counts_recurrence_aou.csv"), fill = TRUE)
}
if (file.exists(HRB_F)) HR <- fread(HRB_F)[, p := NA_real_]
if (FULL_B) MC <- fread(NAC_F)[split %in% c("EAU", "EAU x PRS top 20%", "EAU x PRS top 5%") & round(years, 2) %in% c(1, 2, 5, 10)][
  , .(panel, cut = fifelse(split == "EAU", "-", sub("EAU x PRS ", "", split)), group, years = round(years), mcf, mcf_lo, mcf_hi)]
HAVE_2P <- HAVE_BOOT

PANELS <- c("All ancestries", "EUR", "AMR", "AFR"); PANEL_LAB <- c(`All ancestries` = "Trans-ancestry", EUR = "EUR", AMR = "AMR", AFR = "AFR")
GRP <- c("EAU low, PRS low", "EAU low, PRS high", "EAU high, PRS low", "EAU high, PRS high")
GRP_LAB <- setNames(c("EAU low risk, PRS low", "EAU low risk, PRS high", "EAU high risk, PRS low", "EAU high risk, PRS high"), GRP)
GRP_COL <- setNames(c("#009E73", "#CC79A7", "#0072B2", "#D55E00"), GRP_LAB)
REF_COL <- c(`EAU low risk` = "grey55", `EAU high risk` = "grey20")
AN <- c(`Per event: 1 to 2` = "First to second stone", `Per event: 2 to 3` = "Second to third stone",
        `Per event: 3 to 4` = "Third to fourth stone", `Per event: 4 to 5` = "Fourth to fifth stone",
        `Second stone onwards` = "Second stone onwards", `Any event` = "Any event")
if (!HAVE_2P) AN <- AN[names(AN) != "Second stone onwards"]
fmt <- function(e, l, h, s = 1, d = 1) {   # "to" instead of an en dash when a limit is negative
  sep <- ifelse(!is.na(l) & (l < 0 | h < 0), " to ", "–")
  ifelse(is.na(e), "–", ifelse(is.na(l), sprintf(paste0("%.", d, "f"), s * e),
         sprintf(paste0("%.", d, "f (%.", d, "f%s%.", d, "f)"), s * e, s * l, sep, s * h)))
}
fn  <- function(x) ifelse(is.na(x), "–", formatC(x, format = "d", big.mark = ","))
fp  <- function(p) ifelse(is.na(p), "–", ifelse(p < 0.001, formatC(p, format = "e", digits = 0), formatC(p, format = "f", digits = 3)))
THEME <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
                                          strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"),
                                          plot.tag = element_text(face = "bold"))

# ---- Figure -------------------------------------------------------------------------------------------------
# A. 5-year recurrence risk, all ancestries. Rows = core EAU low / high risk (at the start of each interval); columns =
#    first to second stone, second stone onwards (>= 2 stones) and any event. Within each panel: EAU alone (square), then
#    PRS groups beneath (EAU low: bottom 5%, bottom 20%, lower 80%, top 20%; EAU high: lower 80%, top 20%). Background
#    green below the 20% guideline threshold and red above it; EAU alone black, low PRS orange, high PRS blue.
#    Reference lines: the EAU group alone (dashed) and 20% (dotted). All CIs from the participant bootstrap (10k2); without
#    the 10k2 files the panel is built from 10k (bootstrap) and 10d (robust CIs; no second-stone-onwards bottom rows).
ROWS_A <- c("EAU alone", "PRS bottom 5%", "PRS bottom 20%", "PRS lower 80%", "PRS top 20%")
COLS_A <- c("First to second stone", "Second stone onwards", "Any event")
if (HAVE_BOOT) {
  PA <- RB[panel == "All ancestries" & kind == "risk5" & eau %in% c("low", "high") &
             (side == "-" | group %in% c("Bottom 0.05", "Bottom 0.2", "Bottom 0.8", "Top 0.2"))]
  PA <- PA[!(eau == "high" & group %in% c("Bottom 0.05", "Bottom 0.2"))]
  PA[, `:=`(col = fifelse(analysis == "First stone", "First to second stone", analysis),
            row = c(`EAU low risk` = "EAU alone", `EAU high risk` = "EAU alone", `Bottom 0.05` = "PRS bottom 5%", `Bottom 0.2` = "PRS bottom 20%",
                    `Bottom 0.8` = "PRS lower 80%", `Top 0.2` = "PRS top 20%")[group],
            eaug = fifelse(eau == "low", "EAU low risk", "EAU high risk"))]
  PA <- PA[, .(col, eaug, row, estimate, lo, hi)]
} else {
  a <- M[panel == "All ancestries" & type == "risk5" & metric == "risk5" & analysis %in% c("Per event: 1 to 2", "Per event: 2 to 3", "Any event") &
           classifier %in% c(GRP, "EAU low risk", "EAU high risk") & cut %in% c("-", "top 20%")]
  a[, `:=`(col = c(`Per event: 1 to 2` = "First to second stone", `Per event: 2 to 3` = "Second stone onwards", `Any event` = "Any event")[analysis],
           eaug = fifelse(grepl("^EAU low", classifier), "EAU low risk", "EAU high risk"),
           row = fifelse(classifier %in% c("EAU low risk", "EAU high risk"), "EAU alone", fifelse(grepl("PRS high", classifier), "PRS top 20%", "PRS lower 80%")))]
  b <- LR[panel == "All ancestries" & eau == "EAU low" & group %in% c("Below 5%", "Below 20%") & is.finite(risk5)]
  b <- b[, .(col = fifelse(outcome == "Any event", "Any event", "First to second stone"), eaug = "EAU low risk",
             row = fifelse(group == "Below 5%", "PRS bottom 5%", "PRS bottom 20%"), estimate = risk5, lo = risk5_lo, hi = risk5_hi)]
  PA <- rbind(a[, .(col, eaug, row, estimate, lo, hi)], b)
  COLS_A[2] <- "Second stone onwards"   # without 10k2: filled with second to third stone (10k)
}
PA[, `:=`(col = factor(col, COLS_A), eaug = factor(eaug, c("EAU low risk", "EAU high risk")), row = factor(row, rev(ROWS_A)))]
PA[, kind := factor(fifelse(row == "EAU alone", "EAU risk group alone", fifelse(row == "PRS top 20%", "High PRS", "Low PRS")),
                     c("EAU risk group alone", "Low PRS", "High PRS"))]
refA <- PA[row == "EAU alone"]
# background: green below the 20% guideline threshold, red at or above it
BG <- data.table(xmin = c(-Inf, 20), xmax = c(20, Inf), zone = c("Below 20% (low risk)", "20% or above"))
pA <- ggplot(PA, aes(estimate * 100, row)) +
  geom_rect(data = BG, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = zone), inherit.aes = FALSE, alpha = 0.18) +
  geom_vline(xintercept = 20, linetype = "dotted", colour = "grey20", linewidth = 0.5) +
  geom_vline(data = refA, aes(xintercept = estimate * 100), linetype = "dashed", colour = "black", linewidth = 0.45) +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100, colour = kind), width = 0.25, linewidth = 0.7, orientation = "y") +
  geom_point(aes(colour = kind, shape = kind), size = 2.8) +
  geom_text(aes(x = 93, label = fmt(estimate, lo, hi, 100)), hjust = 1, size = 3, colour = "grey15") +
  facet_grid(eaug ~ col, switch = "y", scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(`Below 20% (low risk)` = "#1A9850", `20% or above` = "#D73027"), name = "5-year risk",
                    breaks = c("Below 20% (low risk)", "20% or above")) +
  scale_colour_manual(values = c(`EAU risk group alone` = "black", `Low PRS` = "#E69F00", `High PRS` = "#0072B2"), name = NULL) +
  scale_shape_manual(values = c(`EAU risk group alone` = 15, `Low PRS` = 16, `High PRS` = 16), name = NULL) +
  scale_y_discrete(expand = expansion(add = 0.6)) +
  scale_x_continuous(limits = c(5, 94), breaks = seq(10, 70, 10), expand = c(0, 0)) +
  labs(x = "5-year recurrence risk, % (95% CI); dashed line = EAU risk group alone, dotted = 20% threshold", y = NULL, tag = "A") + THEME +
  theme(strip.placement = "outside", legend.position = "bottom", panel.grid.major.y = element_blank()) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 1),
         fill = "none")   # green/red zones explained in the figure legend

# B. mean cumulative recurrences from the first stone, by group at the first stone. Full Nelson-Aalen curves (10k2,
#    0.05-year grid) when available; otherwise the 1, 2, 5 and 10-year values from 10k joined by lines.
B <- if (FULL_B) fread(NAC_F)[split %in% c("EAU", "EAU x PRS top 20%")][, cut := fifelse(split == "EAU", "-", "top 20%")] else
  rd("prs_splits_eauprs_mcf_recurrence_aou.csv")
B <- B[panel == "All ancestries" & ((cut == "top 20%" & group %in% GRP) | (cut == "-" & group %in% c("EAU low risk", "EAU high risk")))]
B[, lab := fifelse(group %in% GRP, GRP_LAB[group], group)]
if (!FULL_B) B <- rbind(B[, .(lab, years, mcf, mcf_lo, mcf_hi)],
                        data.table(lab = unique(B$lab), years = 0, mcf = 0, mcf_lo = 0, mcf_hi = 0))[order(lab, years)]
LV <- c("EAU low risk", GRP_LAB[1:2], "EAU high risk", GRP_LAB[3:4])
B[, lab := factor(lab, LV)]; Bg <- B[lab %in% GRP_LAB]; Br <- B[!lab %in% GRP_LAB]
lb <- Bg[, .SD[which.max(years)], by = lab][, txt := sprintf("%.2f", mcf)]
pB <- ggplot(Bg, aes(years, mcf, colour = lab)) +
  { if (FULL_B) geom_ribbon(aes(ymin = mcf_lo, ymax = mcf_hi, fill = lab), alpha = 0.10, colour = NA) } +
  { if (FULL_B) geom_step(data = Br, aes(linetype = lab), colour = "grey45", linewidth = 0.5) else
      geom_line(data = Br, aes(linetype = lab), colour = "grey45", linewidth = 0.5) } +
  { if (FULL_B) geom_step(linewidth = 0.8) else list(geom_line(linewidth = 0.8), geom_point(size = 1.8),
      geom_errorbar(data = Bg[years > 0], aes(ymin = mcf_lo, ymax = mcf_hi), width = 0.25, linewidth = 0.5,
                    position = position_dodge(width = 0.6))) } +
  ggrepel::geom_text_repel(data = lb, aes(label = txt), nudge_x = 10.4 - lb$years, direction = "y", hjust = 0, size = 3,
                           xlim = c(10.2, NA), segment.size = 0.2, segment.colour = "grey60", min.segment.length = 0,
                           seed = 1, show.legend = FALSE) +
  scale_colour_manual(values = GRP_COL, aesthetics = c("colour", "fill"), name = NULL) +
  scale_linetype_manual(values = c(`EAU low risk` = "dotted", `EAU high risk` = "dashed"), name = NULL) +
  scale_x_continuous(breaks = if (FULL_B) seq(0, 10, 2) else c(0, 1, 2, 5, 10), limits = c(0, 11.5)) +
  labs(x = "Years since the first stone", y = "Mean cumulative recurrences (95% CI)", tag = "B") + THEME +
  theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

# C. decision curves, any event (net benefit; and difference from following up everyone, with bootstrap CIs)
RULE_COL <- c(`Follow up everyone` = "grey55", `Follow up EAU high risk only` = "grey20",
              `Follow up all except EAU low risk + PRS bottom 5%` = "#0072B2",
              `Follow up EAU high risk or PRS high` = "#009E73", `Follow up EAU high risk and PRS high only` = "#D55E00")
RL <- c(`Treat all` = "Follow up everyone", `Follow up EAU high risk only` = "Follow up EAU high risk only",
        `Follow up EAU high or PRS high` = "Follow up EAU high risk or PRS high",
        `Follow up EAU high and PRS high only` = "Follow up EAU high risk and PRS high only")
C <- M[panel == "All ancestries" & type == "dca" & analysis == "Any event" & cut %in% c("-", "top 20%")][, rule := RL[classifier]]
de <- DCR[panel == "All ancestries" & rule == "Follow up all except low-risk PRS + EAU low (bottom 5%)"]   # 10h, any event
C <- rbind(C[, .(rule, metric, threshold, estimate, lo, hi)],
           de[, .(rule = "Follow up all except EAU low risk + PRS bottom 5%", metric = "nb", threshold, estimate = nb_rule, lo = NA_real_, hi = NA_real_)],
           de[, .(rule = "Follow up all except EAU low risk + PRS bottom 5%", metric = "delta_vs_treat_all", threshold, estimate = delta, lo = delta_lo, hi = delta_hi)])
C[, rule := factor(rule, names(RULE_COL))]
C1 <- C[metric == "nb"]; C2 <- C[metric == "delta_vs_treat_all"]
V20 <- geom_vline(xintercept = 0.2, linetype = "dotted", colour = "grey20", linewidth = 0.6)
pC1 <- ggplot(C1, aes(threshold, estimate, colour = rule, linetype = rule == "Follow up everyone")) +
  geom_hline(yintercept = 0, colour = "grey80") + V20 + geom_line(linewidth = 0.8) +
  annotate("text", x = 0.205, y = Inf, label = "20% threshold", hjust = 0, vjust = 1.5, size = 3, colour = "grey30") +
  scale_colour_manual(values = RULE_COL, name = "Follow up:", labels = function(x) { y <- sub("^Follow up ", "", x); paste0(toupper(substr(y, 1, 1)), substring(y, 2)) }) +
  scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "dashed"), guide = "none") +
  scale_x_continuous(labels = scales::percent, breaks = seq(0.1, 0.5, 0.1), limits = c(0.05, 0.5)) +
  coord_cartesian(ylim = c(-0.02, NA)) + labs(x = NULL, y = "Net benefit", tag = "C") + THEME +
  theme(legend.position = "bottom", axis.text.x = element_blank()) + guides(colour = guide_legend(ncol = 2, title.position = "top"))
pC2 <- ggplot(C2, aes(threshold, estimate, colour = rule, fill = rule)) +
  geom_hline(yintercept = 0, colour = "grey55", linetype = "dashed") + V20 +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.8) +
  scale_colour_manual(values = RULE_COL, aesthetics = c("colour", "fill"), guide = "none") +
  scale_x_continuous(labels = scales::percent, breaks = seq(0.1, 0.5, 0.1), limits = c(0.05, 0.5)) +
  labs(x = "Threshold 5-year recurrence risk", y = "Difference from\nfollowing up everyone") + THEME
pC <- pC1 / pC2 + plot_layout(heights = c(1.4, 1), guides = "collect") & theme(legend.position = "bottom")

fig <- pA / (pB | pC) + plot_layout(heights = c(1, 1.5))
ggsave(file.path(FIG, "fig12_eau_prs_groups.pdf"), fig, width = 13, height = 11, device = grDevices::pdf)
ggsave(file.path(FIG, "fig12_eau_prs_groups.png"), fig, width = 13, height = 11, dpi = 300, device = ragg::agg_png)

# ---- table helpers (Calibri, grey borders, blue header, grey sections) ----------------------------------------------------
.ft <- function(d, sec = NULL, widths = NULL, title = NULL, foot = NULL) {
  ft <- flextable(d, col_keys = setdiff(names(d), sec))
  if (!is.null(sec)) {
    gd <- as_grouped_data(as.data.frame(d), groups = sec); ix <- which(!is.na(gd[[sec]]))
    ft <- as_flextable(gd, hide_grouplabel = TRUE) |> bold(i = ix, bold = TRUE) |> bg(i = ix, bg = "#F2F2F2")
  }
  ft <- ft |> font(fontname = "Calibri", part = "all") |> fontsize(size = 8.5, part = "all") |>
    bold(part = "header") |> bg(bg = "#D9E2F3", part = "header") |>
    border_inner(fp_border(color = "#999999", width = 0.5)) |> border_outer(fp_border(color = "#999999", width = 0.5)) |>
    align(j = -1, align = "center", part = "all") |> valign(valign = "center", part = "all") |> padding(padding = 2, part = "all")
  ft <- align(ft, j = 1, align = "left", part = "all")
  if (!is.null(widths)) ft <- width(ft, width = widths) else ft <- set_table_properties(ft, layout = "autofit", width = 1)
  if (!is.null(title)) ft <- set_caption(ft, caption = title)
  if (!is.null(foot)) ft <- add_footer_lines(ft, foot) |> fontsize(size = 8, part = "footer") |> italic(part = "footer")
  ft
}
.doc <- function(fts, file) {
  doc <- read_docx()
  for (k in seq_along(fts)) {
    doc <- body_add_fpar(doc, fpar(ftext(names(fts)[k], fp_text(font.family = "Calibri", font.size = 11, bold = TRUE)))) |>
      body_add_flextable(fts[[k]]) |> body_add_par("")
    if (k < length(fts)) doc <- body_add_break(doc)
  }
  doc <- body_end_section_landscape(doc)
  print(doc, target = file)
}

# ---- Table 21 (main): trans-ancestry, top 20% ---------------------------------------------------------------
.t21 <- function(pn = "All ancestries", ck = "top 20%") {
  rows <- c("Everyone", "EAU low risk", GRP[1:2], "EAU high risk", GRP[3:4])
  n1 <- NN[panel == pn & analysis == "Index stone (people, all their intervals)" & ((cut == ck & group %in% GRP) | (cut == "-" & !group %in% GRP))]
  na <- NN[panel == pn & analysis == "Any event" & ((cut == ck & group %in% GRP) | (cut == "-" & !group %in% GRP))]
  rk <- M[panel == pn & type == "risk5" & metric == "risk5" & ((cut == ck & classifier %in% GRP) | (cut == "-" & !classifier %in% GRP))]
  hr <- HR[panel == pn & cut == ck]
  hrv <- c(`EAU low, PRS high` = "EAU low/PRS high vs EAU low/PRS low (PRS within EAU low)",
           `EAU high, PRS low` = "EAU high/PRS low vs EAU low/PRS low", `EAU high, PRS high` = "EAU high/PRS high vs EAU low/PRS low")
  mc <- MC[panel == pn & years == 10 & ((cut == ck & group %in% GRP) | (cut == "-" & !group %in% GRP))]
  rbindlist(lapply(rows, function(g) {
    a <- n1[group == g]; b <- na[group == g]
    r1 <- rk[classifier == g & analysis == "Per event: 1 to 2"]; ra <- rk[classifier == g & analysis == "Any event"]
    h <- if (g == "EAU low, PRS low") "1 (reference)" else if (g %in% names(hrv)) hr[comparison == hrv[[g]], fmt(hr, lo, hi, 1, 2)] else
      if (g == "EAU high risk") HR[panel == pn & cut == "-", fmt(hr, lo, hi, 1, 2)] else if (g == "EAU low risk") "1 (reference)" else "–"
    m <- mc[group == g]
    data.table(Group = if (g %in% GRP) paste0("    ", GRP_LAB[[g]]) else g,
               `Stone formers at first stone, n (%)` = if (nrow(a)) sprintf("%s (%.1f)", fn(a$participants), 100 * a$participants / n1[group == "Everyone", participants]) else "–",
               `Intervals, n (%)` = if (nrow(b)) sprintf("%s (%.1f)", fn(b$intervals), 100 * b$pct_intervals) else "–",
               `5-year risk from first stone, % (95% CI)` = if (nrow(r1)) fmt(r1$estimate, r1$lo, r1$hi, 100) else "–",
               `5-year risk from second stone onwards, % (95% CI)` = { r2 <- rk[classifier == g & analysis == "Second stone onwards"]
                 if (nrow(r2)) fmt(r2$estimate, r2$lo, r2$hi, 100) else "–" },
               `5-year risk, any event, % (95% CI)` = if (nrow(ra)) fmt(ra$estimate, ra$lo, ra$hi, 100) else "–",
               `PWP HR (95% CI)` = h,
               `Mean recurrences by 10 years (95% CI)` = if (nrow(m)) fmt(m$mcf, m$mcf_lo, m$mcf_hi, 1, 2) else "–")
  }))
}
t21 <- .t21()
if (!HAVE_2P) t21[, `5-year risk from second stone onwards, % (95% CI)` := NULL]
ft21 <- .ft(t21, widths = if (HAVE_2P) c(1.8, 1.25, 1.1, 1.3, 1.3, 1.3, 1.2, 1.3) else c(2.0, 1.4, 1.2, 1.5, 1.5, 1.3, 1.5),
  foot = paste("All of Us test set, all ancestries. PRS high = Updated MA LDpred2-auto score in the top 20% of the participant's ancestry.",
               "EAU risk at the start of each interval (first stone for stone formers, 10-year recurrences and the first-stone risk).",
               "PWP gap-time HRs stratified by event number: the four groups against EAU low risk/PRS low; EAU high against EAU low risk in a separate model.",
               "Risks are 1 − Kaplan–Meier; recurrences by 10 years are Nelson–Aalen. All 95% CIs (including the HRs) from 1,000 participant bootstrap replicates."))
.doc(list(`Table 21. Recurrence by EAU risk group and polygenic risk score` = ft21), file.path(TAB, "Table_21_EAU_PRS_groups.docx"))

# ---- Supplementary Table 23: rule accuracy (10j) ------------------------------------------------------------
RULE_ORD <- c("EAU low risk alone", "Bottom 5% of PRS alone", "Bottom 20% of PRS alone", "Bottom 5% of PRS + EAU low risk", "Bottom 20% of PRS + EAU low risk")
J[, panel := factor(panel, PANELS)][, outcome := factor(outcome, c("First recurrence", "Any event"))][, rule := factor(rule, RULE_ORD)]
pc <- function(m) J[is.na(vs) & metric == m]
t23 <- J[is.na(vs)][, .(
  `Discharged per 1,000` = fmt(estimate[metric == "deesc_per_1000"], lo[metric == "deesc_per_1000"], hi[metric == "deesc_per_1000"], 1, 0),
  `Recurrences missed per 1,000` = fmt(estimate[metric == "missed_per_1000"], lo[metric == "missed_per_1000"], hi[metric == "missed_per_1000"], 1, 0),
  `Sensitivity, %` = fmt(estimate[metric == "sens"], lo[metric == "sens"], hi[metric == "sens"], 100),
  `Specificity, %` = fmt(estimate[metric == "spec"], lo[metric == "spec"], hi[metric == "spec"], 100),
  `NPV, % (IPCW)` = fmt(estimate[metric == "npv"], lo[metric == "npv"], hi[metric == "npv"], 100),
  `NPV, % (1 − KM)` = sprintf("%.1f", 100 * npv_km[1]),
  `PPV, %` = fmt(estimate[metric == "ppv"], lo[metric == "ppv"], hi[metric == "ppv"], 100),
  `LR−` = fmt(estimate[metric == "lr_neg"], lo[metric == "lr_neg"], hi[metric == "lr_neg"], 1, 2),
  `C (two-level rule)` = fmt(estimate[metric == "c_binary"], lo[metric == "c_binary"], hi[metric == "c_binary"], 1, 3)),
  by = .(panel, outcome, rule)][order(panel, outcome, rule)]
t23[, Section := paste0(PANEL_LAB[as.character(panel)], ": ", outcome)]
t23 <- t23[, c("Section", "rule", setdiff(names(t23), c("Section", "rule", "panel", "outcome"))), with = FALSE]; setnames(t23, "rule", "Discharge (de-escalation) rule")
t23d <- J[!is.na(vs)][, .(
  `Δ Discharged per 1,000` = fmt(estimate[metric == "diff_deesc_per_1000"], lo[metric == "diff_deesc_per_1000"], hi[metric == "diff_deesc_per_1000"], 1, 0),
  `Δ Missed per 1,000` = fmt(estimate[metric == "diff_missed_per_1000"], lo[metric == "diff_missed_per_1000"], hi[metric == "diff_missed_per_1000"], 1, 0),
  `Δ Sensitivity, points` = fmt(estimate[metric == "diff_sens"], lo[metric == "diff_sens"], hi[metric == "diff_sens"], 100),
  `Δ Specificity, points` = fmt(estimate[metric == "diff_spec"], lo[metric == "diff_spec"], hi[metric == "diff_spec"], 100),
  `Δ NPV, points` = fmt(estimate[metric == "diff_npv"], lo[metric == "diff_npv"], hi[metric == "diff_npv"], 100),
  `Δ C` = fmt(estimate[metric == "diff_c_binary"], lo[metric == "diff_c_binary"], hi[metric == "diff_c_binary"], 1, 3)),
  by = .(panel, outcome, rule)][order(panel, outcome, rule)]
t23d[, Section := paste0(PANEL_LAB[as.character(panel)], ": ", outcome)]
t23d <- t23d[, c("Section", "rule", setdiff(names(t23d), c("Section", "rule", "panel", "outcome"))), with = FALSE]; setnames(t23d, "rule", "Combined rule, minus EAU low risk alone")
F23 <- paste("All of Us test set. Each rule discharges (does not follow up) the stone formers it names; everyone else is followed up. Outcome: a further stone within 5 years,",
             "from the first stone (one row per person) or from any stone (every interval). Sensitivity = share of 5-year recurrences still followed up; specificity = share of",
             "stone formers without a 5-year recurrence who are discharged. Inverse-probability-of-censoring weighted; 95% CIs from 1,000 participant bootstrap replicates;",
             "differences are paired. Rules with fewer than 20 discharged or followed-up stone formers, recurrences or non-recurrences in either group are not shown.")
.doc(list(`Supplementary Table 23a. Accuracy of the discharge rules for recurrence within 5 years` = .ft(t23, sec = "Section", foot = F23),
          `Supplementary Table 23b. Combined rules against EAU low risk alone` = .ft(t23d, sec = "Section", foot = F23)),
     file.path(TAB, "Supplementary_Table_23_rule_accuracy.docx"))

# ---- Table 22 (main): prognostic accuracy of the follow-up policies in panel C of the figure ---------------------------
# From 10k2 part 5 (bootstrap, three analyses) when present; otherwise from 10j (EAU and the discharge rules) and 10k
# (EAU high or / and PRS high), first stone and any event only.
ACC_F <- file.path(RES, "prs_splits_followup_accuracy_boot_recurrence_aou.csv"); HAVE_ACC <- file.exists(ACC_F)
POL_ORD <- c("Follow up EAU high risk only", "Follow up EAU high risk or PRS top 20%", "Follow up EAU high risk and PRS top 20% only",
             "Follow up all except EAU low + PRS bottom 5%", "Follow up all except EAU low + PRS bottom 20%",
             "Follow up EAU high risk or PRS top 5%", "Follow up EAU high risk and PRS top 5% only")
if (HAVE_ACC) {
  AC <- fread(ACC_F)
} else {
  j1 <- J[is.na(vs) & rule %in% c("EAU low risk alone", "Bottom 5% of PRS + EAU low risk", "Bottom 20% of PRS + EAU low risk")]
  j1[, `:=`(analysis = fifelse(outcome == "First recurrence", "First stone", "Any event"),
            policy = c(`EAU low risk alone` = POL_ORD[1], `Bottom 5% of PRS + EAU low risk` = POL_ORD[4], `Bottom 20% of PRS + EAU low risk` = POL_ORD[5])[as.character(rule)])]
  j1 <- j1[metric %in% c("sens", "spec", "ppv", "npv", "c_binary", "deesc_per_1000", "missed_per_1000")]
  j1[metric == "deesc_per_1000", `:=`(metric = "followed_per_1000", estimate = 1000 - estimate, lo = 1000 - hi, hi = 1000 - lo)]
  j1[metric == "c_binary", metric := "auc"]
  j2 <- J[!is.na(vs) & metric %in% c("diff_sens", "diff_spec", "diff_deesc_per_1000", "diff_missed_per_1000")]
  j2[, `:=`(analysis = fifelse(outcome == "First recurrence", "First stone", "Any event"),
            policy = c(`Bottom 5% of PRS + EAU low risk` = POL_ORD[4], `Bottom 20% of PRS + EAU low risk` = POL_ORD[5])[as.character(rule)])]
  j2[metric == "diff_deesc_per_1000", `:=`(metric = "diff_followed_per_1000", estimate = -estimate, lo = -hi, hi = -lo)]
  k1 <- M[panel %in% PANELS & type == "accuracy" & method == "IPCW" & analysis %in% c("Per event: 1 to 2", "Any event") & cut %in% c("-", "top 20%") &
            classifier %in% c("EAU high or PRS high", "EAU high and PRS high", "EAU high or PRS high minus EAU high risk", "EAU high and PRS high minus EAU high risk")]
  k1[, `:=`(analysis = fifelse(analysis == "Any event", "Any event", "First stone"),
            policy = fifelse(grepl("or PRS", classifier), POL_ORD[2], POL_ORD[3]))]
  AC <- rbind(j1[, .(panel = as.character(panel), analysis, policy, metric, estimate, lo, hi)], j2[, .(panel = as.character(panel), analysis, policy, metric, estimate, lo, hi)],
              k1[, .(panel, analysis, policy, metric, estimate, lo, hi)])
}
.acc_tab <- function(pn, pols) {
  z <- AC[panel == pn & policy %in% pols]
  if (!nrow(z)) return(NULL)
  z[, txt := fifelse(grepl("per_1000", metric), fmt(estimate, lo, hi, 1, 0), fifelse(metric == "auc", fmt(estimate, lo, hi, 1, 3), fmt(estimate, lo, hi, 100)))]
  w <- dcast(z, analysis + policy ~ metric, value.var = "txt")
  COLS <- c(followed_per_1000 = "Followed up per 1,000", missed_per_1000 = "Recurrences missed per 1,000", sens = "Sensitivity, %", spec = "Specificity, %",
            ppv = "PPV, %", npv = "NPV, %", auc = "AUC", diff_sens = "Δ Sensitivity, points", diff_spec = "Δ Specificity, points", diff_nri = "NRI, %",
            nri = "NRI, %", diff_followed_per_1000 = "Δ Followed up per 1,000", diff_missed_per_1000 = "Δ Missed per 1,000")
  for (k in setdiff(c("followed_per_1000", "missed_per_1000", "sens", "spec", "ppv", "npv", "auc", "diff_sens", "diff_spec", "diff_nri", "diff_followed_per_1000", "diff_missed_per_1000"), names(w))) w[[k]] <- "–"
  if ("nri" %in% names(w)) w[, diff_nri := fifelse(diff_nri == "–" & !is.na(nri), nri, diff_nri)]
  w <- w[, c("analysis", "policy", "followed_per_1000", "missed_per_1000", "sens", "spec", "ppv", "npv", "auc",
             "diff_sens", "diff_spec", "diff_nri", "diff_followed_per_1000", "diff_missed_per_1000"), with = FALSE]
  for (k in names(w)) w[[k]][is.na(w[[k]])] <- "–"
  w[policy == POL_ORD[1], c("diff_sens", "diff_spec", "diff_nri", "diff_followed_per_1000", "diff_missed_per_1000") := "reference"]
  w <- w[order(match(analysis, c("First stone", "Second stone onwards", "Any event")), match(policy, POL_ORD))]
  w[, `:=`(Section = sprintf("%s: %s", PANEL_LAB[[pn]], analysis), policy = sub("^all", "All", sub("^Follow up ", "", policy)))][, analysis := NULL]
  setnames(w, c("policy", names(COLS)[match(names(w)[2:13], names(COLS))]), c("Follow up", unname(COLS[names(w)[2:13]])))
  w[, c("Section", setdiff(names(w), "Section")), with = FALSE]
}
F22 <- paste("All of Us test set. Outcome: a further stone within 5 years from the first stone, from each stone after the second (stone formers with two or more stones),",
             "or from any stone. Sensitivity = share of 5-year recurrences followed up; specificity = share of stone formers without a 5-year recurrence who are not followed up;",
             "PPV = 5-year risk among those followed up; NPV = 1 − 5-year risk among those not followed up; AUC of the two-level rule = (sensitivity + specificity)/2.",
             "Inverse-probability-of-censoring weighted. Δ and NRI (= Δ sensitivity + Δ specificity) against following up EAU high risk only, paired.",
             "PRS = Updated MA LDpred2-auto, percentiles within ancestry. 95% CIs from 1,000 participant bootstrap replicates. – = not estimable (fewer than 20 in a group).",
             if (!HAVE_ACC) "INTERIM: second stone onwards and some per-1,000 values follow when 09_prs_case_control 10k2 is back." else "")
t22 <- .acc_tab("All ancestries", POL_ORD[1:5])
.doc(list(`Table 22. Prognostic accuracy of follow-up policies combining the EAU risk stratification and the PRS` = .ft(t22, sec = "Section", foot = F22)),
     file.path(TAB, "Table_22_followup_accuracy.docx"))
if (HAVE_ACC) {   # full version, every ancestry and both PRS cuts, as Supplementary Table 23c
  t23c <- rbindlist(lapply(PANELS, function(pn) .acc_tab(pn, POL_ORD)))
  .doc(list(`Supplementary Table 23c. Prognostic accuracy of the follow-up policies, by ancestry` = .ft(t23c, sec = "Section", foot = F22)),
       file.path(TAB, "Supplementary_Table_23c_followup_accuracy.docx"))
}

# ---- Supplementary Table 24: EAU x PRS four groups (10k), every panel and cut ----------------------------------
CUTS <- c("top 20%", "top 5%")
# 24a: n and 5-year risk per event and any event
t24a <- rbindlist(lapply(PANELS, function(pn) rbindlist(lapply(CUTS, function(ck) {
  rows <- c("Everyone", "EAU low risk", GRP[1:2], "EAU high risk", GRP[3:4])
  rbindlist(lapply(rows, function(g) {
    v <- lapply(names(AN), function(a) {
      n <- NN[panel == pn & analysis == a & group == g & cut == (if (g %in% GRP) ck else "-")]
      r <- M[panel == pn & type == "risk5" & metric == "risk5" & analysis == a & classifier == g & cut == (if (g %in% GRP) ck else "-")]
      nn <- if (a %in% c("Any event", "Second stone onwards")) n$intervals else n$participants
      if (!nrow(n) || is.na(nn)) "–" else paste0(fn(nn), "; ", if (nrow(r)) fmt(r$estimate, r$lo, r$hi, 100) else "–")
    })
    do.call(data.table, c(list(Section = sprintf("%s, PRS high = %s", PANEL_LAB[[pn]], ck), Group = if (g %in% GRP) paste0("    ", GRP_LAB[[g]]) else g),
                          as.list(setNames(unlist(v), AN)), list(check.names = FALSE)))
  }))
}))))
# risk differences
DIF <- c("PRS high minus low, within EAU low risk", "PRS high minus low, within EAU high risk", "EAU low/PRS high minus EAU high/PRS low",
         "EAU low/PRS high minus all EAU high risk", "EAU high/PRS high minus EAU low/PRS low")
t24b <- rbindlist(lapply(PANELS, function(pn) rbindlist(lapply(CUTS, function(ck) rbindlist(lapply(DIF, function(dl) {
  v <- lapply(names(AN), function(a) { r <- M[panel == pn & type == "risk5" & metric == "risk_difference" & analysis == a & classifier == dl & cut == ck]
    if (nrow(r)) fmt(r$estimate, r$lo, r$hi, 100) else "–" })
  do.call(data.table, c(list(Section = sprintf("%s, PRS high = %s", PANEL_LAB[[pn]], ck), Difference = dl), as.list(setNames(unlist(v), AN)), list(check.names = FALSE)))
}))))))
# 24c: HRs and C
t24c <- rbindlist(lapply(PANELS, function(pn) rbindlist(lapply(CUTS, function(ck) {
  h <- HR[panel == pn & cut %in% c("-", ck)][, .(Measure = paste("HR:", comparison), Estimate = fmt(hr, lo, hi, 1, 2), p = fp(p))]
  cc <- M[panel == pn & type == "cindex" & cut %in% c("-", ck)][, .(Measure = paste0("Harrell's C, ", tolower(sub("Per event: ", "", analysis)), ": ", classifier),
                                                                     Estimate = fmt(estimate, lo, hi, 1, 3), p = "")]
  cbind(Section = sprintf("%s, PRS high = %s", PANEL_LAB[[pn]], ck), rbind(h, cc))
}))))
# 24d: accuracy (IPCW and complete case), first stone and any event
MET <- c(sens = "Sensitivity, %", spec = "Specificity, %", ppv = "PPV, %", npv = "NPV, %", auc = "AUC, %",
         diff_sens = "Δ Sensitivity", diff_spec = "Δ Specificity", diff_auc = "Δ AUC", nri = "NRI, %")
t24d <- rbindlist(lapply(PANELS, function(pn) rbindlist(lapply(CUTS, function(ck) rbindlist(lapply(c("Per event: 1 to 2", "Any event"), function(a)
  rbindlist(lapply(c("IPCW", "Complete case"), function(me) {
    z <- M[panel == pn & type == "accuracy" & analysis == a & method == me & cut %in% c("-", ck)]
    if (!nrow(z)) return(NULL)
    w <- dcast(z[, txt := fmt(estimate, lo, hi, 100)], classifier ~ metric, value.var = "txt")
    for (k in setdiff(names(MET), names(w))) w[[k]] <- NA_character_
    RO <- c("EAU high risk", "EAU high or PRS high", "EAU high or PRS high minus EAU high risk", "EAU high and PRS high",
            "EAU high and PRS high minus EAU high risk", "PRS high, within EAU low risk", "PRS high, within EAU high risk")
    w <- w[order(match(classifier, RO))][, c("classifier", names(MET)), with = FALSE]; setnames(w, c("Rule", MET)); for (k in MET) w[[k]][is.na(w[[k]])] <- ""
    cbind(Section = sprintf("%s, PRS high = %s: %s, %s", PANEL_LAB[[pn]], ck, AN[[a]], me), w)
  }))))))))
# 24e: decision curve at 10, 20, 30 and 40%
t24e <- rbindlist(lapply(PANELS, function(pn) rbindlist(lapply(CUTS, function(ck) {
  z <- M[panel == pn & type == "dca" & analysis %in% c("Per event: 1 to 2", "Any event") & cut %in% c("-", ck) & round(threshold, 2) %in% c(0.1, 0.2, 0.3, 0.4)]
  if (!nrow(z)) return(NULL)
  z[, txt := fmt(estimate, lo, hi, 1, 3)][, col := sprintf("%s at %d%%", c(nb = "NB", delta_vs_treat_all = "Δ vs everyone", delta_vs_eau = "Δ vs EAU")[metric], round(100 * threshold))]
  w <- dcast(z, analysis + classifier ~ col, value.var = "txt", fill = "")
  w[, Section := sprintf("%s, PRS high = %s: %s", PANEL_LAB[[pn]], ck, AN[analysis])][, analysis := NULL]
  ord <- unlist(lapply(c(10, 20, 30, 40), function(t) sprintf(c("NB at %d%%", "Δ vs everyone at %d%%", "Δ vs EAU at %d%%"), t)))
  PO <- c("Treat all", "Follow up EAU high risk only", "Follow up EAU high or PRS high", "Follow up EAU high and PRS high only")
  w[order(Section != sprintf("%s, PRS high = %s: %s", PANEL_LAB[[pn]], ck, AN[["Per event: 1 to 2"]]), match(classifier, PO)),
    c("Section", "classifier", intersect(ord, names(w))), with = FALSE][, classifier := sub("^Treat all$", "Follow up everyone", classifier)]
}))), fill = TRUE)
setnames(t24e, "classifier", "Policy"); for (k in names(t24e)) t24e[[k]][is.na(t24e[[k]])] <- ""
F24 <- paste("All of Us test set (09_prs_case_control section 10k). PRS high = Updated MA LDpred2-auto score in the top 20% (or 5%) of the participant's ancestry; PRS low = everyone else.",
             "EAU risk at the start of each interval. Per event: n = stone formers; second stone onwards and any event: n = intervals. Risks are 1 − Kaplan–Meier at 5 years.",
             "Accuracy for a further stone within 5 years; IPCW primary, complete case secondary; NRI = Δ sensitivity + Δ specificity. C of the four groups is from a",
             "5-fold cross-fitted PWP model. 95% CIs from 1,000 participant bootstrap replicates (HRs: robust model SEs). – = fewer than 20 in a group (or its partner).")
.doc(list(`Supplementary Table 24a. Group sizes and 5-year recurrence risk, % (95% CI)` = .ft(t24a, sec = "Section", foot = F24),
          `Supplementary Table 24b. Differences in 5-year recurrence risk, percentage points (95% CI)` = .ft(t24b, sec = "Section", foot = F24),
          `Supplementary Table 24c. PWP hazard ratios and Harrell's C` = .ft(t24c, sec = "Section", foot = F24),
          `Supplementary Table 24d. Accuracy for recurrence within 5 years` = .ft(t24d, sec = "Section", foot = F24),
          `Supplementary Table 24e. Decision curve analysis: net benefit at 10–40% thresholds` = .ft(t24e, sec = "Section", foot = F24)),
     file.path(TAB, "Supplementary_Table_24_EAU_PRS_groups.docx"))
cat("done\n")
