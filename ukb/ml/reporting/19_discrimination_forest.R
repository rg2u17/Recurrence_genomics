## 19_discrimination_forest.R: main discrimination figure and the supplementary two-group risk figure, from
## aggregate results only.
## Discrimination forest (chapter-2 forest layout): for the ICD-pair definition, 5-y time-dependent AUC (IPCW)
## of the per-event model taken forward at each of stones 1-4 and of the any-event logistic regression (pooled
## starting stones), and the stratified gap-time Harrell's C at 5 years (primary recurrent-event analysis) of
## PWP gap-time + PRS, each against EAU high risk. UK Biobank internal-test estimates are shown for reference;
## the comparative statistics come from All of Us (paired model vs EAU on the same participants).
## Two-group figure: low- vs high-risk group (any-event logistic regression, UK Biobank-frozen rule-out cut =
## the 'Low (discharge)' tier; high = intermediate + high tiers) from the 1st stone: Kaplan-Meier risk of >= 1
## further stone (size-weighted mixture of the two tier curves) and the Nelson-Aalen mean cumulative function.
## Reads outputs_<def>/category_comparison_binary_k1.csv, uno_delta_cindex.csv, ukb_km_by_tier_curves.csv,
## km_by_tier_5yr_risk_any_event.csv, ukb_mcf_by_operating_point_curves.csv; aou_results/<model set>/
## aou_category_comparison, aou_category_eau_tests, aou_uno_delta_cindex, aou_km_by_tier_curves,
## aou_km_by_tier_5yr_risk, aou_mcf_by_operating_point exports. Writes fig1_discrimination_forest.{pdf,png},
## fig1_values.csv, fig1_definition_choice.csv, figS_two_group_km_mcf.{pdf,png}, figS_two_group_5y_values.csv,
## figS_two_group_5y_mcf_values.csv to report/.
## Run from ukb/ml/: Rscript reporting/19_discrimination_forest.R
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(ggh4x) })
source("reporting/config_local.R")
OUT  <- REPORT_DIR; dir.create(OUT, showWarnings = FALSE)
SETS <- c(icd_pair = "ICD-pair", original = "Original")
COH  <- c("UK Biobank (internal test)", "All of Us (external validation)")
aou  <- function(s, base, eur = FALSE)
  read.csv(file.path("aou_results", AOU_MODEL_SETS[[s]], sprintf("%s%s__%s.csv", base, if (eur) "_eur" else "", AOU_MODEL_SETS[[s]])))
ukb  <- function(s, f) read.csv(file.path(UKB_SETS[[s]]$out, f))
## Graphics devices: PDF via the macOS quartz device (Unicode-safe), PNG via ragg (no cairo dependency).
pdf_dev <- function(filename, width, height, ...) grDevices::quartz(file = filename, type = "pdf", width = width, height = height)
save2 <- function(p, f, w, h) { ggsave(file.path(OUT, paste0(f, ".pdf")), p, width = w, height = h, device = pdf_dev)
  ggsave(file.path(OUT, paste0(f, ".png")), p, width = w, height = h, dpi = 300, bg = "white", device = ragg::agg_png) }
POP <- "all ancestries"

## ---- Fig 1: discrimination by target endpoint ----
## Rows per endpoint category; each row is the model against EAU high risk in the same cohort.
##   Per-event   : the per-stone model taken forward from UKB and exported to AoU
##                 (logistic regression, all features; XGBoost at the 2nd stone, ICD-pair)
##   Any-event   : logistic regression, all features (pre-specified tier model)
##   Recurrent   : PWP gap-time + PRS, stratified Harrell's C (5 y)
STONE <- c(`All transitions` = "Any stone (pooled)", `From event 1` = "1st stone", `From event 2` = "2nd stone",
           `From event 3` = "3rd stone", `From event 4` = "4th stone")
RECROW <- "5 years\n(Harrell's C)"
EP <- c("Per-event models", "Any-event model", "Recurrent-event model")
SER <- c("UK Biobank: model", "UK Biobank: EAU high risk*", "All of Us: model", "All of Us: EAU high risk*")
COHS <- c(`UK Biobank (internal test)` = "UK Biobank", `All of Us (external validation)` = "All of Us")
rows_for <- function(d, s) {
  pe <- aou(s, "aou_category_comparison") %>% filter(category == "per_event", label == "all_portable") %>%
    distinct(stratum_label, model)
  eau <- d %>% filter(category == "eau")
  bind_rows(
    d %>% filter(category == "per_event", label == "all_portable") %>% semi_join(pe, by = c("stratum_label", "model")) %>%
      mutate(ep = EP[1], what = "model", mlab = model),
    eau %>% filter(stratum_label != "All transitions") %>% mutate(ep = EP[1], what = "EAU"),
    d %>% filter(category == "any_event", model == "glm", label == "all_portable") %>% mutate(ep = EP[2], what = "model"),
    eau %>% mutate(ep = EP[2], what = "EAU"),
    d %>% filter(category == "recurrent", model == "pwp_gt", label == "all_portable_prs") %>% mutate(ep = EP[3], what = "model"),
    eau %>% mutate(ep = EP[3], what = "EAU")) %>%
    transmute(ep, what, stone = unname(STONE[stratum_label]), est = value, lo, hi, n, ev, mlab = if ("mlab" %in% names(.)) mlab else NA)
}
td <- bind_rows(lapply(names(SETS), function(s) bind_rows(
  rows_for(ukb(s, "category_comparison_binary_k1.csv"), s) %>% mutate(cohort = COH[1]),
  rows_for(aou(s, "aou_category_comparison"), s) %>% mutate(cohort = COH[2])) %>% mutate(def = SETS[[s]])))
## Recurrent-event discrimination: stratified gap-time Harrell's C at 5 y, from the Harrell/Uno tables
## (ml_29 / 07 cell 10e-ii), with the bootstrap CIs of the model and EAU C (NA where a table has no CI columns).
PK <- "pwp_gt_all_portable_prs_ag"
hc <- function(x) { for (v in c("C_harrell_model_lo", "C_harrell_model_hi", "C_harrell_eau_lo", "C_harrell_eau_hi"))
  if (!v %in% names(x)) x[[v]] <- NA_real_; x }
harr <- bind_rows(lapply(names(SETS), function(s) {
  u <- hc(ukb(s, "uno_delta_cindex.csv")) %>% filter(key == PK) %>% mutate(cohort = COH[1])
  a <- hc(aou(s, "aou_uno_delta_cindex")) %>% filter(key == PK, population == POP) %>% mutate(cohort = COH[2])
  bind_rows(u, a) %>% mutate(def = SETS[[s]])
}))
harr_rows <- bind_rows(
  harr %>% transmute(def, cohort, what = "EAU", est = C_harrell_eau, lo = C_harrell_eau_lo, hi = C_harrell_eau_hi, n = n_participants, ev = n_events),
  harr %>% transmute(def, cohort, what = "model", est = C_harrell_model, lo = C_harrell_model_lo, hi = C_harrell_model_hi,
                     n = n_participants, ev = n_events,
                     d = sprintf("%+.3f (%+.3f to %+.3f)", delta_harrell, delta_harrell_lo, delta_harrell_hi))) %>%
  mutate(ep = EP[3], stone = RECROW)
## full grid so empty cells (too few events) are visible
GRID <- bind_rows(tidyr::expand_grid(ep = EP[1], stone = unname(STONE)[-1]),
                  tidyr::expand_grid(ep = EP[2], stone = unname(STONE)),
                  tidyr::expand_grid(ep = EP[3], stone = c(unname(STONE), RECROW))) %>%
  tidyr::expand_grid(def = unname(SETS), cohort = COH, what = c("model", "EAU"))
F1 <- GRID %>% left_join(bind_rows(td, harr_rows), by = c("ep", "stone", "def", "cohort", "what")) %>%
  mutate(series = factor(paste0(COHS[cohort], ": ", ifelse(what == "EAU", "EAU high risk*", "model")), SER),
         ep = factor(ep, EP), def = factor(paste(def, "definition"), paste(unname(SETS), "definition")),
         stone = factor(stone, rev(c(unname(STONE), RECROW))))
write.csv(F1 %>% select(ep, stone, def, cohort, what, model = mlab, est, lo, hi, n, ev, delta_harrell = d),
          file.path(OUT, "fig1_values.csv"), row.names = FALSE)
## One definition per endpoint category, the better-performing one, chosen on the UK Biobank internal test
## (no external data used) at each category's headline row: 1st stone (per-event), any stone pooled
## (any-event), Harrell's C (recurrent-event). The choice and the All of Us values are written to
## fig1_definition_choice.csv.
HEAD <- c(`Per-event models` = "1st stone", `Any-event model` = "Any stone (pooled)", `Recurrent-event model` = RECROW)
CHOICE <- F1 %>% filter(what == "model", as.character(stone) == unname(HEAD[as.character(ep)])) %>%
  mutate(coh = unname(COHS[cohort])) %>% select(ep, def, coh, est) %>%
  tidyr::pivot_wider(names_from = coh, values_from = est) %>% group_by(ep) %>%
  mutate(chosen = `UK Biobank` == max(`UK Biobank`), aou_agrees = `All of Us` == max(`All of Us`)) %>% ungroup()
write.csv(CHOICE, file.path(OUT, "fig1_definition_choice.csv"), row.names = FALSE)
F1 <- F1 %>% semi_join(CHOICE %>% filter(chosen) %>% select(ep, def), by = c("ep", "def")) %>%
  mutate(ep = factor(paste0(ep, "\n(", sub(" definition", "", def), ")"),
                     paste0(EP, "\n(", sub(" definition", "", CHOICE$def[CHOICE$chosen][match(EP, CHOICE$ep[CHOICE$chosen])]), ")")))
MISS <- F1 %>% group_by(ep, stone, def) %>% filter(all(is.na(est[cohort == COH[1]])) | all(is.na(est[cohort == COH[2]]))) %>%
  summarise(lab = paste(unique(COHS[cohort[is.na(est)]]), collapse = " & "), .groups = "drop") %>%
  mutate(lab = paste(lab, "too few events"))
## Facets, one per target endpoint, in order
##   per-event 1st, 2nd, 3rd, 4th stone -> any stone (any-event model, pooled) ->
##   recurrent event (PWP gap-time + PRS, stratified Harrell's C at 5 y = primary).
## Each facet: that endpoint's model vs EAU high risk, UK Biobank and All of Us.
MNAME <- c(glm = "Logistic regression", xgb = "XGBoost", rf = "Random forest")
keep <- bind_rows(
  F1 %>% filter(grepl("^Per-event", ep), stone %in% unname(STONE)[2:5]) %>%
    mutate(grp = "Per-event", st = sub(" stone", " stone", as.character(stone))),
  F1 %>% filter(grepl("^Any-event", ep), stone == unname(STONE)[1]) %>% mutate(grp = "Any-event", st = "Any stone\n(pooled)"),
  F1 %>% filter(grepl("^Recurrent", ep), stone == RECROW) %>% mutate(grp = "Recurrent event", st = "5 years\n(Harrell's C)"))
## model name per facet (per-event: the model taken forward for that stone)
nm <- keep %>% filter(what == "model", !is.na(mlab)) %>% distinct(grp, st, mlab) %>% mutate(mname = unname(MNAME[mlab])) %>% select(-mlab)
D <- keep %>% left_join(nm, by = c("grp", "st")) %>%
  mutate(mname = case_when(grp == "Any-event" ~ "Logistic regression",
                           grp == "Recurrent event" ~ "PWP gap-time + PRS", TRUE ~ mname),
         row = ifelse(what == "EAU", "EAU high risk*", mname),
         row = factor(row, c("EAU high risk*", "Random forest", "XGBoost", "PWP gap-time + PRS", "Logistic regression")),
         grp = factor(grp, c("Per-event", "Any-event", "Recurrent event")),
         st = factor(st, c("1st stone", "2nd stone", "3rd stone", "4th stone", "Any stone\n(pooled)", "5 years\n(Harrell's C)")),
         Cohort = factor(unname(COHS[cohort]), c("UK Biobank", "All of Us")))
## ---- Fig 1 plot: chapter-2 per-event forest layout ----
## facet_grid rows switched left with vertical strips, outer row title added by gtable,
## UK Biobank circle / All of Us triangle, red/amber/green zones, grey40 dashed 0.5 +
## darkgreen dot-dash 0.7, boxed mono inset.
## No meta-analysis. All comparative statistics come from All of Us (external
## validation, paired model vs EAU on the same participants); UK Biobank internal-test
## estimates are shown for reference only, with no test.
##   per-event / any-event : aou_category_eau_tests (paired, same n as the plotted AUCs)
##   recurrent             : aou_uno_delta_cindex (Harrell columns), PWP gap-time + PRS
fmt_p <- function(p) ifelse(is.na(p), "–", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
EVT <- c(`1st stone` = "First", `2nd stone` = "Second", `3rd stone` = "Third", `4th stone` = "Fourth",
         `Any stone\n(pooled)` = "Any stone", `5 years\n(Harrell's C)` = "Recurrent")
G <- D %>% mutate(ev_lab = factor(unname(EVT[as.character(st)]), unname(EVT)),
                  yrow = ifelse(what == "EAU", 1, 2),
                  Biobank = as.character(Cohort))
dodge_w <- 0.7
G <- G %>% mutate(y_num = yrow + ifelse(Biobank == "UK Biobank", dodge_w / 4, -dodge_w / 4))
MN <- G %>% filter(what == "model") %>% distinct(ev_lab, mname)
MKEY <- c(`Logistic regression` = "glm", XGBoost = "xgb", `Random forest` = "rf")
TST <- aou("icd_pair", "aou_category_eau_tests")
EVS <- c(First = "1", Second = "2", Third = "3", Fourth = "4")
PT <- bind_rows(
  MN %>% filter(ev_lab %in% names(EVS)) %>% rowwise() %>%
    mutate(r = list(TST %>% filter(category == "per_event", label == "all_portable", model == MKEY[[mname]],
                                   as.character(stratum) == EVS[[as.character(ev_lab)]]))) %>%
    mutate(delta = r$delta, p = r$p, p_holm = r$p_adj, n_test = r$n) %>% ungroup() %>% select(-r),
  MN %>% filter(ev_lab == "Any stone") %>%
    mutate(r = list(TST %>% filter(category == "any_event", label == "all_portable", model == "glm", is.na(stratum)))) %>%
    mutate(delta = r[[1]]$delta, p = r[[1]]$p, p_holm = r[[1]]$p_adj, n_test = r[[1]]$n) %>% select(-r),
  MN %>% filter(ev_lab == "Recurrent") %>%
    mutate(r = list(aou("icd_pair", "aou_uno_delta_cindex") %>% filter(key == PK, population == POP))) %>%
    mutate(delta = r[[1]]$delta_harrell, p = r[[1]]$p_harrell, p_holm = r[[1]]$p_harrell_holm, n_test = r[[1]]$n_participants) %>% select(-r))
stopifnot(nrow(PT) == 6, !anyNA(PT$p))
ABB <- c(`Logistic regression` = "LR", XGBoost = "XGBoost", `PWP gap-time + PRS` = "PWP + PRS")
## Inset: All of Us estimates with 95% CI, model vs EAU, paired p.
## Labels padded to a common width so the mono box lines up.
AE <- G %>% filter(Biobank == "All of Us") %>% select(ev_lab, what, est, lo, hi) %>%
  mutate(txt = ifelse(is.na(lo), sprintf("%s=%.2f", ifelse(ev_lab == "Recurrent", "C", "AUC"), est),    # no CI columns in the export
                      sprintf("%s=%.2f (%.2f–%.2f)", ifelse(ev_lab == "Recurrent", "C", "AUC"), est, lo, hi))) %>%   # 2 decimal places
  select(ev_lab, what, txt) %>% tidyr::pivot_wider(names_from = what, values_from = txt)
PV <- PT %>% left_join(AE, by = "ev_lab") %>%
  mutate(w = pmax(nchar(ABB[mname]), 3),
         p_label = paste(paste0(formatC(ABB[mname], width = -max(w)), "  ", model),
                         paste0("vs"),
                         paste0(formatC("EAU", width = -max(w)), "  ", EAU),
                         ifelse(p < 0.001, "P<0.001", paste0("P=", formatC(signif(p, 2), digits = 2, format = "fg", flag = "#"))), sep = "\n"),
         x_text = 0.772, y_num = 1.5, ev_lab = factor(ev_lab, levels(G$ev_lab)))
NOTE <- G %>% group_by(ev_lab) %>% filter(all(is.na(est[Biobank == "UK Biobank"]))) %>% ungroup() %>%
  distinct(ev_lab) %>% mutate(x = 0.41, y_num = 2 + dodge_w / 4, lab = "UK Biobank: too few events")
write.csv(G %>% select(ev_lab, mname, what, Biobank, est, lo, hi, n, ev) %>%
            left_join(PT %>% select(ev_lab, aou_delta = delta, aou_p = p, aou_p_holm = p_holm, aou_n_test = n_test), by = "ev_lab"),
          file.path(OUT, "fig1_values.csv"), row.names = FALSE)
G$col_facet <- PV$col_facet <- NOTE$col_facet <- "≥ 1 Subsequent Stone Event (ICD-pair definition)"
YS <- lapply(levels(G$ev_lab), function(e)
  scale_y_continuous(breaks = 1:2, labels = c("EAU high risk*", MN$mname[MN$ev_lab == e]), expand = expansion(add = 0.6)))
LV <- c("UK Biobank", "All of Us")
LVL <- c(`UK Biobank` = "UK Biobank (internal test, reference)", `All of Us` = "All of Us (external validation)")
p1 <- ggplot() +
  annotate("rect", xmin = -Inf, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = "#F4A3A3", alpha = 0.2) +
  annotate("rect", xmin = 0.5, xmax = 0.7, ymin = -Inf, ymax = Inf, fill = "#F6D186", alpha = 0.2) +
  annotate("rect", xmin = 0.7, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#A6D96A", alpha = 0.2) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.7) +
  geom_vline(xintercept = 0.7, linetype = "dotdash", colour = "darkgreen", linewidth = 0.7) +
  geom_errorbarh(data = G, aes(xmin = pmax(lo, 0.40), xmax = hi, y = y_num, colour = Biobank), height = 0.18, linewidth = 0.9, na.rm = TRUE) +
  geom_point(data = G, aes(x = est, y = y_num, colour = Biobank, shape = Biobank), size = 3.5, stroke = 0.6, na.rm = TRUE) +
  geom_text(data = NOTE, aes(x = x, y = y_num, label = lab), hjust = 0, size = 3.4, fontface = "italic", colour = "#1b9e77") +
  geom_label(data = PV, aes(x = x_text, y = y_num, label = p_label), hjust = 0, vjust = 0.5, size = 3.4, lineheight = 1.05,
             family = "mono", colour = "black", fill = "white", label.size = 0.5,
             label.padding = unit(6, "pt"), label.r = unit(2, "pt")) +
  facet_grid2(ev_lab ~ col_facet, scales = "free_y", space = "free_y", switch = "y") +
  facetted_pos_scales(y = YS) +
  scale_colour_manual(name = NULL, values = c(`UK Biobank` = "#1b9e77", `All of Us` = "#d95f02"), breaks = LV, labels = LVL) +
  scale_shape_manual(name = NULL, values = c(`UK Biobank` = 16, `All of Us` = 17), breaks = LV, labels = LVL) +
  coord_cartesian(xlim = c(0.40, 1.03), clip = "off") +
  scale_x_continuous(breaks = seq(0.40, 0.75, 0.05)) +
  labs(x = "Area Under Receiver-Operator-Characteristic Curve / Harrell's C (95% CI)", y = "Risk Model",
       title = "Discrimination Summary",
       subtitle = "Outcome = recurrence within 5 years (time-dependent AUC)\nRecurrent = time to each further stone within 5 years, stratified by stone number (Harrell's C)") +
  theme_bw(base_size = 12) +
  theme(strip.text.x = element_text(face = "bold", size = 14),
        strip.text.y.left = element_text(angle = 90, face = "bold", size = 11),
        strip.background = element_rect(fill = "grey95"), strip.placement = "outside",
        panel.spacing = unit(0.8, "lines"), legend.position = "bottom", legend.text = element_text(size = 12),
        axis.text.x = element_text(size = 11), axis.text.y = element_text(size = 11),
        axis.title.x = element_text(size = 13), axis.title.y = element_text(size = 13, margin = margin(l = 12, r = 4)),
        plot.title = element_text(face = "bold", size = 16), plot.subtitle = element_text(size = 11, colour = "grey30"))
## gtable: y title between strips and tick labels, outer row title
suppressMessages({ library(grid); library(gtable) })
ch2_layout <- function(p, outer) {
  g <- ggplotGrob(p)
  yi <- which(g$layout$name == "ylab-l"); si <- grep("^strip-l", g$layout$name)
  if (length(yi) == 1 && length(si) >= 1) {
    yc <- g$layout$l[yi]; sc <- g$layout$l[si][1]
    g$layout$l[yi] <- g$layout$r[yi] <- sc; g$layout$l[si] <- g$layout$r[si] <- yc
    wy <- g$widths[yc]; ws <- g$widths[sc]; g$widths[yc] <- ws; g$widths[sc] <- wy
  }
  sn <- g$layout$l[si][1]; pi <- grep("^panel", g$layout$name)
  g <- gtable_add_cols(g, widths = unit(1.3, "lines"), pos = sn - 1)
  gtable_add_grob(g, textGrob(outer, rot = 90, gp = gpar(fontsize = 13, fontface = "bold", col = "grey20")),
                  t = min(g$layout$t[pi]), b = max(g$layout$b[pi]), l = sn, r = sn, z = Inf, name = "outer-ylab", clip = "off")
}
g1 <- ch2_layout(p1, "Starting Stone / Endpoint")
for (ext in c("pdf", "png")) {
  if (ext == "pdf") pdf_dev(file.path(OUT, "fig1_discrimination_forest.pdf"), 11, 12)
  else ragg::agg_png(file.path(OUT, "fig1_discrimination_forest.png"), width = 11, height = 12, units = "in", res = 300, background = "white")
  grid.newpage(); grid.draw(g1); dev.off()
}

## ---- Supplementary two-group figure: low vs high risk, logistic regression, from the 1st stone ----
KEY <- "glm_all_portable_from_eventAny_rec_def1"
lowhigh <- function(curves, ntab, val = "risk") {
  c1 <- curves %>% filter(key == KEY, from_event == 1, k == 1)
  nt <- ntab %>% filter(key == KEY, from_event == 1, k == 1) %>% { if ("trained" %in% names(.)) filter(., trained) else . } %>%
    transmute(group = tier, n = as.numeric(n))
  low <- c1 %>% filter(group == "Low (discharge)") %>% transmute(time, est = .data[[val]], lo, hi, grp = "Low risk")
  hi_ <- c1 %>% filter(group != "Low (discharge)") %>% left_join(nt, by = "group") %>%
    mutate(se = (hi - lo) / (2 * 1.96)) %>% filter(!is.na(.data[[val]]), !is.na(se)) %>% group_by(time) %>%
    filter(n() == 2L) %>%   # both tiers still under follow-up (no jump when one curve ends)
    summarise(w = sum(n), est2 = sum(n * .data[[val]]) / w, se2 = sqrt(sum((n / w)^2 * se^2)), .groups = "drop") %>%
    transmute(time, est = est2, lo = est2 - 1.96 * se2, hi = est2 + 1.96 * se2, grp = "High risk")
  list(curves = bind_rows(low, hi_), n = c(`Low risk` = nt$n[nt$group == "Low (discharge)"],
                                           `High risk` = sum(nt$n[nt$group != "Low (discharge)"])))
}
km <- list(); mcf <- list(); ns <- list()
for (s in "icd_pair") {   # ICD-pair definition only
  u <- lowhigh(ukb(s, "ukb_km_by_tier_curves.csv"), ukb(s, "km_by_tier_5yr_risk_any_event.csv"))
  a <- lowhigh(aou(s, "aou_km_by_tier_curves"), aou(s, "aou_km_by_tier_5yr_risk"))
  km[[s]] <- bind_rows(u$curves %>% mutate(cohort = COH[1]), a$curves %>% mutate(cohort = COH[2])) %>% mutate(def = SETS[[s]])
  ns[[s]] <- bind_rows(tibble(cohort = COH[1], grp = names(u$n), n = u$n), tibble(cohort = COH[2], grp = names(a$n), n = a$n)) %>%
    mutate(def = SETS[[s]])
  mu <- ukb(s, "ukb_mcf_by_operating_point_curves.csv") %>% filter(key == KEY, grepl("rule-out", mode)) %>%
    transmute(time, est, lo, hi, grp = group, cohort = COH[1])
  ma <- aou(s, "aou_mcf_by_operating_point") %>% filter(key == KEY, grepl("rule-out", mode)) %>%
    transmute(time, est = mcf, lo, hi, grp, cohort = COH[2])
  mcf[[s]] <- bind_rows(mu, ma) %>% mutate(def = SETS[[s]])
}
km <- bind_rows(km) %>% mutate(type = "A  Cumulative risk of ≥1 further stone (%)")
mcf <- bind_rows(mcf) %>% mutate(type = "B  Mean further stones per patient", est = est, lo = lo, hi = hi)
ns <- bind_rows(ns)
F2 <- bind_rows(km, mcf) %>% filter(time <= 10) %>%
  mutate(col = factor(cohort, COH),
         grp = factor(grp, c("Low risk", "High risk")))
## 5-year labels (KM)
lab5 <- km %>% group_by(cohort, def, grp) %>% slice_min(abs(time - 5), n = 1, with_ties = FALSE) %>% ungroup() %>%
  left_join(ns, by = c("cohort", "def", "grp")) %>% group_by(cohort, def) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(col = factor(cohort, COH), type = km$type[1],
         grp = factor(grp, c("Low risk", "High risk")),
         lab = sprintf("%s: %.1f%% (%.1f–%.1f)\nn = %s (%.0f%%)", grp, est, lo, hi, formatC(n, big.mark = ",", format = "d"), pct))
write.csv(lab5 %>% select(cohort, def, grp, n, pct, risk5 = est, lo, hi), file.path(OUT, "figS_two_group_5y_values.csv"), row.names = FALSE)
mcf5 <- mcf %>% group_by(cohort, def, grp) %>% slice_min(abs(time - 5), n = 1, with_ties = FALSE) %>% ungroup()
write.csv(mcf5 %>% select(cohort, def, grp, mcf5 = est, lo, hi), file.path(OUT, "figS_two_group_5y_mcf_values.csv"), row.names = FALSE)

GCOL <- c(`Low risk` = "#1b9e77", `High risk` = "#d95f02")
p2 <- ggplot(F2, aes(time, est, colour = grp, fill = grp)) +
  geom_hline(data = tibble(type = km$type[1], y = 20), aes(yintercept = y), linetype = "dashed", colour = "grey35") +
  geom_vline(xintercept = 5, linetype = "dotted", colour = "grey55") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.13, colour = NA) +
  geom_step(linewidth = 0.9) +
  geom_label(data = lab5 %>% filter(grp == "Low risk"), aes(x = 0.2, y = Inf, label = lab), vjust = 1.1, hjust = 0,
             size = 3, fill = "white", label.size = 0, show.legend = FALSE, lineheight = 0.95) +
  geom_label(data = lab5 %>% filter(grp == "High risk"), aes(x = 0.2, y = Inf, label = lab), vjust = 2.45, hjust = 0,
             size = 3, fill = "white", label.size = 0, show.legend = FALSE, lineheight = 0.95) +
  facet_grid(type ~ col, scales = "free_y", switch = "y") +
  scale_colour_manual(values = GCOL, name = NULL) + scale_fill_manual(values = GCOL, name = NULL) +
  scale_x_continuous(breaks = seq(0, 10, 2), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.30))) +
  labs(x = "Years from the 1st stone", y = NULL,
       title = "Low- vs high-risk groups after a 1st stone",
       subtitle = "Logistic regression (all features, any-event model), ICD-pair definition",
       caption = paste0("Logistic regression (all features, any-event model). Low risk = below the rule-out cut frozen in UK Biobank ",
                        "(the 'discharge' tier); high risk = everyone else.\nDashed line: 20% 5-year risk. Dotted line: 5 years. ",
                        "Shaded: 95% CI (KM: Greenwood, groups combined by size; mean cumulative function: participant-clustered robust).")) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.placement = "outside", strip.background = element_rect(fill = "grey95"),
        panel.spacing = unit(0.8, "lines"),
        strip.text = element_text(face = "bold"), strip.text.y.left = element_text(angle = 90),
        plot.title = element_text(face = "bold", size = 12), legend.position = "bottom",
        plot.caption = element_text(hjust = 0, colour = "grey30", size = 8))
save2(p2, "figS_two_group_km_mcf", 9.5, 8)
cat("written to", OUT, "\n")
