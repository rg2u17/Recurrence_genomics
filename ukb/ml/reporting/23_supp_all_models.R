## 23_supp_all_models.R: supplementary figure and table, every model exported to All of Us, ICD-pair definition,
## All of Us results only, from aggregate results. One panel per outcome (1st-4th stone, any stone: 5-y
## time-dependent AUC; recurrent: stratified Harrell's C at 5 y). Models on the y axis, grouped into per-event,
## any-event and recurrent-event models, then without / with PRS; EAU high risk = reference row, with a dotted
## line at its value. Chapter-2 forest style (red/amber/green zones, 0.5 dashed / 0.7 dot-dash).
## Reads aou_results/<ICD-pair set>/aou_category_comparison and aou_uno_delta_cindex exports;
## outputs_icd_pair/models_slim/manifest_slim.csv. Writes figS_allmodels_forest.{pdf,png}, figS_allmodels_values.csv
## and figS_allmodels_export_table.csv (which models were taken forward and why, with their UK Biobank
## internal-test value) to report/.
## Run from ukb/ml/: Rscript reporting/23_supp_all_models.R
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
source("reporting/config_local.R")
OUT <- REPORT_DIR
AOU <- file.path("aou_results", AOU_MODEL_SETS[["icd_pair"]])
POP <- "all ancestries"
pdf_dev <- function(filename, width, height, ...) grDevices::quartz(file = filename, type = "pdf", width = width, height = height)

MODEL <- c(glm = "Logistic regression", rf = "Random forest", xgb = "XGBoost",
           rsf = "Random survival forest", xgb_ag = "XGBoost (Cox)", pwp_gt = "PWP gap-time", pwp_tt = "PWP total-time",
           cpiu_xgb = "CPIU XGBoost", cpiu_rf = "CPIU random forest", deephit = "DeepHit", deepsurv = "DeepSurv",
           frailty = "Frailty (Cox)")
FS <- c(all_portable = "", all_portable_prs = " + PRS", clinical = " (clinical only)")
EV <- c(`From event 1` = "First", `From event 2` = "Second", `From event 3` = "Third", `From event 4` = "Fourth",
        `All transitions` = "Any stone")
EVL <- c("First", "Second", "Third", "Fourth", "Any stone", "Recurrent\n(Harrell's C)")
EAU <- "EAU high risk*"

cat_a <- read.csv(file.path(AOU, sprintf("aou_category_comparison__%s.csv", AOU_MODEL_SETS[["icd_pair"]])))
CAT <- cat_a %>%
  filter(label %in% c(names(FS), "EAU")) %>%
  transmute(category, model, label, ev_lab = unname(EV[stratum_label]), est = value, lo, hi, n, ev)
## recurrent-event column: stratified gap-time Harrell's C at 5 y (primary recurrent-event analysis), with
## the model and EAU CIs (NA where the export has no CI columns).
har_a <- read.csv(file.path(AOU, sprintf("aou_uno_delta_cindex__%s.csv", AOU_MODEL_SETS[["icd_pair"]]))) %>% filter(population == POP) %>%
  mutate(model = sub("_(all_portable_prs|all_portable)_ag$", "", key),
         label = sub("^.*_(all_portable_prs|all_portable)_ag$", "\\1", key)) %>%
  filter(grepl("_(all_portable|all_portable_prs)_ag$", key), model %in% names(MODEL))
for (v in c("C_harrell_model_lo", "C_harrell_model_hi", "C_harrell_eau_lo", "C_harrell_eau_hi"))
  if (!v %in% names(har_a)) har_a[[v]] <- NA_real_
REC <- bind_rows(
  har_a %>% transmute(category = "recurrent", model, label, est = C_harrell_model, lo = C_harrell_model_lo, hi = C_harrell_model_hi,
                      n = n_participants, ev = n_events),
  har_a %>% slice(1) %>% transmute(category = "eau", model = "eau", label = "EAU", est = C_harrell_eau, lo = C_harrell_eau_lo,
                                   hi = C_harrell_eau_hi, n = n_participants, ev = n_events)) %>%
  mutate(ev_lab = EVL[6])

## ---- y axis: one row per model, grouped by model family, then without / with PRS
## Panel per outcome (columns); each model family is its own section (facet row).
FAMLAB <- c(per_event = "Per-event models", any_event = "Any-event models", recurrent = "Recurrent-event models",
            eau = "Reference")
## export rule per family (methods, "Which models were exported"; chosen on UK Biobank test only)
FAMNOTE <- c(per_event = "best all-features model in UK Biobank at each stone, plus clinical-only LR at the first",
             any_event = "all three learners, with and without PRS",
             recurrent = "primary PWP gap-time plus the two best eligible UK Biobank models, with and without PRS",
             eau = "")
MORD <- c("glm", "rf", "xgb", "pwp_gt", "pwp_tt", "xgb_ag", "deepsurv")
D <- bind_rows(CAT, REC) %>%
  filter(category %in% names(FAMLAB)) %>%
  mutate(prs = ifelse(label == "all_portable_prs", "With PRS", "Without PRS"),
         mlab = ifelse(category == "eau", "EAU high risk", paste0(MODEL[model], ifelse(label == "clinical", " (clinical only)", ""))),
         ord = ifelse(category == "eau", 0, match(model, MORD) + 0.5 * (label == "clinical")),
         ev_lab = factor(ev_lab, EVL))
stopifnot(!anyNA(D$ev_lab), !any(duplicated(D[c("category", "prs", "mlab", "ev_lab")])))

## build the row list per section (family), top -> bottom: section header, PRS sub-header, models.
## Each section is its own facet row (mini graph) with clear space between them.
rows <- list()
for (f in names(FAMLAB)) {
  df <- D %>% filter(category == f)
  rows[[length(rows) + 1]] <- tibble(fam = f, key = paste(f, "hdr"), txt = FAMLAB[[f]], type = "family", prs = NA_character_)
  for (g in intersect(c("Without PRS", "With PRS"), unique(df$prs))) {
    if (f != "eau") rows[[length(rows) + 1]] <- tibble(fam = f, key = paste(f, g, "hdr"), txt = g, type = "prs", prs = g)
    m <- df %>% filter(prs == g) %>% distinct(mlab, ord) %>% arrange(ord)
    rows[[length(rows) + 1]] <- tibble(fam = f, key = paste(f, g, m$mlab), txt = m$mlab, type = "model", prs = g)
  }
}
R <- bind_rows(rows) %>% group_by(fam) %>% mutate(y = rev(seq_len(n()))) %>% ungroup() %>%
  mutate(fam = factor(fam, names(FAMLAB)),
         set = case_when(fam == "eau" & type == "model" ~ "EAU high risk (reference)", TRUE ~ prs))
D <- D %>% mutate(key = paste(category, prs, mlab)) %>% left_join(R %>% select(key, y, fam, set), by = "key")
stopifnot(!anyNA(D$y))
## y labels are drawn as their own panel (patchwork) so groups can be indented and styled
SETCOL <- c(`Without PRS` = "#d95f02", `With PRS` = "#5e3c99", `EAU high risk (reference)` = "grey25")
R <- R %>% mutate(x = c(family = 0, prs = 0.04, model = 0.09)[type],
                  face = c(family = "bold", prs = "bold.italic", model = "plain")[type],
                  size = c(family = 4.1, prs = 3.8, model = 3.7)[type],
                  col = ifelse(type == "prs", SETCOL[prs], "grey10"))
HDR  <- R %>% filter(type == "family")
PRSB <- R %>% filter(type != "family", prs %in% "With PRS")      # tint behind the with-PRS rows
EDGE <- R %>% select(fam, y) %>% tidyr::crossing(d = c(-0.5, 0.5)) %>% mutate(y = y + d)

f2 <- function(x) ifelse(is.na(x), NA, sprintf("%.2f", x))
write.csv(D %>% arrange(fam, desc(y), ev_lab) %>%
            transmute(group = unname(FAMLAB[category]), feature_set = ifelse(category == "eau", "", prs), model = mlab,
                      endpoint = sub("\n", " ", ev_lab), estimate = f2(est), lo = f2(lo), hi = f2(hi), n, events = ev,
                      measure = ifelse(grepl("Harrell", ev_lab), "Stratified Harrell's C, 5 y", "5-y time-dependent AUC (IPCW)")),
          file.path(OUT, "figS_allmodels_values.csv"), row.names = FALSE)

## dotted reference line at the EAU high-risk value for each outcome: runs from the
## EAU point up through every section to the top of the per-event section, only inside panels
REF  <- D %>% filter(category == "eau", !is.na(est)) %>% select(ev_lab, xref = est)
REFV <- REF %>% tidyr::crossing(fam = factor(setdiff(names(FAMLAB), "eau"), levels(R$fam)))
REFS <- REF %>% mutate(fam = factor("eau", levels(R$fam)),
                       y0 = R$y[R$fam == "eau" & R$type == "model"], y1 = max(R$y[R$fam == "eau"]) + 0.5)

XL <- c(0.40, 0.75)
SP <- unit(1.1, "lines")                                         # gap between sections (both panels)
p <- ggplot(D) +
  annotate("rect", xmin = -Inf, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = "#F4A3A3", alpha = 0.2) +
  annotate("rect", xmin = 0.5, xmax = 0.7, ymin = -Inf, ymax = Inf, fill = "#F6D186", alpha = 0.2) +
  annotate("rect", xmin = 0.7, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#A6D96A", alpha = 0.2) +
  geom_rect(data = PRSB, aes(ymin = y - 0.5, ymax = y + 0.5), xmin = -Inf, xmax = Inf, fill = "#5e3c99", alpha = 0.08, inherit.aes = FALSE) +
  geom_rect(data = HDR, aes(ymin = y - 0.5, ymax = y + 0.5), xmin = -Inf, xmax = Inf, fill = "grey88", inherit.aes = FALSE) +
  geom_blank(data = EDGE, aes(y = y)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.5) +
  geom_vline(xintercept = 0.7, linetype = "dotdash", colour = "darkgreen", linewidth = 0.5) +
  geom_vline(data = REFV, aes(xintercept = xref), linetype = "dotted", colour = "grey15", linewidth = 0.6) +
  geom_segment(data = REFS, aes(x = xref, xend = xref, y = y0, yend = y1), linetype = "dotted", colour = "grey15", linewidth = 0.6) +
  geom_errorbar(aes(xmin = pmax(lo, XL[1]), xmax = pmin(hi, XL[2]), y = y, colour = set),
                orientation = "y", width = 0.35, linewidth = 0.7, na.rm = TRUE) +
  geom_point(aes(x = est, y = y, colour = set, shape = set), size = 2.7, na.rm = TRUE) +
  facet_grid(fam ~ ev_lab, scales = "free_y", space = "free_y", drop = FALSE) +
  scale_colour_manual(values = SETCOL, breaks = names(SETCOL), name = NULL) +
  scale_shape_manual(values = c(`Without PRS` = 17, `With PRS` = 15, `EAU high risk (reference)` = 18), breaks = names(SETCOL), name = NULL) +
  scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0.4, 0.5, 0.6, 0.7), labels = c("0.4", "0.5", "0.6", "0.7")) +
  coord_cartesian(xlim = XL) +
  labs(y = NULL, x = "Area Under Receiver-Operator-Characteristic Curve (5 y) / Harrell's C (95% CI)") +
  theme_bw(base_size = 11) +
  theme(strip.text.x = element_text(face = "bold", size = 10.5), strip.background.x = element_rect(fill = "grey95"),
        strip.text.y = element_blank(), strip.background.y = element_blank(),
        panel.spacing.x = unit(0.5, "lines"), panel.spacing.y = SP,
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        axis.ticks.y = element_blank(), axis.text.x = element_text(size = 8.5),
        legend.position = "top", legend.text = element_text(size = 10.5), legend.key.width = unit(1.6, "lines"))
## label panel: same sections, y scales and a blank strip so patchwork lines it up with the forest
pL <- ggplot(R %>% mutate(s = EVL[6])) +
  geom_rect(data = PRSB %>% mutate(s = EVL[6]), aes(ymin = y - 0.5, ymax = y + 0.5), xmin = -Inf, xmax = Inf, fill = "#5e3c99", alpha = 0.08) +
  geom_rect(data = HDR %>% mutate(s = EVL[6]), aes(ymin = y - 0.5, ymax = y + 0.5), xmin = -Inf, xmax = Inf, fill = "grey88") +
  geom_blank(data = EDGE %>% mutate(s = EVL[6]), aes(y = y)) +
  geom_text(aes(x = x, y = y, label = txt, fontface = face, size = size, colour = col), hjust = 0) +
  scale_size_identity() + scale_colour_identity() +
  facet_grid(fam ~ s, scales = "free_y", space = "free_y") +
  scale_y_continuous(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(-0.02, 1), clip = "off") +
  theme_void(base_size = 11) +
  theme(strip.text.x = element_text(size = 10.5, face = "bold", colour = "white", margin = margin(4.4, 4.4, 4.4, 4.4)),   # invisible: matches the 2-line strip height
        strip.text.y = element_blank(), panel.spacing.y = SP, plot.margin = margin(0, 0, 0, 5))
p <- (pL | p) + plot_layout(widths = c(1.15, 6), guides = "collect") +
  plot_annotation(title = "Discrimination of all exported models in All of Us (external validation)",
                  theme = theme(plot.title = element_text(face = "bold", size = 15))) &
  theme(legend.position = "top", legend.justification = "center")
H <- 1.9 + 0.27 * nrow(R)
ggsave(file.path(OUT, "figS_allmodels_forest.pdf"), p, width = 15, height = H, device = pdf_dev)
ggsave(file.path(OUT, "figS_allmodels_forest.png"), p, width = 15, height = H, dpi = 300, bg = "white", device = ragg::agg_png)
cat("y rows:", nrow(R), " height:", round(H, 1), "in\n")

## ---- Supplementary table: which models were taken forward to All of Us, and why ----
## From the ICD-pair slim-bundle manifest (primary outcome rec_def1 only; the >=2 / >=3
## sensitivity outcomes are listed in the methods). UK Biobank value = internal test set.
MAN <- read.csv(file.path(UKB_SETS$icd_pair$out, "models_slim", "manifest_slim.csv")) %>% filter(grepl("rec_def1$|_ag$", key))
EVK <- c(event1 = "First", event2 = "Second", event3 = "Third", event4 = "Fourth", eventAny = "Any stone")
TAB <- MAN %>% mutate(
  fam = case_when(grepl("_ag$", key) ~ "Recurrent-event", grepl("eventAny", outcome) ~ "Any-event", TRUE ~ "Per-event"),
  stone = ifelse(fam == "Recurrent-event", "All (recurrent events)", unname(EVK[sub("^from_(event[0-9A-Za-z]+)_rec_def1$", "\\1", outcome)])),
  model_lab = paste0(MODEL[model], FS[label]),
  reason = case_when(
    fam == "Per-event" & label == "clinical" ~ "Clinical-only comparator at the first stone",
    fam == "Per-event" & grepl("event4", outcome) ~ "Same rule; UK Biobank test set had only 25 participants at this stone (too few events to report)",
    fam == "Per-event" ~ "Highest UK Biobank test AUC of the all-features models (LR, RF, XGBoost) at this stone",
    fam == "Any-event" ~ "All three learners exported, with and without PRS",
    model == "pwp_gt" ~ "Pre-specified primary model (exported regardless of rank)",
    TRUE ~ "One of the two best eligible models on UK Biobank 5-y C-index in its feature set (RSF ineligible)"),
  ukb = sprintf("%s %.2f (%.2f–%.2f)", ifelse(ukb_test_metric == "AUC", "AUC", "5-y C"), ukb_test_value, ukb_test_lo, ukb_test_hi)) %>%
  mutate(fam = factor(fam, c("Per-event", "Any-event", "Recurrent-event")),
         stone = factor(stone, c(unname(EVK), "All (recurrent events)"))) %>%
  arrange(fam, stone, desc(ukb_test_value)) %>%
  transmute(`Model family` = fam, `Starting stone` = stone, Model = model_lab, `Reason taken forward` = reason,
            `UK Biobank internal test (95% CI)` = ukb)
write.csv(TAB, file.path(OUT, "figS_allmodels_export_table.csv"), row.names = FALSE)
print(TAB, right = FALSE)
