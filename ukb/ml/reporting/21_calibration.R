## 21_calibration.R: calibration figure, one recurrence definition, from aggregate results only.
## Rows = the endpoint categories of the discrimination figure with their model:
##   First stone : logistic regression, all features (per-event model)
##   Any stone   : logistic regression, all features (any-event model, pooled rows)
##   Recurrent   : PWP gap-time + PRS, 5-y risk of the next stone (intervals)
## Columns: UK Biobank internal test | All of Us (UK Biobank model as is).
## Points = deciles of predicted risk: mean predicted vs observed (IPCW) risk, 95% CI (participant-clustered
## bootstrap). Box = calibration-in-the-large, slope, O/E (95% CI).
## Reads outputs_<def>/calibration_{ci,bins}_ukb.csv (R/run_calibration_ci_ukb.R),
## outputs_<def>/recurrent_calibration_{metrics,deciles}.csv (ml_28); aou_results/<model set>/
## aou_calibration_{ci,bins} exports (07 cell 9c; deciles with < 20 events or non-events suppressed) and
## aou_recurrent_calibration{,_bins} exports (07 cell 10g; no decile CIs exported).
## Writes fig3_calibration.{pdf,png}, fig3_calibration_metrics.csv, fig3_calibration_bins.csv (ICD-pair) or
## figS_calibration_original.* (original definition) to report/.
## Run from ukb/ml/: Rscript reporting/21_calibration.R  (ICD-pair; FIG_SET=original for the original definition)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(ggh4x) })
source("reporting/config_local.R")
OUT <- REPORT_DIR
SET <- Sys.getenv("FIG_SET", "icd_pair"); stopifnot(SET %in% c("icd_pair", "original"))
DEF <- c(icd_pair = "ICD-pair definition", original = "original definition")[[SET]]
STEM <- if (SET == "icd_pair") "fig3_calibration" else "figS_calibration_original"
A   <- file.path("aou_results", AOU_MODEL_SETS[[SET]])
U   <- UKB_SETS[[SET]]$out
POP <- "all ancestries"
pdf_dev <- function(filename, width, height, ...) grDevices::quartz(file = filename, type = "pdf", width = width, height = height)
ar  <- function(f) read.csv(file.path(A, sprintf("%s__%s.csv", f, AOU_MODEL_SETS[[SET]])))

ROW <- c(first = "First stone\n(logistic regression)", any = "Any stone, pooled\n(logistic regression)",
         rec = "Recurrent event\n(PWP gap-time + PRS)")
COL <- c(ukb = "UK Biobank (internal test)", aou = "All of Us (UK Biobank model as is)")
KEY <- c(first = "glm_all_portable_from_event1_rec_def1", any = "glm_all_portable_from_eventAny_rec_def1")
PK  <- "pwp_gt_all_portable_prs_ag"

## binary rows
bu <- read.csv(file.path(U, "calibration_bins_ukb.csv")) %>% mutate(col = "ukb")
cu <- read.csv(file.path(U, "calibration_ci_ukb.csv"))   %>% mutate(col = "ukb")
ba <- ar("aou_calibration_bins") %>% filter(population == POP) %>% mutate(col = "aou")
ca <- ar("aou_calibration_ci")   %>% filter(population == POP) %>% mutate(col = "aou")
rowof <- function(k) names(KEY)[match(k, KEY)]
BIN <- bind_rows(bu, ba) %>% filter(key %in% KEY) %>%
  transmute(row = rowof(key), col, bin, pred = mean_pred, obs = observed, lo = obs_lo, hi = obs_hi)
MET <- bind_rows(cu, ca) %>% filter(key %in% KEY) %>%
  transmute(row = rowof(key), col, citl, citl_lo, citl_hi, slope, slope_lo, slope_hi, oe, oe_lo, oe_hi)

## recurrent row
ru <- read.csv(file.path(U, "recurrent_calibration_deciles.csv")) %>% filter(model == PK, version == "as is") %>%
  transmute(row = "rec", col = "ukb", bin = decile, pred, obs, lo = obs_lo, hi = obs_hi)
ra <- ar("aou_recurrent_calibration_bins") %>% filter(key == PK, population == POP, level == "UKB model as is") %>%
  transmute(row = "rec", col = "aou", bin, pred = mean_pred, obs = observed, lo = NA_real_, hi = NA_real_)
mu <- read.csv(file.path(U, "recurrent_calibration_metrics.csv")) %>%
  filter(model == PK, version == "as is", group == "All", metric %in% c("citl", "slope", "OE")) %>%
  mutate(metric = tolower(metric)) %>% select(metric, est, lo, hi) %>%
  tidyr::pivot_wider(names_from = metric, values_from = c(est, lo, hi)) %>%
  transmute(row = "rec", col = "ukb", citl = est_citl, citl_lo = lo_citl, citl_hi = hi_citl,
            slope = est_slope, slope_lo = lo_slope, slope_hi = hi_slope, oe = est_oe, oe_lo = lo_oe, oe_hi = hi_oe)
ma <- ar("aou_recurrent_calibration") %>% filter(key == PK, population == POP, level == "UKB model as is", stratum == "all") %>%
  transmute(row = "rec", col = "aou", citl, citl_lo, citl_hi, slope, slope_lo, slope_hi, oe, oe_lo, oe_hi)

BIN <- bind_rows(BIN, ru, ra) %>% mutate(row = factor(ROW[row], ROW), col = factor(COL[col], COL))
MET <- bind_rows(MET, mu, ma) %>% mutate(row = factor(ROW[row], ROW), col = factor(COL[col], COL))
stopifnot(nrow(MET) == 6, all(table(BIN$row, BIN$col) == 10))
write.csv(MET %>% mutate(row = sub("\n", " ", row)), file.path(OUT, paste0(STEM, "_metrics.csv")), row.names = FALSE)
write.csv(BIN %>% mutate(row = sub("\n", " ", row)), file.path(OUT, paste0(STEM, "_bins.csv")), row.names = FALSE)

## panel limits: square, 0 to the largest value in the panel
LIM <- BIN %>% group_by(row, col) %>%
  summarise(m = max(c(pred, obs, hi), na.rm = TRUE), .groups = "drop") %>%
  mutate(m = pmin(1, ceiling(m * 1.08 * 20) / 20))
BL  <- bind_rows(LIM %>% mutate(x = 0, y = 0), LIM %>% mutate(x = m, y = m))
f2  <- function(e, l, h) sprintf("%.2f (%.2f to %.2f)", e, l, h)
LAB <- MET %>% left_join(LIM, by = c("row", "col")) %>%
  mutate(lab = paste0("Calibration-in-the-large ", f2(citl, citl_lo, citl_hi),
                      "\nCalibration slope ", f2(slope, slope_lo, slope_hi),
                      "\nObserved / expected ", f2(oe, oe_lo, oe_hi)),
         x = m * 0.98, y = m * 0.03)
SUP <- BIN %>% filter(is.na(obs)) %>% count(row, col) %>% left_join(LIM, by = c("row", "col")) %>%
  mutate(lab = sprintf("%d decile%s suppressed (< 20 events)", n, ifelse(n > 1, "s", "")), x = m * 0.98, y = m * 0.30)

CC <- c(`UK Biobank (internal test)` = "#1f78b4", `All of Us (UK Biobank model as is)` = "#d95f02")
p <- ggplot(BIN, aes(pred, obs, colour = col)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_blank(data = BL, aes(x, y), inherit.aes = FALSE) +
  geom_line(data = BIN %>% filter(!is.na(obs)), linewidth = 0.6, alpha = 0.6) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.5, na.rm = TRUE) +
  geom_point(size = 2.1, na.rm = TRUE) +
  geom_label(data = LAB, aes(x, y, label = lab), inherit.aes = FALSE, hjust = 1, vjust = 0, size = 2.9,
             fill = "white", label.size = 0, lineheight = 1.05) +
  geom_text(data = SUP, aes(x, y, label = lab), inherit.aes = FALSE, hjust = 1, size = 2.7, colour = "grey40",
            fontface = "italic") +
  facet_grid2(row ~ col, scales = "free", independent = "all") +
  scale_colour_manual(values = CC, guide = "none") +
  scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
  labs(x = "Predicted risk of recurrence within 5 years (decile mean)", y = "Observed risk (IPCW)",
       title = sprintf("Calibration (%s)", DEF)) +
  theme_bw(base_size = 12) +
  theme(aspect.ratio = 1, strip.text = element_text(face = "bold", size = 10.5), strip.background = element_rect(fill = "grey95"),
        panel.grid.minor = element_blank(), panel.spacing = unit(1.1, "lines"), plot.title = element_text(face = "bold", size = 15))
ggsave(file.path(OUT, paste0(STEM, ".pdf")), p, width = 9.5, height = 12.5, device = pdf_dev)
ggsave(file.path(OUT, paste0(STEM, ".png")), p, width = 9.5, height = 12.5, dpi = 300, bg = "white", device = ragg::agg_png)
print(as.data.frame(MET %>% mutate(row = sub("\n.*", "", row)) %>% mutate(across(where(is.numeric), ~ round(.x, 2)))), right = FALSE)
