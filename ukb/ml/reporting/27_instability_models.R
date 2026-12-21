## 27_instability_models.R: supplementary figures, prediction instability of the models in the main figures,
## UK Biobank held-out test split, one recurrence definition. One 2 x 2 figure per model (Riley & Collins 2023):
##   A prediction instability: refit vs original 5-y risk (hexbin of every test interval x refit) with the
##     2.5th/97.5th refit percentiles (binned means); B MAPE: each interval's mean |refit - original|;
##   C classification: share of refits placing the interval in another tier; D calibration: test-split decile
##     calibration curves, every refit.
## Models: first-stone and pooled any-stone logistic regression, PWP gap-time + PRS (bootstrap), pooled any-stone
## XGBoost + PRS and XGBoost-AG + PRS (out-of-bag); a model without plot data is left out.
## Reads cache_<def>/26_instability_plotdata_<key>.rds (R/run_instability_plotdata.R; participant level, read
## in-script only) and cache_<def>/26_instability_calibration_<key>.csv (R/run_instability.R).
## Writes figS_instability_<model>.{pdf,png} and figS_instability_summary.csv (ICD-pair) or
## figS_instability_original_* (original definition) to report/.
## Run from ukb/ml/: Rscript reporting/27_instability_models.R  (ICD-pair; FIG_SET=original for the original definition)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
source("reporting/config_local.R")
OUT  <- REPORT_DIR
SET  <- Sys.getenv("FIG_SET", "icd_pair"); stopifnot(SET %in% c("icd_pair", "original"))
DEF  <- c(icd_pair = "ICD-pair definition", original = "original definition")[[SET]]
CACHE <- UKB_SETS[[SET]]$cache
STEM <- if (SET == "icd_pair") "figS_instability" else "figS_instability_original"
pdf_dev <- function(filename, width, height, ...) grDevices::quartz(file = filename, type = "pdf", width = width, height = height)

KEY <- c(first   = "glm_all_portable_from_event1_rec_def1",
         any     = "glm_all_portable_from_eventAny_rec_def1",
         rec     = "pwp_gt_all_portable_prs_ag",
         any_xgb = "xgb_all_portable_prs_from_eventAny_rec_def1_oob",
         rec_xgb = "xgb_ag_all_portable_prs_ag_oob")
ROW <- c(first = "First stone\nlogistic regression", any = "Any stone, pooled\nlogistic regression",
         rec = "Recurrent event\nPWP gap-time + PRS", any_xgb = "Any stone, pooled\nXGBoost + PRS",
         rec_xgb = "Recurrent event\nXGBoost-AG + PRS")
## what was repeated in each refit (first caption line, per model)
REFIT <- c(first   = "Platt recalibration and the tier cut-offs",
           any     = "Platt recalibration and the tier cut-offs",
           rec     = "and the tier cut-offs",
           any_xgb = "5-fold hyperparameter tuning, Platt recalibration and the tier cut-offs",
           rec_xgb = "5-fold hyperparameter tuning, Platt recalibration and the tier cut-offs")
GCOL <- c(Low = "#1b9e77", Intermediate = "#e6a100", High = "#c0392b")   # as Fig 2
BLUE <- "#1f78b4"
pct  <- function(x) paste0(round(100 * x), "%")

th <- theme_bw(base_size = 10.5) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11),
        legend.position = "none", aspect.ratio = 1, plot.margin = margin(4, 6, 4, 6))

panels <- list(); summ <- list()
for (r in names(KEY)) {
  f <- file.path(CACHE, sprintf("26_instability_plotdata_%s.rds", KEY[[r]]))
  if (!file.exists(f)) { message("missing ", f, " -- row left blank"); next }
  pdx <- readRDS(f); per <- pdx$per
  cal <- read.csv(file.path(CACHE, sprintf("26_instability_calibration_%s.csv", KEY[[r]])))
  m   <- min(1, ceiling(max(c(per$hi, per$r0), na.rm = TRUE) * 1.05 * 20) / 20)
  top <- TRUE; bot <- TRUE     # every panel titled and labelled
  xl  <- if (bot) "Original model, 5-year risk" else NULL

  ## A: prediction instability. Red lines: mean of each interval's 2.5th / 97.5th
  ## refit percentile within 20 equal-count bins of original risk (no smoother,
  ## so the sparse top end is not extrapolated)
  bands <- per %>% mutate(bin = ntile(r0, 20)) %>% group_by(bin) %>%
    summarise(r0 = mean(r0), lo = mean(lo), hi = mean(hi), .groups = "drop")
  pa <- ggplot(pdx$long, aes(r0, r)) +
    geom_hex(bins = 60, aes(fill = after_stat(log10(count)))) +
    scale_fill_gradient(low = "#dbe9f6", high = "#08306b") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey30") +
    geom_line(data = bands, aes(r0, lo), inherit.aes = FALSE, colour = "#c0392b", linewidth = 0.7) +
    geom_line(data = bands, aes(r0, hi), inherit.aes = FALSE, colour = "#c0392b", linewidth = 0.7) +
    coord_cartesian(xlim = c(0, m), ylim = c(0, m), expand = FALSE) +
    scale_x_continuous(labels = pct) + scale_y_continuous(labels = pct) +
    labs(x = xl, y = "Refitted models, 5-year risk", title = if (top) "A  Prediction instability") + th

  ## B: MAPE
  pb <- ggplot(per, aes(r0, mape)) +
    geom_point(size = 0.5, alpha = 0.25, colour = BLUE) +
    geom_line(data = per %>% mutate(bin = ntile(r0, 20)) %>% group_by(bin) %>%   # binned mean, not loess:
                summarise(r0 = mean(r0), mape = mean(mape), .groups = "drop"),   # loess follows single outliers
              colour = "#c0392b", linewidth = 0.7) +
    coord_cartesian(xlim = c(0, m), ylim = c(0, NA), expand = FALSE) +
    scale_x_continuous(labels = pct) +
    scale_y_continuous(labels = function(x) sprintf("%.2f", x), expand = expansion(mult = c(0, 0.05))) +
    labs(x = xl, y = "MAPE", title = if (top) "B  Mean absolute prediction error") + th

  ## C: classification instability
  per$tier <- factor(names(GCOL)[per$tier0], names(GCOL))
  pc <- ggplot(per, aes(r0, moved, colour = tier)) +
    geom_hline(yintercept = 0.2, linetype = "dashed", colour = "grey40") +
    geom_point(size = 0.7, alpha = 0.45) +
    scale_colour_manual(values = GCOL, name = "Original tier", drop = FALSE) +
    coord_cartesian(xlim = c(0, m), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(labels = pct) + scale_y_continuous(labels = pct) +
    labs(x = xl, y = "Refits assigning a different tier", title = if (top) "C  Classification instability") +
    th + if (top) theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
                        legend.justification = c(1, 1), legend.background = element_rect(fill = alpha("white", 0.85)),
                        legend.key.size = unit(0.35, "cm"), legend.text = element_text(size = 8),
                        legend.title = element_text(size = 8.5)) else NULL
  if (top) pc <- pc + guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))

  ## D: calibration instability (test-split deciles)
  mc <- min(1, ceiling(stats::quantile(c(cal$pred, cal$obs), 0.995, na.rm = TRUE) * 1.05 * 20) / 20)
  pd <- ggplot(cal %>% filter(b > 0), aes(pred, obs, group = b)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey30") +
    geom_line(colour = "grey55", alpha = 0.12, linewidth = 0.35) +
    geom_line(data = cal %>% filter(b == 0), colour = "#c0392b", linewidth = 0.8) +
    coord_cartesian(xlim = c(0, mc), ylim = c(0, mc), expand = FALSE) +
    scale_x_continuous(labels = pct) + scale_y_continuous(labels = pct) +
    labs(x = if (bot) "Predicted 5-year risk (decile mean)" else NULL, y = "Observed (IPCW)",
         title = if (top) "D  Calibration instability") + th

  panels[[r]] <- list(pa, pb, pc, pd)
  summ[[r]] <- tibble(row = sub("\n", " ", ROW[[r]]), key = KEY[[r]], B = pdx$B, n_test_intervals = nrow(per),
                      mape = mean(per$mape), mean_width95 = mean(per$hi - per$lo),
                      pct_moved_gt20 = 100 * mean(per$moved > 0.2, na.rm = TRUE),
                      zero_preds = pdx$n_zero, n_preds = pdx$n_pred)
}
stopifnot(length(panels) > 0)
S <- bind_rows(summ); print(as.data.frame(S %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))), right = FALSE)
write.csv(S, file.path(OUT, paste0(STEM, "_summary.csv")), row.names = FALSE)

CAP_REST <- paste0("A: every test interval x refit (hexagons, darker = more); red lines, mean 2.5th and 97.5th refit percentiles\n",
              "in 20 equal-sized bins of original risk. B: red line, mean MAPE in the same bins. C: dashed line, 20% of refits. D: grey, refitted models; red, original model.")
for (r in names(panels)) {
  oob <- grepl("_oob$", KEY[[r]]); Br <- summ[[r]]$B
  CAP <- paste0("Model refitted in ", Br, " participant-level bootstrap resamples of the development data",
                if (oob) " (out-of-bag scheme, as recommended for tree models)" else "",
                ", repeating imputation,\n", REFIT[[r]], ". Held-out test split",
                if (oob) " (out of bag in every refit)" else "", ".\n", CAP_REST)
  p <- wrap_plots(panels[[r]], ncol = 2) +
    plot_annotation(
      title = sprintf("Prediction instability: %s", sub("\n", ", ", ROW[[r]])),
      subtitle = sprintf("UK Biobank held-out test split, %s", DEF),
      caption = CAP,
      theme = theme(plot.title = element_text(face = "bold", size = 14), plot.subtitle = element_text(size = 11, colour = "grey30"),
                    plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey25")))
  st <- paste0(STEM, "_", r)
  ggsave(file.path(OUT, paste0(st, ".pdf")), p, width = 9.5, height = 10.2, device = pdf_dev)
  ggsave(file.path(OUT, paste0(st, ".png")), p, width = 9.5, height = 10.2, dpi = 300, bg = "white", device = ragg::agg_png)
  cat("wrote", file.path(OUT, paste0(st, c(".pdf", ".png"))), "\n")
}
