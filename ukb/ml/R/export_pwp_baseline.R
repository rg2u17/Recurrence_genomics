## export_pwp_baseline.R: writes each PWP model's UK Biobank baseline cumulative hazard, by
## event-number stratum on a fixed time grid, to <cfg$OUT_DIR>/models_slim/pwp_baseline_cumhaz.csv.
## The slim bundles drop the coxph y and linear predictors, so 07_ml_external_validation uses this to
## turn a PWP score into an absolute risk:
##     gap time   : P(next stone within 5 y) = 1 - exp(-H0_s(5) * exp(lp))
##     total time : 1 - exp(-(H0_s(tstart + 5) - H0_s(tstart)) * exp(lp))
## lp is the bundle's predict_risk(), centred at fit$means, so the baseline is the hazard at those
## means. Aggregate only; strata with fewer than 20 UK Biobank events are not written.
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/export_pwp_baseline.R   (from ukb/ml/)

suppressMessages(library(survival))
`%||%` <- function(a, b) if (is.null(a)) b else a
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
FULL <- file.path(cfg$OUT_DIR, "models")
SLIM <- file.path(cfg$OUT_DIR, "models_slim")
KEYS <- c("pwp_gt_all_portable_prs_ag", "pwp_gt_all_portable_ag",
          "pwp_tt_all_portable_prs_ag", "pwp_tt_all_portable_ag")
GRID <- round(seq(0, 30, by = 0.05), 2)
MIN_EVENTS <- 20L

rows <- list()
for (k in KEYS) {
  b <- readRDS(file.path(FULL, paste0("model_", k, ".rds")))
  m <- b$fit$model
  sf <- survfit(m, se.fit = FALSE)                 # at fit$means = centred lp of 0
  st <- sub("^[^=]*=", "", names(sf$strata))
  sid <- rep(st, sf$strata)
  nev <- tapply(sf$n.event, sid, sum)
  for (s in st) {
    if (nev[[s]] < MIN_EVENTS) next
    i <- which(sid == s)
    H <- stats::stepfun(sf$time[i], c(0, -log(pmax(sf$surv[i], 1e-12))))
    rows[[paste(k, s)]] <- data.frame(key = k, scale = b$fit$scale %||% NA,
      stratum = as.integer(s), time = GRID, cumhaz = H(GRID),
      ukb_events = as.integer(nev[[s]]))
  }
  cat(sprintf("%-30s strata kept %d of %d | H0(5) strata 1-4: %s\n", k,
              sum(nev >= MIN_EVENTS), length(nev),
              paste(sprintf("%.3f", vapply(as.character(1:4), function(s)
                rows[[paste(k, s)]]$cumhaz[GRID == 5], numeric(1))), collapse = " ")))
}
out <- do.call(rbind, rows); rownames(out) <- NULL
write.csv(out, file.path(SLIM, "pwp_baseline_cumhaz.csv"), row.names = FALSE)
cat("wrote", file.path(SLIM, "pwp_baseline_cumhaz.csv"), ":", nrow(out), "rows\n")
