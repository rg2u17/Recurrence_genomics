## run_calibration_ci_ukb.R: calibration of every exported binary model on the UK Biobank test split, both
## definitions: calibration-in-the-large (offset glm), calibration slope and O/E (IPCW, quasibinomial), each with
## a participant-clustered bootstrap CI (B = 500, seed 42), and observed (IPCW) vs mean predicted risk by decile
## with bootstrap CIs. Same code and eligibility rule (>= 20 events and >= 20 non-events) as All of Us 07 cell 9c;
## UK Biobank bins are not suppressed. Reads outputs_<def>/models_slim/manifest_slim.csv and
## cache_<def>/11_predictions.rds; writes outputs_<def>/calibration_ci_ukb.csv and calibration_bins_ukb.csv.
##   Rscript R/run_calibration_ci_ukb.R   (from ukb/ml/, after step 5 for both definitions)
suppressPackageStartupMessages(library(dplyr))
B_CAL <- 500L
.cal <- function(y, p, w) {
  lp <- stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6)); ww <- w / mean(w)
  itl <- tryCatch(unname(coef(stats::glm(y ~ 1, offset = lp, weights = ww, family = quasibinomial))[1]),
                  error = function(e) NA_real_)
  slp <- tryCatch(unname(coef(stats::glm(y ~ lp, weights = ww, family = quasibinomial))[2]),
                  error = function(e) NA_real_)
  c(itl, slp, sum(w * y) / sum(w * p))
}
for (s in c("icd_pair", "original")) {
  man <- read.csv(sprintf("outputs_%s/models_slim/manifest_slim.csv", s)) %>% filter(is_binary)
  pr  <- readRDS(sprintf("cache_%s/11_predictions.rds", s)) %>%
    filter(kind == "binary", cohort == "UKB (MA PRS)", key %in% man$key)
  cal_rows <- list(); bin_rows <- list()
  for (k in intersect(man$key, unique(pr$key))) {
    d <- pr %>% filter(key == k) %>% transmute(participant_id, y, w = ipcw, pred, outcome)
    d <- d[!is.na(d$y) & is.finite(d$pred) & !is.na(d$w) & d$w > 0, ]
    if (nrow(d) < 30 || length(unique(d$y)) < 2 || sum(d$y) < 20 || sum(1 - d$y) < 20) {
      cat(s, k, ": skipped (", sum(d$y), "events )\n"); next }
    d$bin <- dplyr::ntile(d$pred, 10)
    binf <- function(r) vapply(1:10, function(b) { i <- r[d$bin[r] == b]
      if (!length(i)) NA_real_ else sum(d$w[i] * d$y[i]) / sum(d$w[i]) }, numeric(1))
    all_r <- seq_len(nrow(d))
    est <- c(.cal(d$y, d$pred, d$w), binf(all_r))
    idx <- split(all_r, as.character(d$participant_id)); n <- length(idx)
    set.seed(42)
    bt <- t(vapply(seq_len(B_CAL), function(b) {
      r <- unlist(idx[sample.int(n, n, replace = TRUE)], use.names = FALSE)
      c(.cal(d$y[r], d$pred[r], d$w[r]), binf(r)) }, numeric(13)))
    qq <- function(j) unname(stats::quantile(bt[, j], c(.025, .975), na.rm = TRUE))
    cal_rows[[k]] <- tibble::tibble(key = k, outcome = d$outcome[1], population = "UK Biobank test",
      n = nrow(d), n_participants = n, n_events = sum(d$y),
      observed = sum(d$w * d$y) / sum(d$w), mean_pred = sum(d$w * d$pred) / sum(d$w),
      citl = est[1], citl_lo = qq(1)[1], citl_hi = qq(1)[2],
      slope = est[2], slope_lo = qq(2)[1], slope_hi = qq(2)[2],
      oe = est[3], oe_lo = qq(3)[1], oe_hi = qq(3)[2])
    bin_rows[[k]] <- bind_rows(lapply(1:10, function(b) { i <- d$bin == b
      tibble::tibble(key = k, outcome = d$outcome[1], population = "UK Biobank test", bin = b,
        n = sum(i), n_pos = sum(d$y[i]), mean_pred = sum(d$w[i] * d$pred[i]) / sum(d$w[i]),
        observed = est[3 + b], obs_lo = qq(3 + b)[1], obs_hi = qq(3 + b)[2]) }))
  }
  ci <- bind_rows(cal_rows); bins <- bind_rows(bin_rows)
  write.csv(ci,   sprintf("outputs_%s/calibration_ci_ukb.csv", s), row.names = FALSE)
  write.csv(bins, sprintf("outputs_%s/calibration_bins_ukb.csv", s), row.names = FALSE)
  cat("\n==", s, "\n")
  print(as.data.frame(ci %>% select(key, n, n_events, observed, mean_pred, citl, slope, slope_lo, slope_hi, oe) %>%
                        mutate(across(where(is.numeric), ~ signif(.x, 3)))))
}
