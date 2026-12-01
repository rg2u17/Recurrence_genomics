## ml_27_eau_head_to_head.R: each model against EAU high-risk status on the same rows.
## Called by R/run_eau_head_to_head_ukb.R (and by 07_ml_external_validation in All of Us).
##
## One panel = rows (participant x starting stone) with
##   y    >= 1 further stone within 5 years (0/1)
##   w    IPCW weight for that target
##   eau  EAU high risk (0/1)
##   pred model 5-year risk (ranking is all that matters for the matched analyses)
##   pred_recal  optional recalibrated risk (used for the threshold analyses)
##
## Four views, all IPCW-weighted, every model against EAU on the SAME rows:
##  1. Matched workload: the model follows up the same share of patients as EAU
##     flags (its top-q). Delta sensitivity = event NRI, delta specificity =
##     non-event NRI; recurrences caught per 1,000 at no extra follow-up.
##  2. Matched sensitivity: the model catches the same share of recurrences as
##     EAU. Follow-ups saved per 1,000.
##  3. Reclassification: EAU high/low x model flag (matched workload) -- n and
##     5-year recurrence risk in each cell.
##  4. Thresholds (15-30%): net benefit per 1,000 (model - EAU) and follow-ups
##     avoided per 1,000 against follow-up-all.
## Uncertainty: participant-clustered bootstrap (percentile CIs); the matched
## cut-offs are re-derived in every resample.
## Small cells: a reclassification cell with n, events or non-events in
## 1..(min_cell-1) is suppressed, as is a panel below min_cell events or non-events.

.h2h_wq <- function(x, w, prob) {            # weighted quantile (lower)
  o <- order(x); cw <- cumsum(w[o]) / sum(w); x[o][which(cw >= prob)[1]]
}
.h2h_m <- function(s, y, w) {
  W <- sum(w); tp <- sum(w * s * y); fp <- sum(w * s * (1 - y))
  fn <- sum(w * (1 - s) * y); tn <- sum(w * (1 - s) * (1 - y))
  c(flagged = (tp + fp) / W, sens = tp / (tp + fn), spec = tn / (tn + fp),
    ppv = tp / (tp + fp), npv = tn / (tn + fn),
    caught_per1000 = 1000 * tp / W, missed_per1000 = 1000 * fn / W,
    fu_per1000 = 1000 * (tp + fp) / W, fu_per_caught = (tp + fp) / tp)
}
.h2h_nb <- function(s, y, w, t) { W <- sum(w); sum(w * s * y) / W - sum(w * s * (1 - y)) / W * t / (1 - t) }

## flags for the two matched strategies
.h2h_flags <- function(d) {
  q  <- sum(d$w * d$eau) / sum(d$w)
  mw <- as.integer(d$pred >= .h2h_wq(d$pred, d$w, 1 - q))
  se <- sum(d$w * d$eau * d$y) / sum(d$w * d$y)
  o  <- order(-d$pred); cs <- cumsum((d$w * d$y)[o]) / sum(d$w * d$y)
  ms <- integer(nrow(d)); ms[o[seq_len(which(cs >= se - 1e-12)[1])]] <- 1L
  list(q = q, mw = mw, ms = ms)
}

## all point estimates for one panel x model (a named numeric vector)
.h2h_point <- function(d, pt) {
  f  <- .h2h_flags(d)
  e  <- .h2h_m(d$eau, d$y, d$w); mw <- .h2h_m(f$mw, d$y, d$w); ms <- .h2h_m(f$ms, d$y, d$w)
  prev <- sum(d$w * d$y) / sum(d$w)
  pr <- if (!is.null(d$pred_recal) && any(is.finite(d$pred_recal))) d$pred_recal else d$pred
  nb <- unlist(lapply(pt, function(t) {
    nb_e <- .h2h_nb(d$eau, d$y, d$w, t); nb_m <- .h2h_nb(as.integer(pr >= t), d$y, d$w, t)
    nb_all <- prev - (1 - prev) * t / (1 - t)
    stats::setNames(c(1000 * (nb_m - nb_e),
                      1000 * (nb_m - max(nb_all, 0)), 1000 * (nb_e - max(nb_all, 0)),
                      1000 * (nb_m - nb_all) * (1 - t) / t, 1000 * (nb_e - nb_all) * (1 - t) / t),
                    paste0(c("dnb_model_minus_eau", "gain_model", "gain_eau",
                             "fu_avoided_model", "fu_avoided_eau"), "_", round(100 * t))) }))
  c(prevalence = prev,
    stats::setNames(e,  paste0("eau_", names(e))),
    stats::setNames(mw, paste0("mw_",  names(mw))),
    stats::setNames(ms, paste0("ms_",  names(ms))),
    d_sens_mw = mw[["sens"]] - e[["sens"]], d_spec_mw = mw[["spec"]] - e[["spec"]],
    d_ppv_mw = mw[["ppv"]] - e[["ppv"]], d_caught_mw = mw[["caught_per1000"]] - e[["caught_per1000"]],
    d_fu_ms = e[["fu_per1000"]] - ms[["fu_per1000"]],
    d_fu_ms_pct = 100 * (e[["fu_per1000"]] - ms[["fu_per1000"]]) / e[["fu_per1000"]],
    nb)
}

## reclassification: EAU x model (matched workload)
.h2h_reclass <- function(d, min_cell) {
  f <- .h2h_flags(d)
  g <- expand.grid(eau = 1:0, model = 1:0)
  do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
    k <- d$eau == g$eau[i] & f$mw == g$model[i]
    n <- sum(k); ev <- sum(d$y[k] == 1); ne <- n - ev
    bad <- (n > 0 & n < min_cell) | (ev > 0 & ev < min_cell) | (ne > 0 & ne < min_cell)
    data.frame(eau = c("EAU low", "EAU high")[g$eau[i] + 1], model = c("Model low", "Model high")[g$model[i] + 1],
               n = if (bad) NA else n,
               pct_rows = if (bad) NA else 100 * sum(d$w[k]) / sum(d$w),
               risk5 = if (bad || n == 0) NA else 100 * sum(d$w[k] * d$y[k]) / sum(d$w[k]))
  }))
}

## the whole analysis for one panel x model; d has participant_id
eau_head_to_head <- function(d, B = 200L, pt = c(0.15, 0.20, 0.25, 0.30), min_cell = 20L, seed = 27L) {
  d <- d[is.finite(d$pred) & !is.na(d$y) & !is.na(d$eau) & is.finite(d$w) & d$w > 0, , drop = FALSE]
  if (sum(d$y == 1) < min_cell || sum(d$y == 0) < min_cell) return(NULL)
  est <- .h2h_point(d, pt)
  set.seed(seed)
  idx <- split(seq_len(nrow(d)), as.character(d$participant_id)); ids <- names(idx)
  bs <- t(vapply(seq_len(B), function(b) {
    r <- unlist(idx[sample(ids, length(ids), replace = TRUE)], use.names = FALSE)
    out <- tryCatch(.h2h_point(d[r, , drop = FALSE], pt), error = function(e) rep(NA_real_, length(est)))
    if (length(out) != length(est)) rep(NA_real_, length(est)) else out
  }, numeric(length(est))))
  list(metrics = data.frame(metric = names(est), est = unname(est),
                            lo = apply(bs, 2, stats::quantile, 0.025, na.rm = TRUE),
                            hi = apply(bs, 2, stats::quantile, 0.975, na.rm = TRUE),
                            n_rows = nrow(d), n_participants = length(ids), row.names = NULL),
       reclass = .h2h_reclass(d, min_cell))
}
