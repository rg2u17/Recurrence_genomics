## ml_29_uno_cindex.R: the primary stratified C-index comparison with EAU (Harrell's C, with bootstrap CIs
## for the model and EAU C) and its sensitivity analysis using Uno's censoring-weighted C in place of
## Harrell's.
##
## Truncated Harrell's C depends on the censoring distribution; Uno's C weights each comparable pair by
## 1 / G(t)^2 (G = Kaplan-Meier of censoring), so its limit does not. All of Us has shorter, more heavily
## censored follow-up than UK Biobank, so this checks whether a difference between the cohorts is a
## censoring effect.
##
## Everything else is as in ml_25 primary_delta_cindex(): gap time, truncated at 5 y, stratified by
## stone number (beyond the 4th pooled), EAU-only PWP gap-time reference fitted on the same training
## participants, same test intervals, paired participant-clustered bootstrap (B = cfg$B_BOOT, seed
## cfg$SEED), primary tested alone, Holm across the rest. Harrell's C is recomputed on the same
## resamples so the two sit side by side. survival::concordance(timewt = "n/G2") is Uno's weighting.
##
## Diagnostic: G(5) = Kaplan-Meier probability of remaining uncensored 5 years after the start of an
## interval (overall and smallest stratum). Uno's weights are 1/G^2, so G(5) well below ~0.2 means a
## few late pairs dominate.
## Output (aggregate only): cfg$OUT_DIR/uno_delta_cindex.csv

cindex_5y_uno <- function(df, pred_risk, horizon = cfg$FOLLOW_UP_YRS %||% 5, max_stratum = 4L,
                          timewt = "n/G2") {
  ok <- is.finite(pred_risk) & is.finite(df$tstart) & is.finite(df$tstop) &
        df$tstop > df$tstart & !is.na(df$event)
  if (sum(ok) < 50L) return(NA_real_)
  gap <- (df$tstop - df$tstart)[ok]; ev <- as.integer(df$event[ok]); pr <- pred_risk[ok]
  st  <- if ("from_event_num" %in% names(df))
           pmin(as.integer(df$from_event_num[ok]), max_stratum) else rep(1L, sum(ok))
  fit <- tryCatch(survival::concordance(survival::Surv(gap, ev) ~ pr + strata(st),
                                        reverse = TRUE, ymax = horizon, timewt = timewt),
                  error = function(e) NULL)
  if (is.null(fit)) NA_real_ else as.numeric(fit$concordance)
}

## KM probability of remaining uncensored at the horizon (censoring = event 0)
.uno_G <- function(d, horizon = cfg$FOLLOW_UP_YRS %||% 5, max_stratum = 4L) {
  gap <- d$tstop - d$tstart; cen <- 1L - as.integer(d$event)
  st  <- pmin(as.integer(d$from_event_num), max_stratum)
  g1  <- function(i) { f <- survival::survfit(survival::Surv(gap[i], cen[i]) ~ 1)
    s <- summary(f, times = horizon, extend = TRUE)$surv; if (length(s)) s else NA_real_ }
  c(G5_all = g1(seq_along(gap)),
    G5_min_stratum = suppressWarnings(min(vapply(split(seq_along(gap), st), g1, numeric(1)), na.rm = TRUE)))
}

uno_delta_cindex <- function(registry, clean_df, ag_df, keys = NULL,
                             primary_key = "pwp_gt_all_portable_prs_ag", B = cfg$B_BOOT) {
  ag_keys <- names(registry)[vapply(registry, function(e) !identical(e$kind, "binary") &&
                                      identical(e$outcome, "ag"), logical(1))]
  if (!is.null(keys)) ag_keys <- intersect(ag_keys, keys)
  q <- function(x) unname(stats::quantile(x, c(.025, .975), na.rm = TRUE))
  rows <- list()
  for (k in ag_keys) {
    vlog("Uno dC: ", k)
    s <- tryCatch(.ag_scores(registry[[k]], clean_df, ag_df, "test"), error = function(e) NULL)
    if (is.null(s) || !any(is.finite(s$pred))) next
    ok <- is.finite(s$pred); d <- s$df[ok, , drop = FALSE]; pm <- s$pred[ok]
    pr <- tryCatch(.eau_reference_lp(s$train_pids, d, clean_df, ag_df), error = function(e) NULL)
    if (is.null(pr)) next
    keep <- is.finite(pr); d <- d[keep, , drop = FALSE]; pm <- pm[keep]; pr <- pr[keep]
    four <- function(dd, a, b) c(cindex_5y(dd, a), cindex_5y(dd, b),
                                 cindex_5y_uno(dd, a), cindex_5y_uno(dd, b))
    est <- four(d, pm, pr)
    idx <- split(seq_len(nrow(d)), as.character(d$participant_id)); n <- length(idx)
    set.seed(cfg$SEED)
    bt <- t(vapply(seq_len(B), function(b) {
      r <- unlist(idx[sample.int(n, n, replace = TRUE)], use.names = FALSE)
      four(d[r, , drop = FALSE], pm[r], pr[r])
    }, numeric(4)))
    dh <- bt[, 1] - bt[, 2]; du <- bt[, 3] - bt[, 4]
    g <- .uno_G(d)
    rows[[k]] <- tibble::tibble(
      key = k, model = registry[[k]]$model, label = registry[[k]]$label,
      primary = identical(k, primary_key),
      n_participants = n, n_intervals = nrow(d), n_events = sum(d$event == 1L, na.rm = TRUE),
      G5_all = g[["G5_all"]], G5_min_stratum = g[["G5_min_stratum"]],
      C_harrell_model = est[1], C_harrell_model_lo = q(bt[, 1])[1], C_harrell_model_hi = q(bt[, 1])[2],
      C_harrell_eau = est[2], C_harrell_eau_lo = q(bt[, 2])[1], C_harrell_eau_hi = q(bt[, 2])[2],
      delta_harrell = est[1] - est[2], delta_harrell_lo = q(dh)[1], delta_harrell_hi = q(dh)[2],
      p_harrell = .p_boot(dh),
      C_uno_model = est[3], C_uno_model_lo = q(bt[, 3])[1], C_uno_model_hi = q(bt[, 3])[2],
      C_uno_eau = est[4], C_uno_eau_lo = q(bt[, 4])[1], C_uno_eau_hi = q(bt[, 4])[2],
      delta_uno = est[3] - est[4], delta_uno_lo = q(du)[1], delta_uno_hi = q(du)[2],
      p_uno = .p_boot(du))
  }
  out <- dplyr::bind_rows(rows)
  if (!nrow(out)) return(out)
  out$p_uno_holm <- out$p_uno; out$p_harrell_holm <- out$p_harrell
  sec <- !out$primary
  if (any(sec)) {
    out$p_uno_holm[sec]     <- stats::p.adjust(out$p_uno[sec], "holm")
    out$p_harrell_holm[sec] <- stats::p.adjust(out$p_harrell[sec], "holm")
  }
  out <- dplyr::arrange(out, dplyr::desc(primary), dplyr::desc(delta_uno))
  data.table::fwrite(out, file.path(cfg$OUT_DIR, "uno_delta_cindex.csv"))
  out
}
