## ml_28_recurrent_calibration.R: UK Biobank calibration of the recurrent-event models, from the saved
## models (nothing is refitted).
##
## Models: PWP-GT +/- PRS (primary = + PRS), PWP-TT +/- PRS, XGBoost-Cox +/- PRS, DeepSurv +/- PRS,
## comprehensive ("all_portable") predictor set.
##
## Prediction: 5-year risk of >= 1 further stone from the start of each interval.
##   PWP-GT  1 - exp(-H0_s(5) exp(lp))                   (stratum-specific Breslow)
##   PWP-TT  1 - exp(-[H0_s(t0 + 5) - H0_s(t0)] exp(lp)) (total-time clock)
##   XGBoost-Cox / DeepSurv: Breslow baseline on gap time from the training risk scores (unstratified,
##           matching how the models were fitted); XGBoost returns exp(margin), DeepSurv the log-risk.
## Outcome: >= 1 further stone within 5 years, IPCW-weighted (.interval_labels: reverse KM per starting
## stone, events beyond the 4th pooled; unlabelled = 0).
##
## STEP 1  test split, as is: O/E, calibration-in-the-large (intercept with logit p as offset),
##         calibration slope; overall and by stone (1/2/3/4+); decile curves; participant-clustered
##         bootstrap (B = 200).
## STEP 2  recalibration fitted on the calibration split: logit P = alpha_s + beta * logit(p_hat), an
##         intercept per stone stratum (a stratum with < 20 events is merged into the one below) and a
##         common slope, IPCW-weighted; frozen, applied to the test split, STEP 1 repeated.
## STEP 3  count-scale calibration (PWP-GT and PWP-TT +/- PRS; Bonnett et al., Diagn Progn Res
##         2025;9:6), with their prediction bias, RMSPE and MAPE among participants followed to the
##         horizon: expected number of further stones over 5 and 10 years from each test participant's
##         first test interval, by Monte Carlo through the stratum-specific baselines (covariates held
##         at their starting values; stratum advances 1 -> 2 -> ...), against the observed
##         Nelson-Aalen mean cumulative function; by decile of predicted count and by primary tier;
##         bootstrap B = 200.
## DCA     test split, as is and recalibrated, with the EAU comparators.
## Discrimination is unchanged by recalibration and is not recomputed here.

.rc_keys <- function(registry) {
  k <- as.vector(outer(c("pwp_gt", "pwp_tt", "xgb_ag", "deepsurv"),
                       c("all_portable", "all_portable_prs"), paste, sep = "_"))
  intersect(paste0(k, "_ag"), names(registry))
}
.rc_label <- function(k) {
  base <- c(pwp_gt = "PWP gap-time", pwp_tt = "PWP total-time", xgb_ag = "XGBoost-Cox",
            deepsurv = "DeepSurv")[sub("_all_portable.*$", "", k)]
  paste0(base, if (grepl("_prs_ag$", k)) " + PRS" else "")
}
.rc_stone <- function(x) factor(ifelse(as.integer(x) >= 4L, "4+", as.character(as.integer(x))),
                                levels = c("1", "2", "3", "4+"))
.rc_clip <- function(p) pmin(pmax(p, 1e-6), 1 - 1e-6)

## --- per-split scored frame for one cell ------------------------------------
.rc_frames <- function(entry, clean_df, ag_df) {
  cell <- load_cell(entry, clean_df, ag_df)
  tf <- function(idx) cell$recipe$transform(cell$res$recipe_state,
                                            cell$df[idx, , drop = FALSE], in_training = FALSE)
  list(fit = cell$res$final_fit, train = tf(cell$splits$train_idx),
       cal = tf(cell$splits$cal_idx), test = tf(cell$splits$test_idx))
}

## stratum-specific uncentred Breslow cumulative hazard as step functions
.rc_basehaz <- function(cox) {
  bh <- survival::basehaz(cox, centered = FALSE)
  if (!"strata" %in% names(bh)) bh$strata <- factor("1")
  bh$s <- as.integer(sub("^[^=]*=", "", as.character(bh$strata)))
  split(bh[, c("time", "hazard")], bh$s)
}
.rc_H <- function(tab, t) {                    # H0 at times t from one stratum's table
  if (is.null(tab) || !nrow(tab)) return(rep(0, length(t)))
  i <- findInterval(t, tab$time); out <- numeric(length(t))
  out[i > 0] <- tab$hazard[i[i > 0]]; out
}
.rc_Hs <- function(bhl, s, t) {                 # vectorised over rows with stratum s
  out <- numeric(length(t)); smax <- max(as.integer(names(bhl)))
  for (k in unique(s)) { i <- which(s == k)
    out[i] <- .rc_H(bhl[[as.character(min(k, smax))]], t[i]) }
  out
}

## 5-year (H-year) risk of the next stone on a frame
.rc_risk <- function(fr, newdata, H = cfg$FOLLOW_UP_YRS) {
  fit <- fr$fit; kind <- fit$kind
  if (kind %in% c("pwp_gt", "pwp_tt")) {
    bhl <- .rc_basehaz(fit$model); lp <- .pwp_lp(fit$model, newdata)
    s <- as.integer(newdata$from_event_num)
    dH <- if (kind == "pwp_gt") .rc_Hs(bhl, s, rep(H, nrow(newdata))) else
      .rc_Hs(bhl, s, newdata$tstart + H) - .rc_Hs(bhl, s, newdata$tstart)
    return(.rc_clip(1 - exp(-pmax(dH, 0) * exp(lp))))
  }
  rel <- function(d) { sc <- as.numeric(fit$predict_risk(d))
    if (kind == "deepsurv") exp(sc) else sc }
  r_tr <- rel(fr$train); gap <- pmax(fr$train$tstop - fr$train$tstart, 1e-6)
  ok <- is.finite(r_tr) & r_tr > 0; gap <- gap[ok]; ev <- fr$train$event[ok]; r_tr <- r_tr[ok]
  o <- order(gap); gap <- gap[o]; ev <- ev[o]; r_tr <- r_tr[o]
  atrisk <- rev(cumsum(rev(r_tr)))                     # sum of r over gap_j >= gap_i
  tt <- gap[ev == 1L]; dh <- 1 / atrisk[ev == 1L]       # Breslow increments (ties: per row)
  H0 <- sum(dh[tt <= H])
  .rc_clip(1 - exp(-H0 * rel(newdata)))
}

## --- calibration measures ----------------------------------------------------
.rc_cal1 <- function(p, y, w) {
  ok <- is.finite(p) & !is.na(y) & is.finite(w) & w > 0
  p <- .rc_clip(p[ok]); y <- y[ok]; w <- w[ok]
  if (sum(y == 1L) < 5L || sum(y == 0L) < 5L) return(c(O = NA, E = NA, OE = NA, citl = NA, slope = NA))
  lp <- stats::qlogis(p); W <- w / mean(w)
  citl  <- tryCatch(stats::coef(stats::glm(y ~ 1, offset = lp, weights = W,
                                           family = stats::quasibinomial()))[[1]], error = function(e) NA)
  slope <- tryCatch(stats::coef(stats::glm(y ~ lp, weights = W,
                                           family = stats::quasibinomial()))[[2]], error = function(e) NA)
  O <- sum(w * y) / sum(w); E <- sum(w * p) / sum(w)
  c(O = O, E = E, OE = O / E, citl = citl, slope = slope)
}
.rc_cal_all <- function(p, y, w, stone) {
  g <- c(list(All = rep(TRUE, length(p))),
         stats::setNames(lapply(levels(stone), function(s) stone == s), paste0("Stone ", levels(stone))))
  unlist(lapply(names(g), function(n) {
    v <- .rc_cal1(p[g[[n]]], y[g[[n]]], w[g[[n]]]); stats::setNames(v, paste(n, names(v), sep = "|")) }))
}
.rc_deciles <- function(p, y, w, brk = NULL) {
  ok <- is.finite(p) & !is.na(y) & w > 0
  if (is.null(brk)) brk <- unique(stats::quantile(p[ok], seq(0, 1, 0.1), names = FALSE))
  d <- cut(p, brk, include.lowest = TRUE, labels = FALSE)
  vapply(seq_len(length(brk) - 1L), function(k) { i <- ok & d %in% k
    if (!any(i)) return(c(NA, NA)) ; c(sum(w[i] * p[i]) / sum(w[i]), sum(w[i] * y[i]) / sum(w[i])) },
    numeric(2)) |> t() |> `colnames<-`(c("pred", "obs")) |> cbind(brk = list(brk)[[1]][-1])
}

## bootstrap: participant-clustered; returns est / lo / hi per metric name
.rc_boot <- function(pid, B, fun) {
  est <- fun(seq_along(pid))
  idx <- split(seq_along(pid), pid); ids <- names(idx)
  bs <- vapply(seq_len(B), function(b) {
    r <- unlist(idx[sample(ids, length(ids), replace = TRUE)], use.names = FALSE)
    out <- tryCatch(fun(r), error = function(e) rep(NA_real_, length(est)))
    if (length(out) != length(est)) rep(NA_real_, length(est)) else out
  }, numeric(length(est)))
  if (is.null(dim(bs))) bs <- matrix(bs, nrow = 1)
  data.frame(metric = names(est), est = unname(est),
             lo = apply(bs, 1, stats::quantile, 0.025, na.rm = TRUE),
             hi = apply(bs, 1, stats::quantile, 0.975, na.rm = TRUE), row.names = NULL)
}

## --- STEP 2: recalibration fitted on the calibration split -------------------
.rc_strata_map <- function(stone, y, w, min_ev = 20L) {
  lv <- levels(stone); ev <- vapply(lv, function(s) sum(y[stone == s & w > 0] == 1L, na.rm = TRUE), 0)
  map <- stats::setNames(lv, lv)
  for (i in rev(seq_along(lv))[-length(lv)]) if (ev[[i]] < min_ev) {
    tgt <- map[[lv[i - 1L]]]; map[map == map[[lv[i]]]] <- tgt
    ev[[i - 1L]] <- ev[[i - 1L]] + ev[[i]] }
  map
}
.rc_recal_fit <- function(p, y, w, stone) {
  ok <- is.finite(p) & !is.na(y) & w > 0
  map <- .rc_strata_map(stone[ok], y[ok], w[ok])
  d <- data.frame(y = y[ok], lp = stats::qlogis(.rc_clip(p[ok])),
                  s = factor(map[as.character(stone[ok])], levels = unique(map)), W = w[ok] / mean(w[ok]))
  f <- if (nlevels(d$s) > 1) stats::glm(y ~ 0 + s + lp, weights = W, data = d, family = stats::quasibinomial())
       else stats::glm(y ~ lp, weights = W, data = d, family = stats::quasibinomial())
  cf <- stats::coef(f)
  list(map = map, slope = cf[["lp"]],
       alpha = if (nlevels(d$s) > 1) stats::setNames(cf[paste0("s", levels(d$s))], levels(d$s))
               else stats::setNames(cf[["(Intercept)"]], levels(d$s)[1]),
       n_events = tapply(d$y, d$s, sum))
}
.rc_recal_apply <- function(rc, p, stone) {
  a <- rc$alpha[rc$map[as.character(stone)]]
  .rc_clip(stats::plogis(a + rc$slope * stats::qlogis(.rc_clip(p))))
}

## --- STEP 3: count scale (PWP gap-time and total-time) -------------------------
## Expected number of further stones within each horizon of the start, by Monte Carlo
## (inverse cumulative-hazard sampling, Bender et al. 2005). Each simulated stone
## moves the path to the next stratum; covariates are held at their starting values.
##   gap   (PWP-GT): the clock restarts at each stone; next gap g solves H0_s(g) = E/exp(lp)
##   total (PWP-TT): one clock from the first stone; next time T > t solves
##                   H0_s(T) - H0_s(t) = E/exp(lp)
.rc_expected_count <- function(cox, start_df, horizons = c(5, 10), M = 1000L, seed = 28L,
                               scale = c("gap", "total")) {
  scale <- match.arg(scale); set.seed(seed)
  bhl <- .rc_basehaz(cox); smax <- max(as.integer(names(bhl)))
  lp <- .pwp_lp(cox, start_df); s0 <- as.integer(start_df$from_event_num)
  t00 <- if (scale == "total") start_df$tstart else rep(0, nrow(start_df))
  Tmax <- max(horizons)
  vapply(seq_len(nrow(start_df)), function(i) {
    t <- rep(t00[i], M); s <- rep(s0[i], M); alive <- rep(TRUE, M)
    cnt <- matrix(0L, M, length(horizons))
    while (any(alive)) {
      j <- which(alive); target <- stats::rexp(length(j)) / exp(lp[i])
      tn <- rep(Inf, length(j))
      for (k in unique(s[j])) { jj <- which(s[j] == k); tab <- bhl[[as.character(min(k, smax))]]
        if (is.null(tab) || !nrow(tab)) next
        if (scale == "gap") {
          pos <- findInterval(target[jj], c(0, tab$hazard), left.open = TRUE)   # first time H0 >= target
          hit <- pos <= nrow(tab); tn[jj[hit]] <- t[j][jj[hit]] + tab$time[pos[hit]]
        } else {
          tgt <- .rc_H(tab, t[j][jj]) + target[jj]
          pos <- findInterval(tgt, c(0, tab$hazard), left.open = TRUE)
          hit <- pos <= nrow(tab); tn[jj[hit]] <- tab$time[pos[hit]]
        }
      }
      for (h in seq_along(horizons)) cnt[j, h] <- cnt[j, h] + as.integer(tn - t00[i] <= horizons[h])
      t[j] <- tn; s[j] <- s[j] + 1L
      alive[j] <- is.finite(tn) & tn - t00[i] <= Tmax
    }
    colMeans(cnt)
  }, numeric(length(horizons))) |> t() |> `colnames<-`(paste0("exp_", horizons, "y"))
}
## observed mean cumulative function at each horizon (Nelson-Aalen, recurrent events)
.rc_mcf_at <- function(ev_t, fu_end, n_pid, horizons) {
  ut <- sort(unique(ev_t))
  d <- as.numeric(table(factor(ev_t, levels = ut)))
  Y <- vapply(ut, function(u) sum(fu_end >= u), 0)
  inc <- ifelse(Y > 0, d / Y, 0)
  vapply(horizons, function(h) sum(inc[ut <= h]), 0)
}

## =============================================================================
## Driver
## =============================================================================
recurrent_calibration_ukb <- function(registry, clean_df, ag_df, B = 200L, H = cfg$FOLLOW_UP_YRS,
                                      pts = seq(0.01, 0.60, by = 0.01), count_horizons = c(5, 10),
                                      count_M = 1000L, seed = 28L) {
  suppressMessages(library(ggplot2))
  keys <- .rc_keys(registry)
  vlog("recurrent calibration: ", length(keys), " cells: ", paste(keys, collapse = ", "), level = "ok")
  met <- list(); dec <- list(); coefs <- list(); dca <- list(); cnt <- list(); cntg <- list()
  base_rows <- NULL; y_t <- NULL; w_t <- NULL
  for (k in keys) {
    vlog("  ", k)
    fr <- .rc_frames(registry[[k]], clean_df, ag_df)
    if (is.null(fr$fit$model) && !fr$fit$kind %in% c("xgb_ag", "deepsurv")) next
    lab_c <- .interval_labels(fr$cal); lab_t <- .interval_labels(fr$test)
    p_c <- .rc_risk(fr, fr$cal, H); p_t <- .rc_risk(fr, fr$test, H)
    st_c <- .rc_stone(fr$cal$from_event_num); st_t <- .rc_stone(fr$test$from_event_num)
    rc <- .rc_recal_fit(p_c, lab_c$y, lab_c$w, st_c)
    p_r <- .rc_recal_apply(rc, p_t, st_t)
    coefs[[k]] <- data.frame(model = k, label = .rc_label(k), stratum = names(rc$alpha),
                             alpha = unname(rc$alpha), slope = rc$slope,
                             cal_events = as.numeric(rc$n_events[names(rc$alpha)]),
                             stones_in_stratum = vapply(names(rc$alpha), function(a)
                               paste(names(rc$map)[rc$map == a], collapse = "/"), ""))
    pid <- as.character(fr$test$participant_id); y <- lab_t$y; w <- lab_t$w
    for (ver in c("as is", "recalibrated")) {
      p <- if (ver == "as is") p_t else p_r
      set.seed(seed)
      bt <- .rc_boot(pid, B, function(r) .rc_cal_all(p[r], y[r], w[r], st_t[r]))
      bt$group <- sub("\\|.*$", "", bt$metric); bt$metric <- sub("^.*\\|", "", bt$metric)
      ok <- !is.na(y) & w > 0
      bt$n_intervals <- vapply(bt$group, function(g) sum(ok & (g == "All" | paste0("Stone ", st_t) == g)), 0)
      bt$n_events <- vapply(bt$group, function(g) sum(ok & y == 1L & (g == "All" | paste0("Stone ", st_t) == g)), 0)
      met[[paste(k, ver)]] <- cbind(model = k, label = .rc_label(k), version = ver, bt)
      dd <- .rc_deciles(p, y, w); brk <- c(-Inf, dd[, "brk"])
      set.seed(seed)
      db <- .rc_boot(pid, B, function(r) { x <- .rc_deciles(p[r], y[r], w[r], brk = c(0, dd[, "brk"]))
        stats::setNames(x[, "obs"], paste0("d", seq_len(nrow(x)))) })
      dec[[paste(k, ver)]] <- data.frame(model = k, label = .rc_label(k), version = ver,
                                         decile = seq_len(nrow(dd)), pred = dd[, "pred"], obs = dd[, "obs"],
                                         obs_lo = db$lo, obs_hi = db$hi)
      dca[[paste(k, ver)]] <- tibble::tibble(model = k, strategy = .rc_label(k), version = ver, pt = pts,
                                             nb = .net_benefit(p, y, pts, w), kind = "model")
    }
    if (is.null(base_rows)) { base_rows <- fr$test; y_t <- y; w_t <- w }

    ## STEP 3: count scale for the PWP models (Bonnett et al. 2025)
    if (fr$fit$kind %in% c("pwp_gt", "pwp_tt")) {
      te <- fr$test; te$participant_id <- as.character(te$participant_id)
      o <- order(te$participant_id, te$tstart)
      first <- te[o, ][!duplicated(te$participant_id[o]), ]
      ec <- .rc_expected_count(fr$fit$model, first, count_horizons, M = count_M, seed = seed,
                               scale = if (fr$fit$kind == "pwp_tt") "total" else "gap")
      t0 <- first$tstart[match(te$participant_id, first$participant_id)]
      evt <- (te$tstop - t0)[te$event == 1L & te$tstart >= t0]; evp <- te$participant_id[te$event == 1L & te$tstart >= t0]
      fu  <- tapply(te$tstop - t0, te$participant_id, max)[first$participant_id]
      grp_dec <- dplyr::ntile(ec[, 1], 10)
      tier <- NULL
      cf <- file.path(cfg$CACHE_DIR, "25_two_threshold_cuts.csv")
      if (file.exists(cf)) { cuts <- data.table::fread(cf)
        if (k %in% cuts$model) { cu <- cuts[cuts$model == k, ][1, ]
          sc <- as.numeric(fr$fit$predict_risk(first))
          tier <- ifelse(sc < cu$rule_out_cut, "Low", ifelse(sc >= cu$rule_in_cut, "High", "Intermediate")) } }
      pids <- first$participant_id
      ev_by <- split(evt, factor(evp, levels = pids))
      ## per-participant observed counts at each horizon, for Bonnett et al.'s measures
      ycnt <- vapply(count_horizons, function(h) vapply(ev_by, function(x) sum(x <= h), 0), numeric(length(pids)))
      if (is.null(dim(ycnt))) ycnt <- matrix(ycnt, ncol = length(count_horizons))
      one <- function(sel) {                    # sel: participant indices (may repeat)
        et <- unlist(ev_by[sel], use.names = FALSE)
        obs <- .rc_mcf_at(et, fu[sel], length(sel), count_horizons)
        prd <- colMeans(ec[sel, , drop = FALSE])
        ## Bonnett et al. 2025: prediction bias (predicted - observed), RMSPE and MAPE
        ## of per-participant counts, among participants followed for the whole horizon
        bon <- unlist(lapply(seq_along(count_horizons), function(hi) {
          cc <- sel[fu[sel] >= count_horizons[hi]]; dd <- ec[cc, hi] - ycnt[cc, hi]
          stats::setNames(c(mean(dd), sqrt(mean(dd^2)), mean(abs(dd)), length(cc)),
                          paste0(c("bias_", "rmspe_", "mape_", "ncomplete_"), count_horizons[hi], "y")) }))
        c(stats::setNames(obs, paste0("obs_", count_horizons, "y")),
          stats::setNames(prd, paste0("pred_", count_horizons, "y")),
          stats::setNames(obs / prd, paste0("OE_", count_horizons, "y")), bon)
      }
      grp_fun <- function(sel, g) unlist(lapply(sort(unique(g)), function(lv) {
        s <- sel[g[sel] == lv]; stats::setNames(one(s), paste(lv, names(one(s)), sep = "|")) }))
      set.seed(seed)
      bo <- .rc_boot(pids, B, function(r) one(r))
      bo$n_participants <- length(pids)
      bo$at_risk <- vapply(as.numeric(sub("^.*_([0-9]+)y$", "\\1", bo$metric)), function(h) sum(fu >= h), 0)
      cnt[[k]] <- cbind(model = k, label = .rc_label(k), group = "All", bo)
      for (gt in c("decile", if (!is.null(tier)) "tier")) {
        g <- if (gt == "decile") grp_dec else tier
        set.seed(seed)
        bg <- .rc_boot(pids, B, function(r) grp_fun(r, g))
        bg$level <- sub("\\|.*$", "", bg$metric); bg$metric <- sub("^.*\\|", "", bg$metric)
        bg$n_participants <- as.numeric(table(g)[bg$level])
        bg$at_risk <- mapply(function(lv, m) sum(fu[g == lv] >= as.numeric(sub("^.*_([0-9]+)y$", "\\1", m))),
                             bg$level, bg$metric)
        cntg[[paste(k, gt)]] <- cbind(model = k, label = .rc_label(k), grouping = gt, bg)
      }
    }
  }
  met <- do.call(rbind, met); dec <- do.call(rbind, dec); coefs <- do.call(rbind, coefs)
  cnt <- do.call(rbind, cnt); cntg <- do.call(rbind, cntg)

  ## DCA with comparators on the shared test intervals
  prev <- sum(w_t * y_t, na.rm = TRUE) / sum(w_t[!is.na(y_t)])
  dca <- dplyr::bind_rows(do.call(rbind, unname(dca)),   # a bare named list of tibbles is read as df-columns
    tibble::tibble(pt = pts, nb = prev - (1 - prev) * pts / (1 - pts), strategy = "Follow up all", kind = "default"),
    tibble::tibble(pt = pts, nb = 0, strategy = "Follow up none", kind = "default"),
    dplyr::mutate(.eau_dca_rows(base_rows, y_t, w_t, pts, clean_df), kind = "comparator"))

  ## suppress small groups in the count tables (< 20 at risk at the horizon)
  if (!is.null(cntg)) cntg[cntg$at_risk < 20, c("est", "lo", "hi")] <- NA

  od <- cfg$OUT_DIR
  utils::write.csv(met,   file.path(od, "recurrent_calibration_metrics.csv"), row.names = FALSE)
  utils::write.csv(dec,   file.path(od, "recurrent_calibration_deciles.csv"), row.names = FALSE)
  utils::write.csv(coefs, file.path(od, "recurrent_recalibration_coefficients.csv"), row.names = FALSE)
  utils::write.csv(dca,   file.path(od, "recurrent_dca.csv"), row.names = FALSE)
  if (!is.null(cnt))  utils::write.csv(cnt,  file.path(od, "recurrent_count_calibration.csv"), row.names = FALSE)
  if (!is.null(cntg)) utils::write.csv(cntg, file.path(od, "recurrent_count_calibration_groups.csv"), row.names = FALSE)

  ## ---- figures ----
  pcal <- ggplot(dec, aes(pred, obs)) +
    geom_abline(linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = obs_lo, ymax = obs_hi), width = 0, colour = "grey55", na.rm = TRUE) +
    geom_line(aes(colour = version), na.rm = TRUE) + geom_point(aes(colour = version), size = 1.4, na.rm = TRUE) +
    facet_wrap(~ label, ncol = 4) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    scale_colour_manual(values = c(`as is` = "#1b9e77", recalibrated = "#7570b3")) +
    labs(x = sprintf("Predicted %g-year risk of a further stone (decile mean)", H),
         y = "Observed (IPCW)", colour = NULL,
         title = "Calibration of the recurrent-event models, UK Biobank test split",
         subtitle = "Every interval; recalibration (intercept per stone + common slope) fitted on the calibration split") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  ggplot2::ggsave(file.path(od, "recurrent_calibration.pdf"), pcal, width = 11, height = 6.5)

  ## DCA: comparators + primary + the two other models with the best mean recalibrated NB at 5-30%
  rk <- dca |> dplyr::filter(kind == "model", version == "recalibrated", pt >= 0.05, pt <= 0.30) |>
    dplyr::group_by(model) |> dplyr::summarise(m = mean(nb, na.rm = TRUE), .groups = "drop") |>
    dplyr::arrange(dplyr::desc(m))
  show <- unique(c("pwp_gt_all_portable_prs_ag", head(setdiff(rk$model, "pwp_gt_all_portable_prs_ag"), 2)))
  pdat <- dplyr::bind_rows(
    dplyr::filter(dca, kind != "model") |> dplyr::select(-dplyr::any_of("version")) |>
      tidyr::crossing(version = c("as is", "recalibrated")),
    dplyr::filter(dca, kind == "model", model %in% show))
  pd <- ggplot(pdat, aes(pt, nb, colour = strategy)) + geom_line(linewidth = 0.7, na.rm = TRUE) +
    facet_wrap(~ version) +
    coord_cartesian(xlim = c(0, 0.6), ylim = c(-0.05, max(pdat$nb, na.rm = TRUE) * 1.05)) +
    labs(x = sprintf("Threshold probability (%g-year risk of a further stone)", H), y = "Net benefit (IPCW)",
         colour = NULL, title = "Decision curves: recurrent-event models vs EAU, UK Biobank test split",
         subtitle = "A gain shared by every model mostly reflects stone count, not the model") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 3))
  ggplot2::ggsave(file.path(od, "recurrent_dca.pdf"), pd, width = 11, height = 5.5)

  if (!is.null(cntg)) {
    cg <- cntg |> dplyr::filter(grepl("^(obs|pred)_", metric)) |>
      dplyr::mutate(h = sub("^.*_", "", metric), what = sub("_.*$", "", metric)) |>
      tidyr::pivot_wider(id_cols = c(label, grouping, level, h), names_from = what, values_from = c(est, lo, hi))
    pc <- ggplot(cg, aes(est_pred, est_obs)) + geom_abline(linetype = "dashed", colour = "grey50") +
      geom_errorbar(aes(ymin = lo_obs, ymax = hi_obs), width = 0, colour = "grey55", na.rm = TRUE) +
      geom_point(aes(colour = grouping), na.rm = TRUE) + facet_grid(h ~ label) +
      labs(x = "Predicted mean number of further stones", y = "Observed (Nelson-Aalen MCF)", colour = NULL,
           title = "Count-scale calibration, PWP models, UK Biobank test split",
           subtitle = "From each participant's first test interval; covariates held at their starting values") +
      theme_bw(base_size = 10) + theme(legend.position = "bottom")
    ggplot2::ggsave(file.path(od, "recurrent_count_calibration.pdf"), pc, width = 9, height = 6.5)
  }
  vlog("recurrent calibration written to ", od, level = "ok")
  invisible(list(metrics = met, deciles = dec, coefs = coefs, dca = dca, count = cnt, count_groups = cntg))
}
