## =============================================================================
## ml_26_instability.R — individual prediction instability (Riley & Collins 2023):
## the complete development procedure (MICE, tuning, refit, Platt, cut-offs
## re-derived on validation) is repeated in B resamples of training participants.
## Inputs: registry, clean_df, ag_df. Outputs: per-refit RDS in
## cfg$CACHE_DIR/26_instability/<key>/ (participant-level), 26_instability_*.csv
## summaries and instability_*.pdf figures.
## method = "bootstrap" for regression cells, "oob" (out-of-bag bootstrap) for tree
## cells, following Carriero, van Dam et al. (arXiv 2610.33744): the plain bootstrap
## overstates instability for random forests. Resampling unit = participant; risk
## scale = predicted probability of >= 1 further stone within cfg$FOLLOW_UP_YRS.
## =============================================================================

.instab_dir <- function(key) file.path(cfg$CACHE_DIR, "26_instability", key)

## 5-year risk from a PWP coxph fit and its (centred) linear predictor.
## predict_risk() centres on fit$means, which is what basehaz(centered = TRUE)
## refers to, so H(t | x) = H0c_k(t) * exp(lp). An event number beyond the last
## stratum the fit saw takes the highest stratum it did see.
.risk_h <- function(fit, lp, from_event_num, H = cfg$FOLLOW_UP_YRS) {
  m  <- fit$model
  bh <- survival::basehaz(m, centered = TRUE)
  k  <- as.integer(sub("^.*=", "", as.character(bh$strata)))
  H0 <- vapply(split(seq_len(nrow(bh)), k), function(i) {
    j <- i[bh$time[i] <= H]; if (length(j)) max(bh$hazard[j]) else 0 }, numeric(1))
  ks <- as.integer(names(H0))
  kk <- vapply(as.integer(from_event_num), function(e) {
    s <- ks[ks <= e]; if (length(s)) max(s) else min(ks) }, integer(1))
  1 - exp(-H0[as.character(kk)] * exp(lp))
}

## 5-year risk from a recurrent-event learner with no baseline hazard of its own
## (xgboost survival:cox, which predicts the hazard ratio exp(margin)): Breslow
## baseline estimated on the refit's own training rows, on the same gap-time,
## UNstratified scale the learner was fitted on (it takes tstart as a feature
## rather than stratifying by event number).
.risk_breslow <- function(hr_train, gap, event, hr_new, H = cfg$FOLLOW_UP_YRS) {
  o  <- order(gap, decreasing = TRUE)
  rs <- cumsum(hr_train[o])                        # risk-set sum, largest gap first
  g  <- gap[o]; e <- event[o] == 1L
  at <- !duplicated(g, fromLast = TRUE)            # last position of each tied gap
  rs_t <- stats::setNames(rs[at], g[at])           # sum over gap_j >= t
  d_t  <- tapply(e, g, sum)
  tt   <- as.numeric(names(d_t)); keep <- tt <= H & d_t > 0
  H0   <- sum(d_t[keep] / rs_t[as.character(tt[keep])])
  1 - exp(-H0 * hr_new)
}

.tier_of <- function(lp, cuts)                   # 1 = low, 2 = intermediate, 3 = high
  ifelse(lp < cuts[["rule_out"]], 1L, ifelse(lp >= cuts[["rule_in"]], 3L, 2L))

## Resample training PARTICIPANTS with replacement; each copy gets its own id.
.boot_rows <- function(df, train_idx, b) {
  set.seed(cfg$SEED + b)
  tr   <- df[train_idx, , drop = FALSE]
  pids <- unique(as.character(tr$participant_id))
  draw <- sample(pids, length(pids), replace = TRUE)
  rows <- split(seq_len(nrow(tr)), as.character(tr$participant_id))
  copy <- stats::ave(seq_along(draw), draw, FUN = seq_along)
  out  <- tr[unlist(rows[draw], use.names = FALSE), , drop = FALSE]
  out$participant_id <- rep(paste0(draw, "#", copy), lengths(rows[draw]))
  out
}

## Folds over the bootstrapped training rows, grouped on the original participant
## so copies of one person never sit on both sides of a CV split.
.boot_folds <- function(pid, k = cfg$K_FOLDS) {
  ho <- caret::groupKFold(pid, k = k)
  lapply(ho, function(in_idx) {
    out <- setdiff(seq_along(pid), in_idx)
    list(train_rows = in_idx, val_rows = out,
         train_pids = unique(pid[in_idx]), val_pids = unique(pid[out]))
  })
}

prediction_instability <- function(registry, clean_df, ag_df,
                                   key = "pwp_gt_all_portable_prs_ag",
                                   B = cfg$INSTAB_B %||% 200L,
                                   method = c("bootstrap", "oob"),
                                   b_subset = NULL) {
  ## b_subset: run only these refit indices and return without summarising
  ## (parallel chunks; refits are seeded by index, so results are identical)
  method <- match.arg(method)
  ent <- registry[[key]]
  if (is.null(ent)) stop("instability: ", key, " not in the registry")
  is_bin <- identical(ent$kind, "binary")
  tuned  <- !(length(ent$best_hp) == 1L && identical(names(ent$best_hp), ".dummy"))
  fitter <- get(paste0("fit_", if (is_bin) paste0(ent$model, "_binary") else ent$model),
                mode = "function")
  cell   <- load_cell(ent, clean_df, ag_df)
  df <- cell$df; sp <- cell$splits; rec <- cell$recipe
  ## results of the two schemes are kept apart: the same key can be run both ways
  dir_b <- file.path(.instab_dir(key), method)
  dir.create(dir_b, recursive = TRUE, showWarnings = FALSE)

  ## evaluation rows: development (training) and held-out test intervals
  ev  <- c(sp$train_idx, sp$test_idx)
  evs <- rep(c("development", "test"), c(length(sp$train_idx), length(sp$test_idx)))
  ev_df  <- df[ev, , drop = FALSE]
  val_df <- df[sp$val_idx, , drop = FALSE]
  ev_pid <- as.character(ev_df$participant_id)
  ## labels: the 5-year binary outcome (IPCW-weighted) on both kinds of cell
  lab <- function(d) if (is_bin) list(y = as.integer(d$actual), w = d$ipcw) else .interval_labels(d)
  lv  <- lab(val_df)

  ## Binary cells: the Platt-calibrated probability, cut-offs from
  ## derive_operating_points() on validation -- exactly as ml_10 scores them.
  ## Recurrent-event cells: 5-year risk from the PWP baseline, cut-offs on lp.
  score <- function(fit, state, platt = NULL, hp = NULL, train_df = NULL) {
    pe <- rec$transform(state, ev_df,  in_training = FALSE)
    pv <- rec$transform(state, val_df, in_training = FALSE)
    lp <- as.numeric(fit$predict_risk(pe)); lpv <- as.numeric(fit$predict_risk(pv))
    if (is_bin) { lp <- apply_platt(platt, lp); lpv <- apply_platt(platt, lpv) }
    op <- derive_operating_points(lpv, lv$y, lv$w)
    cuts <- if (is.null(op)) c(rule_out = NA_real_, rule_in = NA_real_)
            else c(rule_out = op$rule_out, rule_in = op$rule_in)
    risk <- if (is_bin) lp
            else if (inherits(fit$model, "coxph")) .risk_h(fit, lp, ev_df$from_event_num)
            else {                                   # xgb_ag: predict() is the hazard ratio
              pt <- rec$transform(state, train_df, in_training = FALSE)
              .risk_breslow(as.numeric(fit$predict_risk(pt)),
                            pmax(train_df$tstop - train_df$tstart, 1e-6), train_df$event, lp)
            }
    list(risk = risk,
         tier = if (anyNA(cuts)) rep(NA_integer_, length(lp)) else .tier_of(lp, cuts),
         cuts = cuts, hp = hp,
         coef = if (inherits(fit$model, c("coxph", "glm"))) stats::coef(fit$model) else NULL)
  }

  ## the ORIGINAL model (cached), scored the same way
  orig_f <- file.path(.instab_dir(key), "original.rds")
  if (!file.exists(orig_f))
    saveRDS(score(cell$res$final_fit, cell$res$recipe_state, cell$res$platt,
                  if (tuned) cell$res$best_hp, df[sp$train_idx, , drop = FALSE]), orig_f)
  orig <- readRDS(orig_f)

  todo <- which(!file.exists(file.path(dir_b, sprintf("b%03d.rds", seq_len(B)))))
  if (!is.null(b_subset)) todo <- intersect(todo, as.integer(b_subset))
  if (length(todo))
    vlog("instability [", key, ", ", method, "]: ", length(todo), " of ", B, " refits to run",
         if (tuned) sprintf(" (each repeats the %d-config tuning grid)", nrow(get_grid(ent)))
         else "")
  t0 <- Sys.time()
  for (b in todo) {
    tb <- Sys.time()
    ## A tuned cell keeps the original participant ids so every CV split inside
    ## the refit groups a person's copies together; an untuned Cox cell relabels
    ## copies (pid#copy) so each copy is its own robust-variance cluster.
    bt <- .boot_rows(df, sp$train_idx, b)
    pid0 <- sub("#[0-9]+$", "", bt$participant_id)
    if (tuned) {
      bt$participant_id <- pid0
      cal <- df[sp$cal_idx, , drop = FALSE]
      dfb <- dplyr::bind_rows(bt, cal)
      spb <- list(train_idx = seq_len(nrow(bt)),
                  cal_idx   = nrow(bt) + seq_len(nrow(cal)),
                  folds     = .boot_folds(pid0))
      res <- tryCatch(run_cv(dfb, spb, fitter, get_grid(ent), rec, feat_cols = ent$feat_cols,
                             metric_fn = get_metric(ent),
                             outcome_type = if (is_bin) "binary" else "ag",
                             outcome_col = ent$outcome_col),
                      error = function(e) { vlog("  b", b, ": ", conditionMessage(e), level = "warn"); NULL })
      if (is.null(res) || is.null(res$final_fit$predict_risk)) next
      sc <- score(res$final_fit, res$recipe_state, res$platt, res$best_hp, bt)
      rm(res, dfb)
    } else {
      st  <- rec$fit(bt)
      fit <- fitter(rec$transform(st, bt, in_training = TRUE),
                    hp = ent$best_hp, feat_cols = ent$feat_cols)
      if (is.null(fit$model)) { vlog("  b", b, ": fit failed", level = "warn"); next }
      ## An untuned binary cell (logistic regression) is Platt-recalibrated on the
      ## calibration rows in ml_09 (run_cv); the refit repeats this so it is on the
      ## same scale as the original. Cox cells have no Platt step.
      pl <- NULL
      if (is_bin && isTRUE(cfg$PLATT_CALIBRATE) && length(sp$cal_idx)) {
        cal_pp <- rec$transform(st, df[sp$cal_idx, , drop = FALSE], in_training = FALSE)
        pcal   <- tryCatch(fit$predict_risk(cal_pp), error = function(e) NULL)
        if (!is.null(pcal)) pl <- fit_platt(pcal, cal_pp$actual, cal_pp$ipcw)
        if (is.null(pl)) { vlog("  b", b, ": Platt failed", level = "warn"); next }
      }
      sc <- score(fit, st, pl)
      rm(st, fit)
    }
    ## out-of-bag: a development participant's prediction from this refit counts
    ## only if they were NOT drawn into it (test participants never are)
    sc$inbag <- evs == "development" & ev_pid %in% unique(pid0)
    sc$minutes <- as.numeric(difftime(Sys.time(), tb, units = "mins"))
    saveRDS(sc, file.path(dir_b, sprintf("b%03d.rds", b)))
    rm(bt, sc); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
    n_done <- match(b, todo)
    if (n_done %% 10L == 0L || n_done == 1L) {
      per <- as.numeric(difftime(Sys.time(), t0, units = "mins")) / n_done
      vlog("  b", b, " done (", round(per, 1), " min each; ~",
           round(per * (length(todo) - n_done) / 60, 1), " h left)")
    }
  }

  if (!is.null(b_subset))
    return(invisible(list(key = key, method = method, B = 0L, minutes = numeric(0))))
  fs <- file.path(dir_b, sprintf("b%03d.rds", seq_len(B)))
  bs <- lapply(fs[file.exists(fs)], readRDS)
  if (length(bs) < (cfg$INSTAB_MIN_B %||% 20L)) {
    vlog("instability [", key, "]: ", length(bs), " resample(s) cached -- too few to summarise",
         level = "warn")
    return(invisible(list(key = key, method = method, B = length(bs),
                          minutes = vapply(bs, function(x) x$minutes %||% NA_real_, numeric(1)))))
  }
  mask <- function(x, field) { v <- x[[field]]; if (method == "oob") v[x$inbag] <- NA; v }
  R  <- do.call(cbind, lapply(bs, mask, "risk"))
  Tm <- do.call(cbind, lapply(bs, mask, "tier"))
  list(key = key, method = method, B = ncol(R), split = evs,
       participant_id = ev_pid, from_event_num = ev_df$from_event_num,
       labels_test = lab(ev_df), orig = orig, R = R, T = Tm,
       cuts = do.call(rbind, lapply(bs, `[[`, "cuts")),
       coef = if (!is.null(orig$coef))
                do.call(rbind, lapply(bs, function(x) x$coef[names(orig$coef)])),
       hp = if (tuned) dplyr::bind_rows(lapply(bs, function(x) tibble::as_tibble(x$hp))),
       minutes = vapply(bs, function(x) x$minutes %||% NA_real_, numeric(1)))
}

## The tuning grid and CV metric a registry cell was built with (ml_09).
get_grid <- function(ent) {
  if (identical(ent$kind, "binary"))
    switch(ent$model, rf = rf_bin_grid, xgb = xgb_grid, glm = glm_grid,
           stop("instability: no grid for binary model ", ent$model))
  else switch(ent$model, pwp_gt = , pwp_tt = pwp_grid, frailty = frailty_grid,
              rsf = rsf_grid, xgb_ag = xgb_grid, cpiu_xgb = cpiu_xgb_grid,
              cpiu_rf = cpiu_rf_grid,
              stop("instability: no grid for recurrent-event model ", ent$model))
}
get_metric <- function(ent) {
  if (identical(ent$kind, "binary")) function(d, p) auc_binary(d$actual, p)
  else function(d, p) cindex_survival(d, p)
}

## ---- summaries (aggregate) ----------------------------------------------------
instability_summary <- function(pi) {
  r0 <- pi$orig$risk; R <- pi$R
  q  <- t(apply(R, 1, stats::quantile, c(.025, .975), na.rm = TRUE))
  per <- tibble::tibble(
    split = pi$split, risk0 = r0, tier0 = pi$orig$tier,
    n_models = rowSums(!is.na(R)),                   # < B under OOB
    variance = apply(R, 1, stats::var, na.rm = TRUE),
    width95 = q[, 2] - q[, 1],
    mape = rowMeans(abs(R - r0), na.rm = TRUE),
    tier_change = rowMeans(pi$T != pi$orig$tier, na.rm = TRUE))
  agg <- function(d) dplyr::summarise(d, n_intervals = dplyr::n(),
    mean_risk0 = mean(risk0, na.rm = TRUE), mean_n_models = mean(n_models),
    mean_variance = mean(variance, na.rm = TRUE),
    mean_width95 = mean(width95, na.rm = TRUE),
    median_width95 = stats::median(width95, na.rm = TRUE),
    mean_mape = mean(mape, na.rm = TRUE), median_mape = stats::median(mape, na.rm = TRUE),
    p90_mape = unname(stats::quantile(mape, .9, na.rm = TRUE)),
    mean_tier_change = mean(tier_change, na.rm = TRUE),
    pct_tier_change_gt20 = 100 * mean(tier_change > 0.20, na.rm = TRUE), .groups = "drop")
  tl <- c("low", "intermediate", "high")
  overall <- agg(dplyr::group_by(per, split))
  by_tier <- agg(dplyr::group_by(dplyr::mutate(per, tier0 = factor(tl[tier0], tl)), split, tier0))
  by_dec  <- agg(dplyr::group_by(dplyr::mutate(per, risk_decile = dplyr::ntile(risk0, 10)),
                                 split, risk_decile))
  cf <- pi$coef
  coefs <- if (!is.null(cf))
    tibble::tibble(term = colnames(cf), original = unname(pi$orig$coef[colnames(cf)]),
                   boot_mean = colMeans(cf, na.rm = TRUE),
                   boot_sd = apply(cf, 2, stats::sd, na.rm = TRUE),
                   pct_positive = 100 * colMeans(cf > 0, na.rm = TRUE))
  ## tuned cells: how often each configuration won, and whether it is the original's
  hps <- if (!is.null(pi$hp) && nrow(pi$hp)) {
    h <- dplyr::count(pi$hp, dplyr::across(dplyr::everything()), name = "n_resamples")
    h$pct <- 100 * h$n_resamples / sum(h$n_resamples)
    h$original <- Reduce(`&`, lapply(names(pi$hp), function(n) h[[n]] == pi$orig$hp[[n]]))
    dplyr::arrange(h, dplyr::desc(n_resamples))
  }
  cuts <- tibble::tibble(cut = colnames(pi$cuts), original = unname(pi$orig$cuts[colnames(pi$cuts)]),
                         boot_median = apply(pi$cuts, 2, stats::median, na.rm = TRUE),
                         boot_lo = apply(pi$cuts, 2, stats::quantile, .025, na.rm = TRUE),
                         boot_hi = apply(pi$cuts, 2, stats::quantile, .975, na.rm = TRUE))
  ## calibration instability: decile bins on the TEST split, IPCW-weighted observed
  te <- which(pi$split == "test")
  y <- pi$labels_test$y[te]; w <- pi$labels_test$w[te]; ok <- !is.na(y) & w > 0
  cal1 <- function(p, b) {
    p <- p[te][ok]; bin <- dplyr::ntile(p, 10)
    tibble::tibble(b = b, bin = bin, p = p, y = y[ok], w = w[ok]) |>
      dplyr::group_by(b, bin) |>
      dplyr::summarise(pred = mean(p), obs = sum(w * y) / sum(w), n = dplyr::n(), .groups = "drop")
  }
  calib <- dplyr::bind_rows(cal1(r0, 0L),
                            dplyr::bind_rows(lapply(seq_len(ncol(R)), function(b) cal1(R[, b], b))))
  out <- list(per = per, overall = overall, by_tier = by_tier, by_decile = by_dec,
              coefs = coefs, cuts = cuts, hp = hps, calib = calib)
  ## the bootstrap run of the primary model keeps its original file names
  tag <- if (pi$method == "bootstrap") pi$key else paste0(pi$key, "_", pi$method)
  for (nm in c("overall", "by_tier", "by_decile", "coefs", "cuts", "hp"))
    if (!is.null(out[[nm]]))
      data.table::fwrite(out[[nm]], file.path(cfg$CACHE_DIR, sprintf("26_instability_%s_%s.csv", nm, tag)))
  data.table::fwrite(dplyr::select(calib, -n),
                     file.path(cfg$CACHE_DIR, sprintf("26_instability_calibration_%s.csv", tag)))
  out
}

## ---- figures ------------------------------------------------------------------
instability_plots <- function(pi, s, n_show = 1000L) {
  set.seed(cfg$SEED)
  dev <- which(pi$split == "development"); show <- sample(dev, min(n_show, length(dev)))
  long <- tibble::tibble(risk0 = rep(pi$orig$risk[show], pi$B),
                         riskb = as.vector(pi$R[show, ]))
  lim <- c(0, 1)
  p1 <- ggplot2::ggplot(long, ggplot2::aes(risk0, riskb)) +
    ggplot2::geom_point(alpha = 0.03, size = 0.4, colour = "#2b5d8a") +
    ggplot2::geom_abline(linetype = 2) + ggplot2::coord_equal(xlim = lim, ylim = lim) +
    ggplot2::labs(x = "5-year risk, original model", y = "5-year risk, bootstrap models",
                  title = "Prediction instability",
                  subtitle = sprintf("%d development intervals x %d bootstrap models", length(show), pi$B)) +
    ggplot2::theme_bw()
  p2 <- ggplot2::ggplot(s$per, ggplot2::aes(risk0, mape)) +
    ggplot2::geom_point(alpha = 0.08, size = 0.4) +
    ggplot2::geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), colour = "#b5452b") +
    ggplot2::facet_wrap(~ split) +
    ggplot2::labs(x = "5-year risk, original model", y = "MAPE (mean |bootstrap - original|)",
                  title = "Mean absolute prediction error across bootstrap models") +
    ggplot2::theme_bw()
  tl <- c("low", "intermediate", "high")
  p3 <- ggplot2::ggplot(dplyr::mutate(s$per, tier0 = factor(tl[tier0], tl)),
                        ggplot2::aes(risk0, tier_change, colour = tier0)) +
    ggplot2::geom_point(alpha = 0.15, size = 0.5) + ggplot2::facet_wrap(~ split) +
    ggplot2::scale_y_continuous(labels = scales::percent) +
    ggplot2::labs(x = "5-year risk, original model",
                  y = "Bootstrap models assigning a different risk group",
                  colour = "Original group", title = "Classification instability (two cut-offs)") +
    ggplot2::theme_bw()
  p4 <- ggplot2::ggplot(dplyr::filter(s$calib, b > 0), ggplot2::aes(pred, obs, group = b)) +
    ggplot2::geom_line(alpha = 0.08, colour = "grey30") +
    ggplot2::geom_line(data = dplyr::filter(s$calib, b == 0), colour = "#b5452b", linewidth = 1) +
    ggplot2::geom_abline(linetype = 2) + ggplot2::coord_equal(xlim = lim, ylim = lim) +
    ggplot2::labs(x = "Predicted 5-year risk (decile mean)", y = "Observed (IPCW-weighted)",
                  title = "Calibration instability, test split",
                  subtitle = "grey: bootstrap models; red: original model") +
    ggplot2::theme_bw()
  f <- file.path(cfg$OUT_DIR, sprintf("instability_%s.pdf",
                 if (pi$method == "bootstrap") pi$key else paste0(pi$key, "_", pi$method)))
  grDevices::pdf(f, width = 11, height = 8)
  for (p in list(p1, p2, p3, p4)) print(p)
  grDevices::dev.off()
  invisible(list(instability = p1, mape = p2, tier = p3, calibration = p4))
}
