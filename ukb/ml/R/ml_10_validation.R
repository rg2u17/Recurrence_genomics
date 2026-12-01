## =============================================================================
## ml_10_validation.R — hold-out evaluation, winner selection, importance/SHAP,
## PRS dichotomisation sensitivity and the PWP / EAU benchmark comparators.
## Scores each cached cell on the validation and test splits: binary AUC (DeLong CI),
## Brier, calibration, operating-point metrics; survival 5-year C-index (clustered
## bootstrap CI) and approximate IBS. Writes 10_*.csv to cfg$CACHE_DIR and PDFs to cfg$OUT_DIR.
## =============================================================================

# Two held-out tests per cell:
#   Test 1 (primary)   — "UKB (MA PRS)": the held-out participants scored with the
#                        same MA/UKB PRS used in training (like-for-like internal).
#   Test 2 (secondary) — "AoU PRS": the SAME held-out participants, PRS swapped to
#                        the AoU-discovered score (portability / external check).
# Test 2 runs only when the cell actually uses a PRS feature and AoU carriers are
# present (and non-missing) on the test rows.
# Operating-point cutpoints derived on the VALIDATION set: balanced (max Youden),
# rule-in (max Youden s.t. spec >= RULEIN_MIN_SPEC), and rule-out (max Youden s.t.
# sens >= RULEOUT_MIN_SENS), on calibrated probabilities.
derive_operating_points <- function(pred, actual, w = NULL,
                                     min_spec = cfg$RULEIN_MIN_SPEC %||% 0.90,
                                     min_sens = cfg$RULEOUT_MIN_SENS %||% 0.90) {
  if (is.null(w)) w <- rep(1, length(pred))       # IPCW weights (ml_04b)
  ok <- is.finite(pred) & !is.na(actual) & is.finite(w)
  p <- pred[ok]; a <- suppressWarnings(as.integer(actual[ok])); w <- w[ok]
  if (length(unique(a)) < 2L || length(p) < 20L) return(NULL)
  thr <- sort(unique(p)); np <- sum(w[a == 1L]); nn <- sum(w[a == 0L])
  sens <- vapply(thr, function(t) sum(w[p >= t & a == 1L]) / np, numeric(1))
  spec <- vapply(thr, function(t) sum(w[p <  t & a == 0L]) / nn, numeric(1))
  yj <- sens + spec - 1
  ri <- which(spec >= min_spec); ro <- which(sens >= min_sens)
  list(balanced = thr[which.max(yj)],
       rule_in  = if (length(ri)) thr[ri[which.max(yj[ri])]] else thr[which.max(spec)],
       rule_out = if (length(ro)) thr[ro[which.max(yj[ro])]] else thr[1L])
}

# Three-tier cut points, derived on the VALIDATION split like the operating
# points, so the tiering is frozen and applied unchanged to test and external data.
derive_tier_cuts <- function(pred, actual, w = NULL,
                             max_low  = cfg$TIER_MAX_LOW  %||% 0.10,
                             min_high = cfg$TIER_MIN_HIGH %||% 0.60,
                             min_group = 30L) {
  if (is.null(w)) w <- rep(1, length(pred))       # IPCW weights (ml_04b)
  ok <- is.finite(pred) & !is.na(actual) & is.finite(w)
  p <- pred[ok]; a <- suppressWarnings(as.integer(actual[ok])); w <- w[ok]
  if (length(unique(a)) < 2L || length(p) < 3L * min_group) return(NULL)
  thr <- sort(unique(p))
  # tier recurrence rates are IPCW-weighted; group sizes stay head counts
  lo_r <- vapply(thr, function(t) { s <- p < t
    if (sum(s) < min_group) NA_real_ else sum(w[s] * (a[s] == 1L)) / sum(w[s]) }, numeric(1))
  hi_r <- vapply(thr, function(t) { s <- p >= t
    if (sum(s) < min_group) NA_real_ else sum(w[s] * (a[s] == 1L)) / sum(w[s]) }, numeric(1))
  lo_ok <- which(is.finite(lo_r) & lo_r <= max_low)
  hi_ok <- which(is.finite(hi_r) & hi_r >= min_high)
  list(tier_low  = if (length(lo_ok)) thr[lo_ok[which.max(vapply(lo_ok, function(i) sum(p <  thr[i]), numeric(1)))]] else NA_real_,
       tier_high = if (length(hi_ok)) thr[hi_ok[which.max(vapply(hi_ok, function(i) sum(p >= thr[i]), numeric(1)))]] else NA_real_)
}

.eval_one <- function(entry, clean_df, ag_df) {
  vlog("hold-out: ", entry$model, " / ", entry$label, " / ", entry$outcome)
  cell  <- load_cell(entry, clean_df, ag_df)
  fit   <- cell$res$final_fit
  platt <- cell$res$platt
  on.exit({ rm(cell, fit); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE) }, add = TRUE)
  is_binary <- identical(entry$kind, "binary") || grepl("(^|_)rec_def[0-9]+$", entry$outcome)
  pred_df <- function(df) {
    pp <- cell$recipe$transform(cell$res$recipe_state, df, in_training = FALSE)
    pr <- tryCatch(fit$predict_risk(pp), error = function(e) rep(NA_real_, nrow(pp)))
    if (is_binary) pr <- apply_platt(platt, pr)         # Platt-calibrated probabilities
    list(pp = pp, pr = pr)
  }
  # operating-point cutpoints derived on VALIDATION (binary, primary scale)
  op_thr <- NULL; tier_thr <- NULL
  if (is_binary && length(cell$splits$val_idx)) {
    v <- pred_df(cell$df[cell$splits$val_idx, , drop = FALSE])
    op_thr   <- derive_operating_points(v$pr, v$pp$actual, v$pp$ipcw)
    tier_thr <- derive_tier_cuts(v$pr, v$pp$actual, v$pp$ipcw)   # frozen on validation
  }
  # score VALIDATION (for model selection) and TEST (final reporting) × cohorts
  splits_map <- list(validation = cell$splits$val_idx, test = cell$splits$test_idx)
  purrr::map_dfr(names(splits_map), function(sp_name) {
    idx <- splits_map[[sp_name]]; if (!length(idx)) return(NULL)
    base_df  <- cell$df[idx, , drop = FALSE]
    uses_prs <- any(.PRS_CANON %in% entry$feat_cols)
    aou_cols <- intersect(.PRS_AOU, names(base_df))
    has_aou  <- length(aou_cols) > 0L &&
      any(vapply(aou_cols, function(cn) any(is.finite(base_df[[cn]])), logical(1)))
    cohorts  <- list(list(cohort = "UKB (MA PRS)", df = base_df))
    if (uses_prs && has_aou)
      cohorts <- c(cohorts, list(list(cohort = "AoU PRS", df = swap_to_aou(base_df))))
    purrr::map_dfr(cohorts, function(co) {
      x <- pred_df(co$df)
      # named, not positional: inserting tier_thr into the signature would
      # otherwise bind is_binary to it silently
      .score_one(entry, x$pp, x$pr, co$cohort, sp_name,
                 op_thr = op_thr, tier_thr = tier_thr, is_binary = is_binary)
    })
  })
}

# Metric tibble for one (cell, pp, pred, cohort, split). `op_thr` are the
# validation-derived operating-point cutpoints; binary `pred` is already Platt-calibrated.
.score_one <- function(entry, test_pp, pred, cohort, split = "test", op_thr = NULL,
                       tier_thr = NULL, is_binary = NULL) {
  if (is.null(is_binary))
    is_binary <- identical(entry$kind, "binary") || grepl("(^|_)rec_def[0-9]+$", entry$outcome)
  base <- tibble::tibble(model = entry$model, label = entry$label, outcome = entry$outcome,
                         test_cohort = cohort, split = split,
                         n_test_pids = dplyr::n_distinct(test_pp$participant_id),
                         n_test_rows = nrow(test_pp))
  cohort_slug <- gsub("[^A-Za-z0-9]+", "", cohort)
  if (is_binary) {
    actual <- suppressWarnings(as.integer(test_pp$actual))
    # IPCW weights (ml_04b): every binary metric below is censoring-corrected.
    # Unit weights when the frame carries none.
    w <- if ("ipcw" %in% names(test_pp)) as.numeric(test_pp$ipcw) else rep(1, length(actual))
    w[!is.finite(w)] <- 0
    ok_m <- !is.na(actual) & is.finite(pred) & w > 0
    .wm <- function(x) sum(w[ok_m] * x[ok_m]) / sum(w[ok_m])
    auc <- auc_weighted(actual, pred, w)
    # participant-clustered bootstrap (pooled any-event rows share participants)
    ci  <- if (is.finite(auc)) { b <- boot_ci_cluster(auc_weighted, actual, pred, w,
                                                      test_pp$participant_id)
                                 c(b[1], auc, b[2]) } else c(NA, auc, NA)
    auc_cc <- auc_binary(actual, pred)          # unweighted complete-case, for reference
    .avg_prec <- function(a, p, w) {
      ok <- is.finite(p) & !is.na(a) & w > 0; a <- as.integer(a[ok]); p <- p[ok]; w <- w[ok]
      if (!length(a) || length(unique(a)) < 2L) return(NA_real_)
      o <- order(p, decreasing = TRUE); lab <- a[o]; ww <- w[o]
      tp <- cumsum(ww * lab); fp <- cumsum(ww * (1L - lab))
      sum(diff(c(0, tp / sum(ww * lab))) * (tp / (tp + fp)))
    }
    ## Calibration slope + intercept (logistic recalibration, IPCW-weighted).
    .cal_coef <- function(a, p, w) {
      ok <- is.finite(p) & !is.na(a) & w > 0; a <- as.integer(a[ok]); p <- p[ok]; w <- w[ok]
      if (length(unique(a)) < 2L) return(c(NA_real_, NA_real_))
      eps <- 1e-6; lp <- stats::qlogis(pmin(pmax(p, eps), 1 - eps))
      tryCatch({ m <- stats::glm(a ~ lp, weights = w / mean(w), family = stats::quasibinomial())
                 unname(stats::coef(m)[1:2]) }, error = function(e) c(NA_real_, NA_real_))
    }
    cc <- .cal_coef(actual, pred, w)
    brier <- .wm((pred - actual)^2)
    prev  <- .wm(actual)
    rows <- list(tibble::tibble(metric = "AUC", value = auc, ci_lo = ci[1], ci_hi = ci[3]),
                 tibble::tibble(metric = "AUC_complete_case", value = auc_cc,
                                ci_lo = NA_real_, ci_hi = NA_real_),
                 tibble::tibble(metric = "Brier", value = brier, ci_lo = NA_real_, ci_hi = NA_real_),
                 # Skill relative to this split's own null (the IPCW base rate).
                 tibble::tibble(metric = "Brier_skill",
                                value = { .n <- .wm((prev - actual)^2)
                                          if (is.finite(.n) && .n > 0) 1 - brier/.n else NA_real_ },
                                ci_lo = NA_real_, ci_hi = NA_real_),
                 tibble::tibble(metric = "Avg_precision", value = .avg_prec(actual, pred, w),
                                ci_lo = NA_real_, ci_hi = NA_real_),
                 tibble::tibble(metric = "Prevalence", value = prev,
                                ci_lo = NA_real_, ci_hi = NA_real_),
                 tibble::tibble(metric = "Calib_intercept", value = cc[1],
                                ci_lo = NA_real_, ci_hi = NA_real_),
                 tibble::tibble(metric = "Calib_slope", value = cc[2],
                                ci_lo = NA_real_, ci_hi = NA_real_))
    # three-tier cut points, frozen on validation like the operating points
    if (!is.null(tier_thr))
      for (tn in names(tier_thr)) {
        tv <- tier_thr[[tn]]
        rows <- c(rows, list(tibble::tibble(
          metric = paste0("TierCut_", sub("^tier_", "", tn)),
          value = if (is.null(tv) || !is.finite(tv)) NA_real_ else tv,
          ci_lo = NA_real_, ci_hi = NA_real_)))
      }
    # report sens/spec/PPV/NPV at each VALIDATION-derived operating mode
    modes <- if (is.null(op_thr)) list() else op_thr
    for (mn in names(modes)) {
      t <- modes[[mn]]; if (!is.finite(t)) next
      ph <- as.integer(pred >= t)
      # IPCW-weighted counts (unit weights reproduce the plain counts)
      tp <- sum(w[ph==1 & actual==1], na.rm=TRUE); fp <- sum(w[ph==1 & actual==0], na.rm=TRUE)
      tn <- sum(w[ph==0 & actual==0], na.rm=TRUE); fn <- sum(w[ph==0 & actual==1], na.rm=TRUE)
      rows <- c(rows, list(
        tibble::tibble(metric=paste0("Cutpoint_", mn), value=t,                             ci_lo=NA, ci_hi=NA),
        tibble::tibble(metric=paste0("Sens_", mn),     value=if(tp+fn>0) tp/(tp+fn) else NA, ci_lo=NA, ci_hi=NA),
        tibble::tibble(metric=paste0("Spec_", mn),     value=if(tn+fp>0) tn/(tn+fp) else NA, ci_lo=NA, ci_hi=NA),
        tibble::tibble(metric=paste0("PPV_", mn),      value=if(tp+fp>0) tp/(tp+fp) else NA, ci_lo=NA, ci_hi=NA),
        tibble::tibble(metric=paste0("NPV_", mn),      value=if(tn+fn>0) tn/(tn+fn) else NA, ci_lo=NA, ci_hi=NA),
        # Likelihood ratios: prevalence-INDEPENDENT, unlike PPV/NPV, so they
        # transfer across cohorts with different recurrence rates.
        tibble::tibble(metric=paste0("LRpos_", mn),
                       value = { se <- if(tp+fn>0) tp/(tp+fn) else NA_real_
                                 sp <- if(tn+fp>0) tn/(tn+fp) else NA_real_
                                 if (is.finite(se) && is.finite(sp) && sp < 1) se/(1-sp) else NA_real_ },
                       ci_lo=NA, ci_hi=NA),
        tibble::tibble(metric=paste0("LRneg_", mn),
                       value = { se <- if(tp+fn>0) tp/(tp+fn) else NA_real_
                                 sp <- if(tn+fp>0) tn/(tn+fp) else NA_real_
                                 if (is.finite(se) && is.finite(sp) && sp > 0) (1-se)/sp else NA_real_ },
                       ci_lo=NA, ci_hi=NA),
        tibble::tibble(metric=paste0("BalancedAcc_", mn),
                       value = { se <- if(tp+fn>0) tp/(tp+fn) else NA_real_
                                 sp <- if(tn+fp>0) tn/(tn+fp) else NA_real_
                                 if (is.finite(se) && is.finite(sp)) (se+sp)/2 else NA_real_ },
                       ci_lo=NA, ci_hi=NA),
        # Matthews correlation (robust to class imbalance).
        tibble::tibble(metric=paste0("MCC_", mn),
                       value = { den <- sqrt(prod(c(tp+fp, tp+fn, tn+fp, tn+fn)))
                                 if (is.finite(den) && den > 0) (tp*tn - fp*fn)/den else NA_real_ },
                       ci_lo=NA, ci_hi=NA),
        # Net benefit AT this operating threshold (Vickers). The full curve is
        # in the DCA figure; this is the single-threshold summary.
        tibble::tibble(metric=paste0("NetBenefit_", mn),
                       value = { n <- tp+fp+tn+fn
                                 if (n > 0 && t < 1) (tp/n) - (fp/n) * (t/(1-t)) else NA_real_ },
                       ci_lo=NA, ci_hi=NA)))
    }
    # calibration curve PDF — only the final (test, primary cohort) view
    if (split == "test" && cohort == "UKB (MA PRS)") tryCatch({
      grDevices::pdf(file.path(cfg$OUT_DIR,
        sprintf("calibration_%s_%s_%s_%s.pdf", entry$model, entry$label, entry$outcome, cohort_slug)),
        width = 6, height = 6)
      ok <- !is.na(actual) & !is.na(pred) & w > 0
      bins <- cut(pred[ok], seq(0, 1, 0.1), include.lowest = TRUE)
      .wb <- function(x) vapply(split(seq_along(x), bins), function(i)
        if (length(i)) sum(w[ok][i] * x[i]) / sum(w[ok][i]) else NA_real_, numeric(1))
      plot(.wb(pred[ok]), .wb(actual[ok]),
           xlim = c(0,1), ylim = c(0,1), pch = 19, col = "steelblue",
           xlab = "Predicted (Platt-calibrated)", ylab = "Observed",
           main = sprintf("Calibration %s/%s/%s", entry$model, entry$label, entry$outcome))
      graphics::abline(0, 1, lty = 2, col = "grey60")
      grDevices::dev.off()
    }, error = function(e) try(grDevices::dev.off(), silent = TRUE))
    md <- dplyr::bind_rows(rows)
    return(dplyr::bind_cols(base[rep(1L, nrow(md)), ], md))
  }

  # survival
  # 5-year, gap-time, event-number-stratified C (cindex_5y), participant-clustered CI
  cidx <- cindex_5y(test_pp, pred)
  cb <- if (is.finite(cidx)) cluster_bootstrap(cindex_5y, test_pp, pred, B = cfg$B_BOOT)
        else c(lo = NA_real_, hi = NA_real_)
  ibs <- tryCatch({
    qg <- cut(pred, unique(stats::quantile(pred, c(0, .25, .5, .75, 1), na.rm = TRUE)),
              include.lowest = TRUE, labels = FALSE)
    eval_t <- seq(0.5, 10, by = 0.5); surv_g <- list()
    for (g in sort(unique(qg[!is.na(qg)]))) {
      sub <- test_pp[!is.na(qg) & qg == g, , drop = FALSE]; if (nrow(sub) < 5L) next
      sf <- survival::survfit(survival::Surv(tstart, tstop, event) ~ 1, data = sub)
      surv_g[[as.character(g)]] <- summary(sf, times = eval_t, extend = TRUE)$surv
    }
    bt <- sapply(eval_t, function(tt) {
      idx <- which.min(abs(eval_t - tt))
      ps <- sapply(qg, function(gg) if (is.na(gg) || is.null(surv_g[[as.character(gg)]])) NA_real_
                   else surv_g[[as.character(gg)]][idx])
      oe <- as.integer(test_pp$event == 1L & test_pp$tstop <= tt)
      mean((oe - (1 - ps))^2, na.rm = TRUE)
    })
    mean(bt, na.rm = TRUE)
  }, error = function(e) NA_real_)
  md <- dplyr::bind_rows(
    tibble::tibble(metric = "Cindex_5y", value = cidx, ci_lo = unname(cb["lo"]), ci_hi = unname(cb["hi"])),
    # untruncated, total-time, unstratified Harrell's C, for reference
    tibble::tibble(metric = "Cindex_harrell_total", value = cindex_survival(test_pp, pred),
                   ci_lo = NA_real_, ci_hi = NA_real_),
    tibble::tibble(metric = "IBS_0_10y", value = ibs, ci_lo = NA_real_, ci_hi = NA_real_))
  dplyr::bind_cols(base[rep(1L, nrow(md)), ], md)
}

# Evaluates every registry cell, checkpointing each to
# cfg$CACHE_DIR/10_holdout_cells/<key>.rds so a rerun resumes; failing cells are
# skipped and reported. `resume = FALSE` forces a full recompute.
evaluate_holdout <- function(registry, clean_df, ag_df, resume = TRUE) {
  cdir <- file.path(cfg$CACHE_DIR, "10_holdout_cells")
  if (!dir.exists(cdir)) dir.create(cdir, recursive = TRUE)
  keys <- names(registry)
  done <- if (resume) sub("[.]rds$", "", list.files(cdir, "[.]rds$")) else character(0)
  if (length(done))
    vlog("hold-out: resuming -- ", length(done), " of ", length(keys),
         " cell(s) already cached", level = "ok")

  acc <- list(); failed <- character(0); slow <- list()
  for (i in seq_along(keys)) {
    k <- keys[i]; f <- file.path(cdir, paste0(k, ".rds"))
    if (resume && file.exists(f)) { acc[[k]] <- readRDS(f); next }
    t0 <- Sys.time()
    r <- tryCatch(.eval_one(registry[[k]], clean_df, ag_df),
                  error = function(e) { vlog("hold-out FAILED ", k, ": ",
                                             conditionMessage(e), level = "warn"); NULL })
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    if (is.null(r)) { failed <- c(failed, k); next }
    saveRDS(r, f); acc[[k]] <- r
    if (el > 5) slow[[k]] <- el
    vlog(sprintf("hold-out [%d/%d] %s -- %.1f min%s", i, length(keys), k, el,
                 if (el > 5) "  <-- SLOW" else ""), level = if (el > 5) "warn" else "ok")
  }

  out <- dplyr::bind_rows(acc)
  data.table::fwrite(out, file.path(cfg$CACHE_DIR, "10_holdout_metrics.csv"))
  saveRDS(out, file.path(cfg$CACHE_DIR, "10_holdout_metrics.rds"))
  if (length(failed))
    vlog("hold-out: ", length(failed), " cell(s) FAILED and are absent from the ",
         "metrics: ", paste(utils::head(failed, 5), collapse = ", "), level = "warn")
  if (length(slow)) {
    o <- sort(unlist(slow), decreasing = TRUE)
    vlog("hold-out: slowest cells -- ",
         paste(sprintf("%s %.0fmin", names(o)[1:min(3, length(o))], o[1:min(3, length(o))]),
               collapse = ", "), level = "warn")
  }
  out
}

# Winner per outcome (highest AUC / C-index among comprehensive-set cells).
# Selection uses the VALIDATION split (never test) and the PRIMARY cohort
# (UKB/MA PRS); the AoU portability + the held-out TEST set never drive selection.
pick_winners <- function(holdout_metrics) {
  hm <- if ("split" %in% names(holdout_metrics))
    dplyr::filter(holdout_metrics, split == "validation") else holdout_metrics
  prim <- if ("test_cohort" %in% names(hm))
    dplyr::filter(hm, test_cohort == "UKB (MA PRS)") else hm
  head <- prim |>
    dplyr::filter(metric %in% c("AUC", "Cindex_5y"), !is.na(value),
                  label %in% c("all_portable", "all_portable_prs"))
  if (!nrow(head)) head <- prim |>
    dplyr::filter(metric %in% c("AUC", "Cindex_5y"), !is.na(value))
  head |>
    dplyr::group_by(outcome) |>
    dplyr::slice_max(value, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::mutate(key = paste(model, label, outcome, sep = "_"))
}

compute_importance <- function(winners, registry, clean_df, ag_df) {
  done <- character(0)
  for (i in seq_len(nrow(winners))) {
    key <- winners$key[i]; ent <- registry[[key]]; if (is.null(ent)) next
    vlog("importance/SHAP: ", key, level = "step")
    cell <- load_cell(ent, clean_df, ag_df)
    test_pp <- cell$recipe$transform(cell$res$recipe_state,
                                     cell$df[cell$splits$test_idx, , drop = FALSE],
                                     in_training = FALSE)
    fit <- cell$res$final_fit
    # Use the model's own training columns: fit_xgb_ag appends "tstart", so the
    # booster has one more feature than cell$fc.
    fc <- if (!is.null(fit$feat_cols)) intersect(fit$feat_cols, names(test_pp))
          else intersect(cell$fc, names(test_pp))
    if (fit$kind %in% c("xgb_binary", "xgb_ag")) {
      imp <- xgboost::xgb.importance(model = fit$model, feature_names = fc)
      data.table::fwrite(imp, file.path(cfg$CACHE_DIR, paste0("10_importance_", key, ".csv")))
      samp <- test_pp |> dplyr::slice_sample(n = min(1000L, nrow(test_pp)))
      sv <- tryCatch(fastshap::explain(fit$model, X = samp[, fc, drop = FALSE], nsim = 25L,
               pred_wrapper = function(model, newdata)
                 as.numeric(predict(model, xgboost::xgb.DMatrix(as.matrix(newdata[, fc, drop = FALSE]))))),
               error = function(e) { vlog("SHAP failed: ", conditionMessage(e), level = "warn"); NULL })
      if (!is.null(sv)) {
        grDevices::pdf(file.path(cfg$OUT_DIR, paste0("shap_summary_", key, ".pdf")), width = 7, height = 6)
        graphics::barplot(sort(colMeans(abs(as.matrix(sv))), decreasing = TRUE)[seq_len(min(20L, ncol(sv)))],
                          las = 2, cex.names = 0.7, main = paste("Top |SHAP|", key))
        grDevices::dev.off()
        if ("PRS_cont" %in% colnames(sv)) {
          grDevices::pdf(file.path(cfg$OUT_DIR, paste0("shap_dependence_PRS_", key, ".pdf")), width = 6, height = 5)
          plot(samp$PRS_cont, as.numeric(sv[, "PRS_cont"]), pch = 19, col = "#3367d6",
               xlab = "PRS_cont", ylab = "SHAP", main = paste("PRS dependence", key))
          graphics::abline(h = 0, lty = 2, col = "grey60"); grDevices::dev.off()
        }
      }
    } else {                                   # RSF / RF / DL -> permutation importance
      imp_df <- tryCatch({
        if (fit$kind == "rsf") { ix <- randomForestSRC::vimp(fit$model, importance = "permute")
          tibble::tibble(Feature = names(ix$importance), Importance = as.numeric(ix$importance)) }
        else if (fit$kind == "rf_binary") { ix <- randomForest::importance(fit$model)
          tibble::tibble(Feature = rownames(ix), Importance = as.numeric(ix[, 1])) }
        else NULL
      }, error = function(e) NULL)
      if (!is.null(imp_df))
        data.table::fwrite(imp_df, file.path(cfg$CACHE_DIR, paste0("10_importance_", key, ".csv")))
    }
    done <- c(done, key)
    rm(cell, fit, test_pp); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }
  done
}

compute_dich_sensitivity <- function(winners, registry, clean_df, ag_df) {
  rows <- list()
  for (i in seq_len(nrow(winners))) {
    key <- winners$key[i]; ent <- registry[[key]]
    if (is.null(ent) || ent$label != "all_portable_prs") next
    # nothing to vary once the PRS enters as a continuous predictor only
    if (!any(unname(dich_clean) %in% ent$feat_cols)) next
    cell <- load_cell(ent, clean_df, ag_df)
    test_pp <- cell$recipe$transform(cell$res$recipe_state,
                                     cell$df[cell$splits$test_idx, , drop = FALSE],
                                     in_training = FALSE)
    fit <- cell$res$final_fit
    for (dn in unname(dich_clean)) {
      tp <- test_pp
      for (other in setdiff(unname(dich_clean), dn))
        if (other %in% names(tp)) tp[[other]] <- 0L
      pred <- tryCatch(fit$predict_risk(tp), error = function(e) NULL); if (is.null(pred)) next
      ent_bin <- identical(ent$kind, "binary") || grepl("(^|_)rec_def[0-9]+$", ent$outcome)
      val  <- if (ent_bin) auc_binary(tp$actual, pred) else cindex_5y(tp, pred)
      rows[[length(rows) + 1L]] <- tibble::tibble(winner = key, outcome = ent$outcome,
                                                  dichotomisation = dn,
                                                  metric = if (ent_bin) "AUC" else "Cindex_5y",
                                                  value = val)
    }
    rm(cell, fit, test_pp); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }
  sd <- dplyr::bind_rows(rows)
  if (nrow(sd)) data.table::fwrite(sd, file.path(cfg$CACHE_DIR, "10_dich_sensitivity.csv"))
  sd
}

## =============================================================================
## Description-paper-style outputs: PWP C-index benchmarks, a C-index comparison
## forest, and a KM + decision-curve for the winning ML risk score, from the caches.
## =============================================================================

# EAU-only / PRS-only / EAU+PRS PWP C-index benchmarks (as in the grid analysis
# and the PRS models in ukb/recurrence_models), on gap time (primary) and total
# time (sensitivity), event-stratified and participant-clustered. Fitted on the
# training participants of the recurrent-event split and scored on its test
# intervals (make_patient_blocked_split() is deterministic, so this is the same
# partition the ML recurrent-event cells used).
pwp_benchmarks <- function(clean_df, ag_df) {
  vars <- intersect(c("participant_id", "eau_high", "PRS_cont"), names(clean_df))
  cov  <- dplyr::distinct(clean_df[, vars, drop = FALSE], participant_id, .keep_all = TRUE)
  d <- dplyr::inner_join(ag_df, cov, by = "participant_id")
  d$.gap <- pmax(d$tstop - d$tstart, 1e-6)
  d$.t2  <- pmax(d$tstop, d$tstart + 1e-6)            # ensure stop > start for total-time
  sp <- make_patient_blocked_split(d, outcome_col = "event", outcome_kind = "ag")
  tr <- d[sp$train_idx, , drop = FALSE]; te <- d[sp$test_idx, , drop = FALSE]
  ci <- function(rhs, scale) {
    needed <- all.vars(stats::as.formula(paste("~", rhs)))
    if (!all(needed %in% names(d))) return(c(c = NA_real_, lo = NA_real_, hi = NA_real_))
    lhs <- if (scale == "total-time") "survival::Surv(tstart, .t2, event)"
           else "survival::Surv(.gap, event)"
    fit <- tryCatch(survival::coxph(
      stats::as.formula(paste0(lhs, " ~ ", rhs,
                               " + strata(from_event_num) + cluster(participant_id)")),
      data = tr, ties = "breslow", robust = TRUE), error = function(e) NULL)
    if (is.null(fit)) return(c(c = NA_real_, lo = NA_real_, hi = NA_real_))
    tt <- te[stats::complete.cases(te[, needed, drop = FALSE]), , drop = FALSE]
    lp <- tryCatch(as.numeric(stats::predict(fit, newdata = tt, type = "lp")),
                   error = function(e) NULL)
    if (is.null(lp)) return(c(c = NA_real_, lo = NA_real_, hi = NA_real_))
    cv <- cindex_5y(tt, lp)
    cb <- if (is.finite(cv)) cluster_bootstrap(cindex_5y, tt, lp, B = cfg$B_BOOT)
          else c(lo = NA_real_, hi = NA_real_)
    c(c = cv, lo = unname(cb["lo"]), hi = unname(cb["hi"]))
  }
  specs  <- list("EAU only" = "eau_high", "PRS only" = "PRS_cont",
                 "EAU + PRS" = "eau_high + PRS_cont")
  scales <- c("gap-time", "total-time")              # GT primary, TT sensitivity
  out <- purrr::map_dfr(scales, function(sc) purrr::map_dfr(names(specs), function(nm) {
    v <- ci(specs[[nm]], sc)
    tibble::tibble(source = "PWP benchmark", model = sprintf("%s (%s)", nm, sc), label = "EAU/PRS",
                   outcome = "ag", test_cohort = "UKB (MA PRS)", metric = "Cindex_5y",
                   value = unname(v["c"]), ci_lo = unname(v["lo"]), ci_hi = unname(v["hi"]))
  }))
  vlog("PWP benchmarks: ",
       paste(sprintf("%s=%.3f", out$model, out$value), collapse = "; "), level = "ok")
  out
}

# Benchmark comparators on the binary recurrence outcome (actual_k1 = >=1
# subsequent event @5y), the binary analogue of pwp_benchmarks(): AUC + 95% CI of
# each risk-stratification classifier (EAU; EAU + short-time; EAU +
# recurrent-disease; PRS dichotomisations) per starting event and pooled.
# Degenerate classifiers are dropped. `restrict_ids` evaluates the comparators on
# the same participants as the models (normally the test split), so the CIs are comparable.
binary_benchmarks <- function(grid_df, clean_df, restrict_ids = NULL) {
  suppressMessages(library(pROC))
  short_months <- if (is.null(cfg$SHORT_TIME_MONTHS)) c(6, 12, 18, 24) else cfg$SHORT_TIME_MONTHS
  rd_k         <- if (is.null(cfg$RECURRENT_DISEASE_K)) c(2, 3, 4) else cfg$RECURRENT_DISEASE_K
  prs_lab <- c(Optimal_cutpoint_ge = "PRS: Optimised cutpoint",
               Top_decile = "PRS: Top decile", Top_quartile = "PRS: Top quartile")
  prs_cols <- intersect(names(prs_lab), names(clean_df))
  cov <- dplyr::distinct(clean_df[, c("participant_id", prs_cols), drop = FALSE],
                         participant_id, .keep_all = TRUE)
  g <- grid_df |>
    dplyr::mutate(participant_id = as.character(participant_id), from_event_num = from_event) |>
    dplyr::left_join(dplyr::mutate(cov, participant_id = as.character(participant_id)),
                     by = "participant_id") |>
    dplyr::filter(!is.na(actual_k1))
  if (!is.null(restrict_ids)) {
    n0 <- nrow(g)
    if (is.data.frame(restrict_ids) &&
        all(c("participant_id", "from_event") %in% names(restrict_ids))) {
      # Restrict on (participant, starting event) pairs: the test split differs by
      # starting event.
      key <- unique(data.frame(
        participant_id = as.character(restrict_ids$participant_id),
        from_event_num = as.integer(restrict_ids$from_event)))
      g <- dplyr::semi_join(g, key, by = c("participant_id", "from_event_num"))
    } else {
      g <- g[g$participant_id %in% as.character(restrict_ids), , drop = FALSE]
    }
    vlog("binary_benchmarks: restricted to ", nrow(g), " of ", n0,
         " rows (same participants and starting events as the models)", level = "ok")
    if (!nrow(g)) { vlog("binary_benchmarks: no rows after restriction", level = "warn")
                    return(NULL) }
  }

  flags <- function(d) {                                  # named 0/1 classifier flags
    fl <- list("EAU" = d$eau_high)
    if (any(!is.na(d$prior_gap_months)))                  # short-time: N/A at 1st event
      fl <- c(fl, stats::setNames(lapply(short_months, function(m)
        pmax(d$eau_high, as.integer(!is.na(d$prior_gap_months) & d$prior_gap_months <= m), na.rm = TRUE)),
        sprintf("EAU + short-time <=%dmo", short_months)))
    if (length(unique(d$from_event_num)) > 1L)            # recurrent-disease: only pooled facet
      fl <- c(fl, stats::setNames(lapply(rd_k, function(k)
        pmax(d$eau_high, as.integer(d$from_event_num >= k), na.rm = TRUE)),
        sprintf("EAU + recurrent-disease >=%d", rd_k)))
    if (length(prs_cols))
      fl <- c(fl, stats::setNames(lapply(prs_cols, function(cn) d[[cn]]), unname(prs_lab[prs_cols])))
    fl
  }
  # AUC of a BINARY 0/1 predictor has a closed form = (sensitivity+specificity)/2,
  # so we avoid pROC inside the bootstrap (NA-safe on both y and x).
  auc01 <- function(y, x) {
    keep <- !is.na(y) & !is.na(x); y <- y[keep]; x <- x[keep]
    n1 <- sum(y == 1L); n0 <- sum(y == 0L); if (!n1 || !n0) return(NA_real_)
    (sum(x[y == 1L] == 1L) / n1 + sum(x[y == 0L] == 0L) / n0) / 2
  }
  auc_row <- function(y, x, boot_rows = NULL) {           # boot_rows: list of row-index vectors
    nfin <- sum(!is.na(y) & !is.na(x)); xobs <- x[!is.na(x)]
    if (nfin < 20L || length(unique(y[!is.na(y)])) < 2L || length(unique(xobs)) < 2L)
      return(c(value = NA, ci_lo = NA, ci_hi = NA, n = nfin, n_pos = sum(y == 1L & !is.na(x), na.rm = TRUE)))
    a <- auc01(y, x)
    if (is.null(boot_rows)) {                             # per-event: DeLong CI
      ok <- !is.na(y) & !is.na(x); r <- pROC::roc(y[ok], x[ok], quiet = TRUE, direction = "<")
      cc <- tryCatch(as.numeric(pROC::ci.auc(r)), error = function(e) c(NA, a, NA)); lo <- cc[1]; hi <- cc[3]
    } else {                                              # pooled: participant-clustered bootstrap
      vals <- vapply(boot_rows, function(rr) auc01(y[rr], x[rr]), numeric(1)); vals <- vals[is.finite(vals)]
      q <- if (length(vals) >= 5L) unname(stats::quantile(vals, c(.025, .975))) else c(NA, NA)
      lo <- q[1]; hi <- q[2]
    }
    c(value = a, ci_lo = lo, ci_hi = hi, n = nfin, n_pos = sum(y == 1L & !is.na(x), na.rm = TRUE))
  }
  ord <- c("1st", "2nd", "3rd", "4th")
  slices <- c(lapply(1:4, function(fe) list(tag = sprintf("from_event%d_rec_def1", fe), ev = paste0(ord[fe], " event"),
                                            d = dplyr::filter(g, from_event == !!fe), clust = FALSE)),
              list(list(tag = "from_eventAny_rec_def1", ev = "Any event", d = g, clust = TRUE)))
  out <- purrr::map_dfr(slices, function(s) {
    if (!nrow(s$d)) return(NULL)
    boot_rows <- NULL
    if (s$clust) {                                        # precompute resamples ONCE (shared across classifiers)
      set.seed(cfg$SEED); ids <- s$d$participant_id
      pid_idx <- split(seq_along(ids), ids); pids <- names(pid_idx)
      B <- if (is.null(cfg$B_BOOT)) 500L else cfg$B_BOOT
      boot_rows <- lapply(seq_len(B), function(b)
        unlist(pid_idx[sample(pids, length(pids), replace = TRUE)], use.names = FALSE))
    }
    fl <- flags(s$d)
    purrr::map_dfr(names(fl), function(nm) {
      v <- auc_row(s$d$actual_k1, fl[[nm]], boot_rows = boot_rows)
      tibble::tibble(source = "EAU/PRS benchmark", model = nm, label = "comparator",
                     outcome = s$tag, starting_event = s$ev, test_cohort = "UKB (MA PRS)",
                     metric = "AUC", value = unname(v["value"]), ci_lo = unname(v["ci_lo"]),
                     ci_hi = unname(v["ci_hi"]), n = unname(v["n"]), n_pos = unname(v["n_pos"]))
    })
  }) |> dplyr::filter(!is.na(value))
  data.table::fwrite(out, file.path(cfg$CACHE_DIR, "10_binary_benchmarks.csv"))
  vlog("binary benchmarks: ", nrow(out), " classifier x starting-event AUC rows", level = "ok")
  out
}

# Combine the ML survival-model C-indices (from the hold-out) with the PWP
# benchmark rows into one tidy table (+ CSV) for the forest plot.
cindex_comparison <- function(holdout, clean_df, ag_df) {
  ml <- holdout |>
    dplyr::filter(metric == "Cindex_5y", !is.na(value)) |>
    dplyr::transmute(source = "ML model", model, label, outcome, test_cohort,
                     metric, value, ci_lo, ci_hi)
  out <- dplyr::bind_rows(ml, pwp_benchmarks(clean_df, ag_df))
  data.table::fwrite(out, file.path(cfg$CACHE_DIR, "10_cindex_comparison.csv"))
  out
}

# Styled C-index forest — clinical-relevance discrimination zones + the hold-out
# n documented in the subtitle.
# `.discrimination_zones()` is defined in ml_11_figures.R (both are sourced).
cindex_forest <- function(cidx_cmp, holdout) {
  suppressMessages(library(ggplot2))
  cc <- cidx_cmp |>
    dplyr::filter(test_cohort == "UKB (MA PRS)", !is.na(value)) |>
    dplyr::mutate(lab = ifelse(source == "PWP benchmark", model, pretty_series(model, label)),
                  grp = ifelse(source == "PWP benchmark", "EAU/PRS PWP benchmark",
                               ifelse(grepl("with_prs", label), "ML (with PRS)", "ML (no PRS)")))
  if (!nrow(cc)) return(invisible(NULL))
  n_ho <- holdout |>
    dplyr::filter(metric == "Cindex_5y", test_cohort == "UKB (MA PRS)", !is.na(n_test_pids)) |>
    dplyr::pull(n_test_pids)
  n_ho <- if (length(n_ho)) max(n_ho, na.rm = TRUE) else NA_integer_
  ggplot(cc, aes(value, reorder(lab, value), colour = grp)) +
    .discrimination_zones() +
    geom_point(size = 2.6) +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.25, na.rm = TRUE) +
    coord_cartesian(xlim = c(0.45, 0.80)) +
    scale_colour_brewer(palette = "Set1", name = NULL) +
    labs(x = "Recurrent-event C-index (95% CI)", y = NULL,
         title = "Discrimination: ML survival models vs EAU/PRS PWP benchmarks",
         subtitle = sprintf(paste0("Zones: red <0.5 / amber 0.5–0.7 / green ≥0.7 (clinically ",
                                   "meaningful). ML C-indices: UK Biobank hold-out%s; ",
                                   "PWP benchmarks: full UKB cohort."),
                            ifelse(is.na(n_ho), "", sprintf(" (n=%s)", format(n_ho, big.mark = ","))))) +
    theme_bw() + theme(legend.position = "top")
}

# Net benefit for decision-curve analysis (binary outcome, risk score `prob`
# thresholded at each `pt`). EAU/treat-all handled by passing a 0/1 `prob`.
.net_benefit <- function(prob, actual, pt, w = NULL) {
  if (is.null(w)) w <- rep(1, length(prob))      # IPCW weights (ml_04b)
  ok <- is.finite(prob) & !is.na(actual) & is.finite(w) & w > 0
  prob <- prob[ok]; actual <- actual[ok]; w <- w[ok]
  n <- sum(w); if (!length(w) || n <= 0) return(rep(NA_real_, length(pt)))
  vapply(pt, function(t) {
    pos <- prob >= t
    tp <- sum(w[pos & actual == 1L]); fp <- sum(w[pos & actual == 0L])
    tp / n - fp / n * (t / (1 - t))
  }, numeric(1))
}

# KM (time to first subsequent event, by ML risk tertile) for the recurrent-event
# winner, and a decision curve for the primary binary winner. Writes PDFs.
# Description-paper comparator classifiers as 0/1 high-risk flags on a scored
# data frame (needs eau_high; optionally prior_gap_months, from_event_num/from_event,
# and the PRS dichotomisation columns). Degenerate classifiers are dropped unless
# include_degenerate=TRUE. Shared by the DCA/KM comparator panels.
.comparator_flags <- function(d) {
  short_months <- if (is.null(cfg$SHORT_TIME_MONTHS)) c(6, 12, 18, 24) else cfg$SHORT_TIME_MONTHS
  rd_k         <- if (is.null(cfg$RECURRENT_DISEASE_K)) c(2, 3, 4) else cfg$RECURRENT_DISEASE_K
  fen <- if ("from_event_num" %in% names(d)) d$from_event_num else d[["from_event"]]
  fl <- list()
  if ("eau_high" %in% names(d)) fl[["EAU high-risk"]] <- as.integer(d$eau_high)
  if ("prior_gap_months" %in% names(d) && any(!is.na(d$prior_gap_months)) && "eau_high" %in% names(d))
    fl <- c(fl, stats::setNames(lapply(short_months, function(m)
      pmax(d$eau_high, as.integer(!is.na(d$prior_gap_months) & d$prior_gap_months <= m), na.rm = TRUE)),
      sprintf("EAU + short-time <=%dmo", short_months)))
  if (!is.null(fen) && length(unique(fen[!is.na(fen)])) > 1L && "eau_high" %in% names(d))
    fl <- c(fl, stats::setNames(lapply(rd_k, function(k)
      pmax(d$eau_high, as.integer(fen >= k), na.rm = TRUE)),
      sprintf("EAU + recurrent-disease >=%d", rd_k)))
  prs_lab <- c(Optimal_cutpoint_ge = "PRS: Optimised cutpoint",
               Top_decile = "PRS: Top decile", Top_quartile = "PRS: Top quartile")
  pc <- intersect(names(prs_lab), names(d))
  if (length(pc)) fl <- c(fl, stats::setNames(lapply(pc, function(cn) as.integer(d[[cn]])), unname(prs_lab[pc])))
  fl
}

km_dca_for_winner <- function(winners, registry, clean_df, ag_df) {
  suppressMessages(library(ggplot2))
  ## ---- (1) KM of the recurrent-event winner by ML risk tertile ----
  agw <- winners[winners$outcome == "ag", , drop = FALSE]
  if (nrow(agw)) {
    ent  <- registry[[agw$key[1]]]
    cell <- load_cell(ent, clean_df, ag_df)
    tpp  <- cell$recipe$transform(cell$res$recipe_state,
                                  cell$df[cell$splits$test_idx, , drop = FALSE],
                                  in_training = FALSE)
    risk <- tryCatch(cell$res$final_fit$predict_risk(tpp), error = function(e) NULL)
    if (!is.null(risk) && any(is.finite(risk))) {
      o <- order(tpp$participant_id, tpp$tstart); tpp <- tpp[o, ]; risk <- risk[o]
      f1 <- !duplicated(tpp$participant_id)                 # first interval / participant
      d1 <- data.frame(time = tpp$tstop[f1], event = tpp$event[f1], risk = risk[f1])
      d1 <- d1[is.finite(d1$risk), ]
      qs <- stats::quantile(d1$risk, c(0, 1/3, 2/3, 1), na.rm = TRUE)
      d1$grp <- cut(d1$risk, unique(qs), include.lowest = TRUE,
                    labels = c("Low risk", "Mid risk", "High risk")[seq_len(length(unique(qs)) - 1)])
      sf <- survival::survfit(survival::Surv(time, event) ~ grp, data = d1)
      lr <- tryCatch(survival::survdiff(survival::Surv(time, event) ~ grp, data = d1),
                     error = function(e) NULL)
      pval <- if (!is.null(lr)) 1 - stats::pchisq(lr$chisq, length(lr$n) - 1) else NA_real_
      km <- data.frame(time = sf$time, surv = sf$surv,
                       grp = rep(sub("grp=", "", names(sf$strata)), sf$strata))
      p_km <- ggplot(km, aes(time, surv, colour = grp)) +
        geom_step(linewidth = 0.8) + ylim(0, 1) +
        coord_cartesian(xlim = c(0, cfg$PLOT_MAX_YEARS %||% 10)) +
        labs(x = "Years to next stone event", y = "Event-free probability",
             colour = "ML risk group",
             title = sprintf("KM by ML risk tertile (%s, %s)", ent$model, ent$label),
             subtitle = sprintf("log-rank p %s",
                                if (is.na(pval)) "= NA" else if (pval < 0.001) "< 0.001"
                                else paste0("= ", sprintf("%.3f", pval)))) +
        theme_bw()
      ggplot2::ggsave(file.path(cfg$OUT_DIR, "km_ml_risk_tertiles.pdf"), p_km, width = 7, height = 5)
      vlog("KM by ML risk tertile saved (log-rank p ",
           if (is.na(pval)) "NA" else sprintf("%.3g", pval), ")", level = "ok")
      # comparator KM: time-to-next-event stratified by EAU / recurrent-disease group
      cf <- .comparator_flags(tpp[f1, , drop = FALSE])
      for (nm in intersect(c("EAU high-risk", "EAU + recurrent-disease >=2"), names(cf))) {
        gg <- factor(ifelse(cf[[nm]] == 1L, "High risk", "Low risk"), levels = c("Low risk", "High risk"))
        dc <- data.frame(time = tpp$tstop[f1], event = tpp$event[f1], gg = gg)
        dc <- dc[!is.na(dc$gg), ]; if (length(unique(dc$gg)) < 2L) next
        sfc <- survival::survfit(survival::Surv(time, event) ~ gg, data = dc)
        lrc <- tryCatch(survival::survdiff(survival::Surv(time, event) ~ gg, data = dc), error = function(e) NULL)
        pvc <- if (!is.null(lrc)) 1 - stats::pchisq(lrc$chisq, length(lrc$n) - 1) else NA_real_
        kmc <- data.frame(time = sfc$time, surv = sfc$surv,
                          gg = rep(sub("gg=", "", names(sfc$strata)), sfc$strata))
        p_c <- ggplot(kmc, aes(time, surv, colour = gg)) + geom_step(linewidth = 0.8) + ylim(0, 1) +
          coord_cartesian(xlim = c(0, cfg$PLOT_MAX_YEARS %||% 10)) +
          labs(x = "Years to next stone event", y = "Event-free probability", colour = nm,
               title = sprintf("KM by %s", nm),
               subtitle = sprintf("log-rank p %s", if (is.na(pvc)) "= NA"
                                  else if (pvc < 0.001) "< 0.001" else paste0("= ", sprintf("%.3f", pvc)))) +
          theme_bw()
        ggplot2::ggsave(file.path(cfg$OUT_DIR, sprintf("km_comparator_%s.pdf",
                        gsub("[^a-z0-9]+", "_", tolower(nm)))), p_c, width = 7, height = 5)
      }
    }
    rm(cell); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }
  # NB: decision curves are produced separately by dca_plot() in the per-event /
  # any-event results sections (so they display inline under each analysis type).
  invisible(TRUE)
}

# Decision-curve for the per-event OR any-event binary winner + every comparator
# classifier (net benefit vs threshold). Returns the ggplot AND writes the PDF/CSV,
# so it can be displayed inline in the per-event / any-event results sections.
dca_plot <- function(winners, registry, clean_df, ag_df, scope = c("per_event", "any_event")) {
  suppressMessages(library(ggplot2))
  scope <- match.arg(scope)
  pat       <- if (scope == "per_event") "^from_event[0-9]+_rec_def" else "^from_eventAny_rec_def"
  title_tag <- if (scope == "per_event") "per-event" else "any-event"
  w <- winners[grepl(pat, winners$outcome), , drop = FALSE]
  if (!nrow(w)) return(invisible(NULL))
  ent <- registry[[w$key[1]]]; if (is.null(ent)) return(invisible(NULL))
  cell <- load_cell(ent, clean_df, ag_df)
  on.exit({ rm(cell); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE) }, add = TRUE)
  tpp  <- cell$recipe$transform(cell$res$recipe_state,
                                cell$df[cell$splits$test_idx, , drop = FALSE], in_training = FALSE)
  prob <- tryCatch(cell$res$final_fit$predict_risk(tpp), error = function(e) NULL)
  if (!is.null(prob)) prob <- apply_platt(cell$res$platt, prob)   # calibrated probabilities for DCA
  y    <- suppressWarnings(as.integer(tpp$actual))
  if (is.null(prob) || length(unique(y[!is.na(y)])) < 2L) return(invisible(NULL))
  wt <- if ("ipcw" %in% names(tpp)) as.numeric(tpp$ipcw) else rep(1, length(y))
  pt <- seq(0.01, 0.6, by = 0.01)
  prev <- { o <- !is.na(y) & wt > 0; sum(wt[o] * y[o]) / sum(wt[o]) }   # IPCW base rate
  dca <- dplyr::bind_rows(
    tibble::tibble(pt, nb = .net_benefit(prob, y, pt, wt), strat = sprintf("ML model (%s)", ent$model)),
    tibble::tibble(pt, nb = prev - (1 - prev) * (pt / (1 - pt)), strat = "Follow-up all"),
    tibble::tibble(pt, nb = 0, strat = "Follow-up none"))
  cf <- .comparator_flags(tpp)                           # EAU ± short-time ± recurrent-disease, PRS dich
  for (nm in names(cf))
    dca <- dplyr::bind_rows(dca, tibble::tibble(pt, nb = .net_benefit(as.numeric(cf[[nm]]), y, pt, wt), strat = nm))
  data.table::fwrite(dca, file.path(cfg$CACHE_DIR, sprintf("10_dca_%s.csv", scope)))
  # Same house style as dca_panels().
  p <- ggplot(dca, aes(pt, nb, colour = strat)) +
    geom_line(linewidth = 0.8) +
    coord_cartesian(xlim = c(0, 0.6), ylim = c(-0.02, max(dca$nb, na.rm = TRUE))) +
    geom_vline(xintercept = 0.2, linetype = "dashed", colour = "grey30") +
    labs(x = "Probability of Recurrence Threshold", y = "Net Benefit", colour = NULL,
         title = sprintf("Decision curve — %s winner: %s (%s)", title_tag, ent$model, ent$label)) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom", legend.text = element_text(size = 8))
  ggplot2::ggsave(file.path(cfg$OUT_DIR, sprintf("dca_winner_%s.pdf", scope)), p, width = 8, height = 5)
  vlog("Decision curve (", title_tag, " winner + comparators) saved", level = "ok")
  p
}
