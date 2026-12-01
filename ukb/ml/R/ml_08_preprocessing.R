## ml_08_preprocessing.R: patient-blocked train/calibration/validation/test splits,
## MICE recipes fitted on training rows only, and the feature-group manifest.
## Class imbalance is handled inside the learners (XGBoost scale_pos_weight,
## balanced random-forest sampling), not by resampling.

## ---- patient-blocked splits ----------------------------------------------
make_patient_blocked_split <- function(data, id_col = "participant_id",
                                       outcome_col,
                                       outcome_kind = c("binary", "ag"),
                                       k = cfg$K_FOLDS,
                                       calib_frac = cfg$CALIB_FRAC %||% 0.10,
                                       valid_frac = cfg$VALID_FRAC %||% 0.10,
                                       test_frac  = cfg$TEST_FRAC  %||% 0.10,
                                       seed = cfg$SEED) {
  outcome_kind <- match.arg(outcome_kind)
  stopifnot(id_col %in% names(data), outcome_col %in% names(data))
  set.seed(seed)
  pid_outcome <- data |>
    dplyr::group_by(.data[[id_col]]) |>
    dplyr::summarise(.y = max(.data[[outcome_col]], na.rm = TRUE), .groups = "drop") |>
    dplyr::filter(is.finite(.y)) |>
    dplyr::mutate(.y = factor(ifelse(.y >= 1, "pos", "neg"), levels = c("neg", "pos")))
  pids <- pid_outcome[[id_col]]; y <- pid_outcome$.y
  # Carve test, then validation, then calibration (stratified on the participant-level
  # outcome); the remainder is training. Each participant lands in exactly one set.
  carve <- function(pool, yp, frac_total, denom) {
    if (frac_total <= 0 || length(pool) < 2L) return(integer(0))
    sel <- caret::createDataPartition(yp, p = min(0.99, frac_total / denom),
                                      list = FALSE, times = 1)[, 1]
    sel
  }
  s_test <- carve(pids, y, test_frac, 1)
  test_pids <- pids[s_test]; rem <- setdiff(seq_along(pids), s_test)
  s_val  <- carve(pids[rem], y[rem], valid_frac, 1 - test_frac)
  val_pids <- pids[rem][s_val]; rem2 <- rem[-s_val]
  s_cal  <- carve(pids[rem2], y[rem2], calib_frac, 1 - test_frac - valid_frac)
  cal_pids <- pids[rem2][s_cal]
  train_pids <- pids[rem2][-s_cal]
  ix <- function(p) which(data[[id_col]] %in% p)
  train_idx <- ix(train_pids); cal_idx <- ix(cal_pids)
  val_idx   <- ix(val_pids);   test_idx <- ix(test_pids)
  # Inner CV folds are built within the training set only (hyperparameter tuning).
  cv_holdout <- caret::groupKFold(data[[id_col]][train_idx], k = k)
  folds <- lapply(cv_holdout, function(in_idx) {
    val_idx_rel <- setdiff(seq_along(train_idx), in_idx)
    list(train_rows = train_idx[in_idx],
         val_rows   = train_idx[val_idx_rel],
         train_pids = unique(data[[id_col]][train_idx[in_idx]]),
         val_pids   = unique(data[[id_col]][train_idx[val_idx_rel]]))
  })
  vlog("split [", outcome_col, ", ", outcome_kind, "]: ",
       length(train_pids), " train / ", length(cal_pids), " calib / ",
       length(val_pids), " valid / ", length(test_pids), " test participants (",
       length(train_idx), "/", length(cal_idx), "/", length(val_idx), "/", length(test_idx),
       " rows); ", length(folds), "-fold inner CV on train", level = "ok")
  list(train_pids = train_pids, cal_pids = cal_pids, val_pids = val_pids, test_pids = test_pids,
       train_idx = train_idx, cal_idx = cal_idx, val_idx = val_idx, test_idx = test_idx,
       folds = folds)
}

verify_no_pid_overlap <- function(splits) {
  sets <- list(splits$train_pids, splits$cal_pids, splits$val_pids, splits$test_pids)
  for (i in seq_along(sets)) for (j in seq_along(sets)) if (i < j)
    stopifnot(length(intersect(sets[[i]], sets[[j]])) == 0L)
  for (f in splits$folds) {
    stopifnot(length(intersect(f$train_pids, f$val_pids)) == 0L)
    stopifnot(all(f$val_pids %in% splits$train_pids))
  }
  vlog("split: verified no participant overlap (train/calib/valid/test all disjoint)", level = "ok")
  invisible(TRUE)
}

build_inner_folds <- function(data, row_idx, k = cfg$INNER_K,
                              id_col = "participant_id", seed = cfg$SEED) {
  set.seed(seed)
  inner <- caret::groupKFold(data[[id_col]][row_idx], k = k)
  lapply(inner, function(in_idx) setdiff(seq_along(row_idx), in_idx))
}

## ---- leak-free MICE imputation -------------------------------------------
# mice sees only "live" columns (some observed values, not constant); everything
# else is median/mode-filled from training statistics, and a mice failure degrades
# to median/mode. apply_new() is built from a captured environment so the same body
# serves new fits and recipe states loaded from cache (repair_mice_state()).
.make_apply_new <- function(e) {
  force(e)
  function(df_new) {
    df_new <- get(".ensure_cols", e)(df_new)
    pcols <- get("predictor_cols", e)
    if (nrow(df_new) == 0) return(df_new[, pcols, drop = FALSE])
    out  <- get("fill_stat", e)(df_new)          # median/mode everywhere first
    live <- get("live", e); Xlive <- get("Xlive", e); im <- get("imp", e)
    Xnew_live <- df_new[, live, drop = FALSE]
    if (!all(stats::complete.cases(Xnew_live))) {
      n_tr <- nrow(Xlive); n_nw <- nrow(Xnew_live)
      # `ignore = TRUE` rows are imputed but do not inform the imputation model,
      # so training rows are FALSE and the new rows TRUE.
      imp_new <- if (n_nw < 1L) NULL else tryCatch(
        mice::mice(rbind(Xlive, Xnew_live), m = get("m", e), maxit = get("maxit", e),
                   method = im$method, predictorMatrix = im$predictorMatrix,
                   seed = get("seed", e), printFlag = FALSE,
                   ignore = c(rep(FALSE, n_tr), rep(TRUE, n_nw))),
        error = function(err) { vlog("recipe: apply-time mice failed (",
                                     conditionMessage(err), ") -> median/mode fill",
                                     level = "warn"); NULL })
      if (!is.null(imp_new))
        Xnew_live <- mice::complete(imp_new, action = 1L)[(n_tr + 1L):(n_tr + n_nw), live, drop = FALSE]
      else
        Xnew_live <- out[, live, drop = FALSE]
    }
    out[, live] <- Xnew_live
    st <- get(".stat", e)
    for (cn in live) if (anyNA(out[[cn]])) {
      sv <- st[[cn]]; if (length(sv) == 0L || is.na(sv)) sv <- if (is.numeric(out[[cn]])) 0 else NA
      out[[cn]][is.na(out[[cn]])] <- sv
    }
    out[, pcols, drop = FALSE]
  }
}

# Rebuild apply_new() on a recipe_state loaded from cache.
repair_mice_state <- function(state) {
  if (is.null(state) || is.null(state$imp)) return(state)
  im <- state$imp
  if (!identical(im$kind, "mice") || !is.function(im$apply_new)) return(state)
  e <- environment(im$apply_new)
  need <- c("predictor_cols", "live", "Xlive", "imp", "m", "maxit", "seed",
            "fill_stat", ".ensure_cols", ".stat")
  if (!all(vapply(need, exists, logical(1), envir = e, inherits = FALSE))) return(state)
  im$apply_new <- .make_apply_new(e)
  state$imp <- im
  state
}

fit_mice_train <- function(train_df, predictor_cols,
                           m = cfg$MICE_M %||% 5L, maxit = cfg$MICE_MAXIT %||% 2L,
                           method = "rf", fallback_method = "pmm", seed = cfg$SEED) {
  predictor_cols <- intersect(predictor_cols, names(train_df))
  X <- train_df[, predictor_cols, drop = FALSE]

  # Predictors absent from new data are added as all-NA (and reported).
  .ensure_cols <- function(df_new) {
    miss <- setdiff(predictor_cols, names(df_new))
    if (length(miss)) {
      vlog("recipe: ", length(miss), " predictor(s) missing from new data (",
           paste(utils::head(miss, 5), collapse = ", "), ") -> filled NA", level = "warn")
      for (cn in miss) df_new[[cn]] <- NA
    }
    df_new
  }

  # TRAIN-derived median (numeric) / mode (categorical) for the fallback path.
  .stat <- stats::setNames(lapply(predictor_cols, function(cn) {
    v <- X[[cn]]
    if (is.numeric(v)) stats::median(v, na.rm = TRUE)
    else { tb <- sort(table(v), decreasing = TRUE); if (length(tb)) names(tb)[1] else NA }
  }), predictor_cols)
  fill_stat <- function(df_new) {                  # median/mode-fill every NA
    out <- .ensure_cols(df_new)[, predictor_cols, drop = FALSE]
    for (cn in predictor_cols) if (anyNA(out[[cn]])) {
      s <- .stat[[cn]]
      if (length(s) == 0L || is.na(s)) s <- if (is.numeric(out[[cn]])) 0 else NA
      out[[cn]][is.na(out[[cn]])] <- s
    }
    out
  }

  if (all(stats::complete.cases(X))) {
    vlog("mice: no missing values in ", length(predictor_cols),
         " predictors -> skipping imputation")
    return(list(kind = "noop", cols = predictor_cols,
                apply_new = function(df_new) .ensure_cols(df_new)[, predictor_cols, drop = FALSE]))
  }

  # Columns mice can use: some observed values and not constant.
  live <- predictor_cols[vapply(predictor_cols, function(cn) {
    ok <- X[[cn]][!is.na(X[[cn]])]
    length(ok) > 0L && length(unique(ok)) > 1L
  }, logical(1))]
  miss_live <- live[vapply(live, function(cn) anyNA(X[[cn]]), logical(1))]

  # mice needs >= 2 live predictors and >= 1 with missingness; otherwise median/mode.
  if (length(live) < 2L || length(miss_live) == 0L) {
    vlog("mice: only ", length(live), " usable predictor(s), ", length(miss_live),
         " with missingness -> median/mode fallback", level = "warn")
    return(list(kind = "fallback", cols = predictor_cols, apply_new = fill_stat))
  }

  Xlive <- X[, live, drop = FALSE]
  vlog("mice: fitting on TRAIN only (", length(live), " usable / ",
       length(predictor_cols), " predictors, ",
       sprintf("%.1f%%", 100 * mean(is.na(Xlive))), " missing in usable set, m=", m,
       " maxit=", maxit, " method=", method, ") ...")
  # The rf engine fails when collinearity removal strips all predictors from a
  # target, so it falls back to predictive mean matching, then to median/mode.
  .try_mice <- function(meth) tryCatch(
    mice::mice(Xlive, m = m, maxit = maxit, method = meth, seed = seed, printFlag = FALSE),
    error = function(e) { vlog("mice(", meth, ") failed: ", conditionMessage(e), level = "warn"); NULL })
  imp <- .try_mice(method)
  if (is.null(imp) && !is.null(fallback_method) && !identical(fallback_method, method)) {
    vlog("mice: retrying with '", fallback_method, "' engine", level = "warn")
    imp <- .try_mice(fallback_method); if (!is.null(imp)) method <- fallback_method
  }
  if (is.null(imp)) {
    vlog("mice: all engines failed -> median/mode fallback", level = "warn")
    return(list(kind = "fallback", cols = predictor_cols, apply_new = fill_stat))
  }
  vlog("mice: fitted with '", method, "' engine", level = "ok")

  apply_new <- .make_apply_new(environment())

  list(kind = "mice", imp = imp, cols = predictor_cols, live = live, apply_new = apply_new)
}

fit_scaler_train <- function(train_df, cols) {
  cols <- intersect(cols, names(train_df))
  list(cols = cols,
       mu = vapply(cols, function(cn) mean(train_df[[cn]], na.rm = TRUE), numeric(1)),
       sd = vapply(cols, function(cn) { s <- stats::sd(train_df[[cn]], na.rm = TRUE)
                   if (!is.finite(s) || s == 0) 1 else s }, numeric(1)))
}
apply_scaler <- function(scaler, df_new) {
  for (cn in scaler$cols) df_new[[cn]] <- (df_new[[cn]] - scaler$mu[[cn]]) / scaler$sd[[cn]]
  df_new
}

## ---- recipe API (fit on train, transform val/test) -----------------------
# No resampling for class imbalance (it would distort predicted probabilities);
# imbalance is handled inside the learners. `oversample` is accepted but unused.
make_binary_recipe <- function(feat_cols, outcome_col = "actual",
                               oversample = FALSE, seed = cfg$SEED) {
  list(
    fit = function(train_df) {
      list(imp = fit_mice_train(train_df, feat_cols, seed = seed),
           feat_cols = feat_cols, outcome_col = outcome_col, seed = seed)
    },
    transform = function(state, df_new, in_training = FALSE) {
      X   <- state$imp$apply_new(df_new)
      out <- cbind(X, df_new[, setdiff(names(df_new), names(X)), drop = FALSE])
      if (state$outcome_col %in% names(out))
        out[[state$outcome_col]] <- as.integer(out[[state$outcome_col]])
      out                                  # participant_id retained for grouping
    })
}

make_survival_recipe <- function(feat_cols, seed = cfg$SEED) {
  list(
    fit = function(train_df) list(imp = fit_mice_train(train_df, feat_cols, seed = seed),
                                  feat_cols = feat_cols, seed = seed),
    transform = function(state, df_new, in_training = FALSE) {
      X <- state$imp$apply_new(df_new)
      cbind(X, df_new[, setdiff(names(df_new), names(X)), drop = FALSE])
    })
}

## ---- feature-group manifest ----------------------------------------------
# Returns a named list of feature-column vectors present in the cleaned table `df`.
# Features with no All of Us equivalent (Townsend index, spot-urine panel) are
# excluded at construction, so every fitted model can be externally validated.
.NO_AOU_EQUIVALENT <- c("townsend", "na_urine", "k_urine", "creatinine_urine")

build_feature_groups <- function(df) {
  # Requested features absent from the frame are reported, not silently dropped.
  pr <- function(x) {
    miss <- setdiff(x, names(df))
    if (length(miss))
      vlog("feature groups: requested but ABSENT from the frame -- ",
           paste(miss, collapse = ", "), level = "warn")
    intersect(x, names(df))
  }
  # genetics = the continuous PRS only (UKB score on training rows, AoU score swapped
  # onto test rows in ml_09). Its six dichotomisations are comparator classifiers
  # (ml_10/ml_11/ml_18), not features. Genetic PCs are not used.
  genetics <- pr("PRS_cont")
  # age_lt_25 sits here so it reaches the comprehensive (prediction-only) sets; it
  # is kept out of `clinical`, which is read term-by-term.
  demographics_anthro <- setdiff(pr(c("age_at_first_stone", "age_lt_25", "sex",
                              anthro_feature_cols, demographics_anthro_from_diet)),
                              .NO_AOU_EQUIVALENT)
  serum   <- setdiff(pr(serum_feature_cols), .NO_AOU_EQUIVALENT)
  # The EAU components are features; eau_high (their composite) is not, and is
  # used as the guideline comparator in ml_18.
  comorb  <- pr(eau_cond_cols)
  # Recurrent UTI is entered on its own, outside the EAU block.
  uti_cov <- pr(uti_col)
  # Clinical block, read term-by-term: graded EAU exposure (n_eau_components, in
  # place of eau_high), continuous months since the previous stone, age (continuous
  # only; age_lt_25 is a function of it), sex, and the intervention at the starting
  # stone (last_stone_*, ml_04).
  clinical<- pr(c("n_eau_components", "prior_gap_months", "age_at_first_stone", "sex",
                  last_stone_cols))
  # Single-exposure block for the per-component hazard ratio.
  eau_components <- pr("n_eau_components")
  # Dietary variables are descriptive only and enter no feature group (blood pressure
  # and Townsend come from the diet extract but are demographic). n_eau_components is
  # excluded from the comprehensive sets, which already hold its 21 component flags.
  all_portable <- unique(setdiff(c(demographics_anthro, serum, comorb, clinical, uti_cov),
                                 "n_eau_components"))
  # The comprehensive set plus the PRS; the two differ only by the genetics block.
  all_portable_prs <- unique(c(all_portable, genetics))
  # Aliases of the two portable sets; ml_09 registers only the portable names.
  all_no_prs   <- all_portable
  all_with_prs <- all_portable_prs
  groups <- list(
    demographics_anthro = demographics_anthro,
    serum               = serum,
    genetics            = genetics,
    comorbidities_eau   = comorb,
    uti                 = uti_cov,
    clinical            = clinical,
    eau_components      = eau_components,
    all_no_prs          = all_no_prs,
    all_with_prs        = all_with_prs,
    all_portable        = all_portable,
    all_portable_prs    = all_portable_prs)

  # ---- DR-derived groups (present only after ml_dr.R has attached columns) --
  umapG   <- grep("^umapG_",     names(df), value = TRUE)
  umapS   <- grep("^umapSerum_", names(df), value = TRUE)
  umapGen <- grep("^umapGen_",   names(df), value = TRUE)
  if (length(umapG))   groups$umap_global   <- umapG
  if (length(umapS))   groups$umap_serum    <- umapS
  if (length(umapGen)) groups$umap_genetics <- umapGen
  # decorrelated_all = corr/NZV-filtered all_with_prs (filter applied in ml_dr.R;
  # the retained set is cached and read here if available).
  dec_path <- file.path(cfg$CACHE_DIR, "dr_decorrelated_cols.txt")
  if (file.exists(dec_path)) {
    dec <- intersect(readLines(dec_path), names(df))
    if (length(dec)) groups$decorrelated_all <- dec
  }

  # drop any empty group (e.g. genetics if the PRS is absent)
  groups <- groups[vapply(groups, length, integer(1)) > 0L]
  vlog("feature groups (", length(groups), "): ",
       paste(sprintf("%s=%d", names(groups),
                     vapply(groups, length, integer(1))), collapse = ", "),
       level = "ok")
  groups
}
