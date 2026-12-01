## =============================================================================
## ml_12_export.R — writes the selected UKB-trained models as portable bundles
## (fit + training recipe state + feature list + frozen thresholds) to
## cfg$OUT_DIR/models/ with a manifest, and provides score_model_bundle().
## XGBoost boosters are stored as raw bytes (xgb.save.raw) and rebuilt at score time.
## =============================================================================

.XGB_KINDS <- c("xgb_binary", "xgb_ag")

# Operating points (rule-out / balanced / rule-in) derived on the validation
# split (ml_10), frozen into the bundle so the external site applies the same thresholds.
.stored_operating_points <- function(entry,
                                     metrics_csv = file.path(cfg$CACHE_DIR,
                                                             "10_holdout_metrics.csv")) {
  if (!file.exists(metrics_csv)) return(NULL)
  m <- tryCatch(data.table::fread(metrics_csv), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  r <- m[m$split == "validation" & m$model == entry$model &
         m$label == entry$label & m$outcome == entry$outcome &
         grepl("^Cutpoint_", m$metric), ]
  if (!nrow(r)) return(NULL)
  v <- stats::setNames(as.numeric(r$value), sub("^Cutpoint_", "", r$metric))
  v <- v[c("rule_out", "balanced", "rule_in")]
  if (all(is.na(v))) NULL else as.list(v)
}

# Three-tier cut points, frozen on the same validation split.
.stored_tier_cuts <- function(entry,
                              metrics_csv = file.path(cfg$CACHE_DIR,
                                                      "10_holdout_metrics.csv")) {
  if (!file.exists(metrics_csv)) return(NULL)
  m <- tryCatch(data.table::fread(metrics_csv), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  r <- m[m$split == "validation" & m$model == entry$model &
         m$label == entry$label & m$outcome == entry$outcome &
         grepl("^TierCut_", m$metric), ]
  if (!nrow(r)) return(NULL)
  v <- stats::setNames(as.numeric(r$value), sub("^TierCut_", "", r$metric))
  v <- v[c("low", "high")]
  if (all(is.na(v))) NULL else as.list(v)
}

# Bundle one finished cell (looked up from the registry) into a portable object.
export_model_bundle <- function(key, entry, clean_df, ag_df) {
  cell <- load_cell(entry, clean_df, ag_df)
  fit  <- cell$res$final_fit
  bundle <- list(
    key          = key,
    model        = entry$model,
    label        = entry$label,
    outcome      = entry$outcome,
    kind         = fit$kind,
    feat_cols    = fit$feat_cols %||% cell$fc,
    recipe       = cell$recipe,             # transform() closure (pure R; serialises)
    recipe_state = cell$res$recipe_state,   # MICE imputation fit on UKB training
    fit          = fit,                     # rf/rsf/coxph survive saveRDS; xgb via raw below
    platt        = cell$res$platt,          # Platt recalibration (binary; NULL for survival)
    is_binary    = identical(entry$kind, "binary"),
    operating_points = .stored_operating_points(entry),   # frozen on validation
    tier_cuts        = .stored_tier_cuts(entry),         # ditto, 3-tier scheme
    best_hp      = entry$best_hp,
    best_cv_metric = entry$best_cv_metric,
    prs_source   = "UKB / MA-discovered PRS (training cohort)",
    trained_n    = length(cell$splits$train_idx),
    n_features   = length(fit$feat_cols %||% cell$fc),
    saved_with   = list(R = R.version.string,
                        xgboost  = tryCatch(as.character(utils::packageVersion("xgboost")), error = function(e) NA),
                        survival = tryCatch(as.character(utils::packageVersion("survival")), error = function(e) NA)))
  if (fit$kind %in% .XGB_KINDS && !is.null(fit$model))
    bundle$xgb_raw <- xgboost::xgb.save.raw(fit$model)   # pointer-safe serialisation
  # Deep-learning models: carry the pickled network and the training column order;
  # scoring uses .dl_direct_predict(), so fit$x / fit$y are not needed.
  if (!is.null(fit$py_raw) && length(fit$py_raw)) {
    # The network is written as a sibling .pkl by export_winners(), so the .rds
    # holds nothing Python-derived.
    bundle$dl_raw     <- fit$py_raw
    bundle$dl_pickle  <- NA_character_        # filled in by export_winners()
    bundle$dl_bytes   <- length(fit$py_raw)   # integrity check at load time
    bundle$dl_xnames  <- as.character(fit$xnames %||% fit$feat_cols)
    # The fitted object is dropped: a reloaded reticulate handle is unsafe to keep in scope.
    bundle$fit <- list(kind = fit$kind, feat_cols = fit$feat_cols,
                       note = paste("fitted object omitted: a serialised reticulate",
                                    "handle is unsafe to load. Scored via",
                                    "dl_direct_predict(dl_raw, dl_xnames, newdata)."))
  }
  bundle
}

# Write dir/manifest.csv by merging on `key`: new rows win, rows whose bundle
# file is missing are dropped, and an unreadable existing file is replaced.
.write_manifest <- function(manifest, dir) {
  mf  <- file.path(dir, "manifest.csv")
  out <- manifest
  if (file.exists(mf)) {
    prev <- tryCatch(tibble::as_tibble(data.table::fread(mf)),
                     error = function(e) NULL)
    if (!is.null(prev) && nrow(prev) && "key" %in% names(prev)) {
      keep <- prev[!prev$key %in% manifest$key, , drop = FALSE]
      if (nrow(keep) && "file" %in% names(keep))
        keep <- keep[file.exists(file.path(dir, keep$file)), , drop = FALSE]
      out <- dplyr::bind_rows(manifest, keep)
      if (nrow(keep))
        vlog("manifest: merged ", nrow(manifest), " new + ", nrow(keep),
             " retained = ", nrow(out), " row(s)", level = "ok")
    }
  }
  if ("key" %in% names(out)) out <- out[order(out$key), , drop = FALSE]
  data.table::fwrite(out, mf)
  invisible(out)
}

# Export the winners (+ any extra keys) to cfg$OUT_DIR/models/ as one .rds per
# model, plus a manifest.
export_winners <- function(winners, registry, clean_df, ag_df,
                           extra_keys = NULL, dir = file.path(cfg$OUT_DIR, "models")) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  keys <- unique(c(winners$key, extra_keys))
  keys <- keys[keys %in% names(registry)]
  man <- list()
  for (k in keys) {
    b <- tryCatch(export_model_bundle(k, registry[[k]], clean_df, ag_df),
                  error = function(e) { vlog("export failed ", k, ": ",
                                             conditionMessage(e), level = "warn"); NULL })
    if (is.null(b)) next
    fn <- paste0("model_", k, ".rds")
    if (!is.null(b$dl_raw) && length(b$dl_raw)) {
      pk <- paste0("model_", k, ".pkl")
      writeBin(b$dl_raw, file.path(dir, pk))
      b$dl_pickle <- pk
      # Also extract the bare weights to an .npz that numpy alone can score
      # (python/dl_weights.py); the .pkl needs pycox to unpickle.
      b$dl_weights <- tryCatch({
        np <- paste0("model_", k, "_weights.npz")
        reticulate::import_from_path("dl_weights", path = "python")$save(
          b$dl_raw, file.path(dir, np), xnames = b$dl_xnames, kind = b$model)
        vlog("  weights -> ", np, " (numpy-only, no pycox needed)", level = "ok")
        np
      }, error = function(e) {
        vlog("  weight extraction failed (", conditionMessage(e),
             "); .pkl will require pycox at the far end", level = "warn")
        NA_character_
      })
      b$dl_raw <- NULL          # the bytes live in the .pkl now, not the .rds
      vlog("  wrote python network -> ", pk, " (",
           sprintf("%.1f MB", b$dl_bytes / 1048576), ")", level = "ok")
    }
    saveRDS(b, file.path(dir, fn))
    man[[length(man) + 1L]] <- tibble::tibble(
      key = k, model = b$model, label = b$label, outcome = b$outcome, kind = b$kind,
      n_features = b$n_features, best_cv_metric = b$best_cv_metric,
      portable_xgb = !is.null(b$xgb_raw), file = fn)
    vlog("exported model bundle -> ", fn, level = "ok")
  }
  manifest <- dplyr::bind_rows(man)
  # merge into any existing manifest on `key`
  if (nrow(manifest)) .write_manifest(manifest, dir)
  vlog("export_winners: ", nrow(manifest), " model bundle(s) written to ", dir, level = "step")
  manifest
}

# Score new data (e.g. AoU) with a saved bundle. `newdata` must contain the raw
# feature columns the model expects (missing ones are NA-filled by the recipe);
# the recipe imputes them with the UKB-training statistics. Returns risk/probability:
#   binary models  -> P(>=k subsequent events @5y)
#   survival models-> linear-predictor / relative risk (higher = higher rate)
# `model_dir` is where the bundle's sibling files live (the .pkl for a DL model).
score_model_bundle <- function(bundle, newdata, model_dir = ".") {
  pp <- bundle$recipe$transform(bundle$recipe_state, newdata, in_training = FALSE)
  pred <- if (!is.null(bundle$xgb_raw)) {            # rebuild booster from portable raw
    booster <- xgboost::xgb.load.raw(bundle$xgb_raw)
    fc <- intersect(bundle$feat_cols, names(pp))
    as.numeric(predict(booster, xgboost::xgb.DMatrix(as.matrix(pp[, fc, drop = FALSE]))))
  } else if (!is.null(bundle$dl_pickle) || !is.null(bundle$dl_raw)) {
    raw <- bundle$dl_raw
    if (is.null(raw) && !is.na(bundle$dl_pickle)) {
      f <- file.path(model_dir, bundle$dl_pickle)
      if (!file.exists(f))
        stop("DL bundle references ", bundle$dl_pickle, " but it is not in ",
             normalizePath(model_dir, mustWork = FALSE),
             " -- the .pkl must travel WITH the .rds")
      raw <- readBin(f, "raw", n = file.size(f))
      if (!is.null(bundle$dl_bytes) && length(raw) != bundle$dl_bytes)
        stop("DL pickle size mismatch for ", bundle$dl_pickle, ": expected ",
             bundle$dl_bytes, " bytes, found ", length(raw))
    }
    .dl_direct_predict(raw, bundle$dl_xnames, pp)
  } else bundle$fit$predict_risk(pp)                 # rf / rsf / coxph closures
  # binary models: return Platt-calibrated probabilities (apply_platt is a no-op
  # if no calibrator was stored). Survival risk scores pass through unchanged.
  if (isTRUE(bundle$is_binary)) pred <- apply_platt(bundle$platt, pred)
  pred
}
