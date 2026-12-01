## ml_13_nested_cv.R: nested cross-validation for the winning cells. The outer loop
## reuses the patient-blocked training folds; within each outer training portion a
## fresh cfg$NESTED_INNER_K-fold grid search selects hyperparameters, and the refit is
## scored on the outer fold. The test split is not used. Scope: cfg$NESTED_SCOPE, cfg$NESTED_SKIP_MODELS.

## Splits-like object confined to `rows`, with patient-blocked inner folds, so the
## inner grid search reuses run_cv() unchanged.
.nested_inner_splits <- function(data, rows, k = cfg$NESTED_INNER_K %||% 3L,
                                 id_col = "participant_id", seed = cfg$SEED) {
  set.seed(seed)
  inner <- caret::groupKFold(data[[id_col]][rows], k = k)
  folds <- lapply(inner, function(in_rel)
    list(train_rows = rows[in_rel],
         val_rows   = rows[setdiff(seq_along(rows), in_rel)]))
  list(train_idx = rows, test_idx = integer(0), folds = folds)
}

## Fitter and grid are resolved from the model name; lasso/boruta cells are
## selected feature sets fitted with xgboost, as in ml_09.
.nested_fitter_grid <- function(entry) {
  is_binary <- identical(entry$kind, "binary")
  switch(entry$model,
    rf       = list(fit_rf_binary,  rf_bin_grid),
    xgb      = list(fit_xgb_binary, xgb_grid),
    rsf      = list(fit_rsf,        rsf_grid),
    xgb_ag   = list(fit_xgb_ag,     xgb_grid),
    pwp_gt   = list(fit_pwp_gt,     pwp_grid),
    pwp_tt   = list(fit_pwp_tt,     pwp_grid),
    cpiu_xgb = list(fit_cpiu_xgb,   cpiu_xgb_grid),
    cpiu_rf  = list(fit_cpiu_rf,    cpiu_rf_grid),
    deephit  = list(fit_deephit,    deephit_grid),
    deepsurv = list(fit_deepsurv,   deepsurv_grid),
    # selected-feature cells (lasso / boruta) are xgboost on the selected set
    list(if (is_binary) fit_xgb_binary else fit_xgb_ag, xgb_grid))
}

## One cell -> one score per outer fold.
nested_cv_for_cell <- function(entry, clean_df, ag_df) {
  is_binary <- identical(entry$kind, "binary")
  prep <- tryCatch(
    .get_prepared(if (is_binary) "binary" else "ag", clean_df, ag_df,
                  entry$feat_cols, entry$prep_key, entry$outcome_col),
    error = function(e) { vlog("nested CV: cannot prepare ", entry$prep_key, ": ",
                               conditionMessage(e), level = "warn"); NULL })
  if (is.null(prep)) return(rep(NA_real_, cfg$K_FOLDS %||% 5L))
  fg <- .nested_fitter_grid(entry)
  fitter <- fg[[1]]; grid <- fg[[2]]
  out_col   <- entry$outcome_col
  metric_fn <- if (is_binary) function(d, p) auc_binary(d[[out_col]], p)
               else           function(d, p) cindex_survival(d, p)

  vapply(seq_along(prep$splits$folds), function(i) {
    f <- prep$splits$folds[[i]]
    tryCatch({
      sp  <- .nested_inner_splits(prep$df, f$train_rows, seed = (cfg$SEED %||% 42L) + i)
      res <- run_cv(prep$df, sp, fitter, grid, prep$recipe,
                    feat_cols = prep$fc, metric_fn = metric_fn,
                    outcome_type = if (is_binary) "binary" else "ag",
                    outcome_col = out_col)
      val_pp <- prep$recipe$transform(res$recipe_state,
                                      prep$df[f$val_rows, , drop = FALSE],
                                      in_training = FALSE)
      # outer folds are REPORTED on the same metric as the hold-out: cindex_5y
      # for the recurrent-event cells (metric_fn above stays the tuning metric)
      m <- if (is_binary) metric_fn(val_pp, res$final_fit$predict_risk(val_pp))
           else cindex_5y(val_pp, res$final_fit$predict_risk(val_pp))
      if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
      m
    }, error = function(e) {
      vlog("nested CV outer fold ", i, " failed for ", entry$tag %||% "?", ": ",
           conditionMessage(e), level = "warn")
      NA_real_
    })
  }, numeric(1))
}

## Drive nested CV across the registry and write the summary.
run_nested_cv <- function(registry, clean_df, ag_df, holdout = NULL) {
  scope <- cfg$NESTED_SCOPE %||% "winners"
  tags  <- names(registry)

  # Map (model, label, outcome) to registry keys from the registry itself
  # (lasso/boruta keys are not model_label_outcome).
  reg_key <- tibble::tibble(
    tag     = names(registry),
    model   = vapply(registry, function(e) e$model   %||% NA_character_, character(1)),
    label   = vapply(registry, function(e) e$label   %||% NA_character_, character(1)),
    outcome = vapply(registry, function(e) e$outcome %||% NA_character_, character(1)))

  hd <- NULL
  if (!is.null(holdout)) {
    hd <- holdout |> dplyr::filter(metric %in% c("AUC", "Cindex_5y"), !is.na(value))
    # Rank on the primary (UKB MA PRS) test cohort where present.
    if ("test_cohort" %in% names(hd) && any(hd$test_cohort == "UKB (MA PRS)"))
      hd <- dplyr::filter(hd, test_cohort == "UKB (MA PRS)")
    hd <- dplyr::inner_join(hd, reg_key, by = c("model", "label", "outcome"))
  }

  if (identical(scope, "winners") && !is.null(hd)) {
    # One winner per outcome, on the metric the factorial reports.
    tags <- hd |>
      dplyr::group_by(outcome) |>
      dplyr::slice_max(value, n = 1, with_ties = FALSE) |>
      dplyr::ungroup() |>
      dplyr::pull(tag) |>
      intersect(names(registry))
    if (!length(tags))
      vlog("nested CV: no hold-out row matched a registry cell on ",
           "(model, label, outcome) - nothing to nest", level = "warn")
  }

  rows <- list()
  for (tg in tags) {
    ent <- registry[[tg]]
    if (is.null(ent)) next
    if (ent$model %in% (cfg$NESTED_SKIP_MODELS %||% character(0))) {
      vlog("nested CV: skipping ", tg, " (", ent$model, " excluded on cost)",
           level = "warn"); next
    }
    vlog("nested CV: ", tg, " (", cfg$K_FOLDS %||% 5L, " outer x ",
         cfg$NESTED_INNER_K %||% 3L, " inner)", level = "step")
    ent$tag <- tg   # registry entries carry no tag; fold-failure logs read "?" without it
    sc <- nested_cv_for_cell(ent, clean_df, ag_df)
    rows[[tg]] <- tibble::tibble(
      tag = tg, model = ent$model, label = ent$label, outcome = ent$outcome,
      kind = ent$kind,
      metric = if (identical(ent$kind, "binary")) "AUC" else "Cindex_5y",
      outer_fold = seq_along(sc), value = sc)
  }
  if (!length(rows)) { vlog("nested CV: nothing eligible", level = "warn"); return(NULL) }

  nested <- dplyr::bind_rows(rows)
  summ <- nested |>
    dplyr::group_by(tag, model, label, outcome, metric) |>
    dplyr::summarise(n_folds = sum(!is.na(value)),
                     mean = mean(value, na.rm = TRUE),
                     sd   = stats::sd(value, na.rm = TRUE),
                     min  = min(value, na.rm = TRUE),
                     max  = max(value, na.rm = TRUE), .groups = "drop") |>
    dplyr::mutate(nested_cv = sprintf("%.3f +/- %.3f [%.3f-%.3f]", mean, sd, min, max))

  # Side by side with the single held-out read.
  if (!is.null(hd))
    summ <- dplyr::left_join(
      summ,
      hd |> dplyr::transmute(tag, holdout = value) |>
        dplyr::distinct(tag, .keep_all = TRUE),
      by = "tag")

  utils::write.csv(nested, file.path(cfg$OUT_DIR, "nested_cv_folds.csv"), row.names = FALSE)
  utils::write.csv(summ,   file.path(cfg$OUT_DIR, "nested_cv_summary.csv"), row.names = FALSE)
  vlog("nested CV: ", dplyr::n_distinct(nested$tag), " cell(s) -> nested_cv_summary.csv",
       level = "ok")
  list(folds = nested, summary = summ)
}

## Dot plot: outer folds, nested mean, and the hold-out value as a cross.
nested_cv_plot <- function(nested) {
  if (is.null(nested)) return(invisible(NULL))
  p <- ggplot2::ggplot(nested$folds, ggplot2::aes(x = value, y = tag)) +
    ggplot2::geom_point(size = 2.4, alpha = 0.75, colour = "#7570b3") +
    ggplot2::stat_summary(fun = mean, geom = "point", shape = 124, size = 8,
                          colour = "black") +
    ggplot2::labs(x = "Metric (dots = outer folds, bar = nested-CV mean, cross = hold-out)",
                  y = NULL, title = "Nested cross-validation vs the held-out split",
                  subtitle = sprintf("%d outer x %d inner folds; hold-out untouched by tuning",
                                     cfg$K_FOLDS %||% 5L, cfg$NESTED_INNER_K %||% 3L)) +
    ggplot2::theme_bw(base_size = 10)
  if ("holdout" %in% names(nested$summary))
    p <- p + ggplot2::geom_point(data = nested$summary,
                                 ggplot2::aes(x = holdout, y = tag),
                                 shape = 4, size = 3, colour = "#d95f02",
                                 inherit.aes = FALSE)
  print(p)
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "nested_cv_vs_holdout.pdf"), p,
                  width = 9, height = 5)
  invisible(p)
}
