## ml_11_figures.R: result figures from the cached registry and frames (no refitting).
## collect_predictions() scores the held-out set once; ROC, calibration, heatmap, PRS-increment,
## forest, KM/MCF, DCA, importance and effect-size figures read that table.
## Reuses load_cell, swap_to_aou, auc_binary (ml_09) and pwp_benchmarks / cindex_comparison (ml_10).

# --- one held-out prediction per (cell x cohort x participant) ---------------
# Binary cells: pred = P(>=k events), y = actual. Survival cells: pred = first-
# interval risk score per participant, y = binary >=1 recurrence @5y (actual_k1),
# so the survival models get a like-for-like binary assessment too.
collect_predictions <- function(registry, clean_df, ag_df) {
  # attach the model packages so predict() dispatches outside the modelling session
  for (.p in c("randomForest", "ranger", "randomForestSRC", "xgboost", "survival"))
    if (requireNamespace(.p, quietly = TRUE))
      suppressPackageStartupMessages(library(.p, character.only = TRUE))
  y5 <- clean_df |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     y5 = suppressWarnings(as.integer(actual_k1)))
  acc <- list()
  for (key in names(registry)) {
    ent <- registry[[key]]; if (is.null(ent)) next
    cell <- tryCatch(load_cell(ent, clean_df, ag_df), error = function(e) NULL)
    if (is.null(cell)) next
    fit     <- cell$res$final_fit
    test_df <- cell$df[cell$splits$test_idx, , drop = FALSE]
    uses_prs <- any(.PRS_CANON %in% ent$feat_cols)
    aou_cols <- intersect(.PRS_AOU, names(test_df))
    has_aou  <- length(aou_cols) > 0L &&
      any(vapply(aou_cols, function(c) any(is.finite(test_df[[c]])), logical(1)))
    cohorts <- list(list(cohort = "UKB (MA PRS)", df = test_df))
    if (uses_prs && has_aou)
      cohorts <- c(cohorts, list(list(cohort = "AoU PRS", df = swap_to_aou(test_df))))
    is_bin <- grepl("(^|_)rec_def[0-9]+", ent$outcome) || ent$kind == "binary"
    for (co in cohorts) {
      pp <- cell$recipe$transform(cell$res$recipe_state, co$df, in_training = FALSE)
      pr <- tryCatch(fit$predict_risk(pp), error = function(e) rep(NA_real_, nrow(pp)))
      if (is_bin) pr <- apply_platt(cell$res$platt, pr)   # Platt-calibrated probabilities
      if (is_bin) {
        d <- tibble::tibble(key = key, model = ent$model, label = ent$label,
                            outcome = ent$outcome, kind = "binary", cohort = co$cohort,
                            participant_id = as.character(pp$participant_id),
                            pred = as.numeric(pr), y = suppressWarnings(as.integer(pp$actual)),
                            # IPCW weight (ml_04b); 1 if absent
                            ipcw = if ("ipcw" %in% names(pp)) as.numeric(pp$ipcw) else 1)
        # starting event of each row (pooled any-event cell)
        if ("from_event" %in% names(pp)) d$from_event <- pp$from_event
      } else {
        o  <- order(pp$participant_id, pp$tstart); pp <- pp[o, ]; pr <- pr[o]
        f1 <- !duplicated(pp$participant_id)
        d  <- tibble::tibble(key = key, model = ent$model, label = ent$label,
                             outcome = "ag_bin5y", kind = "survival", cohort = co$cohort,
                             participant_id = as.character(pp$participant_id[f1]),
                             pred = as.numeric(pr[f1])) |>
          dplyr::left_join(y5, by = "participant_id") |>
          dplyr::rename(y = y5)
      }
      acc[[length(acc) + 1L]] <- d
    }
    rm(cell, fit); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }
  preds <- dplyr::bind_rows(acc)
  saveRDS(preds, file.path(cfg$CACHE_DIR, "11_predictions.rds"))
  vlog("collect_predictions: ", dplyr::n_distinct(preds$key), " cells, ",
       nrow(preds), " prediction rows", level = "ok")
  # report cells with no finite predictions
  dead <- preds |>
    dplyr::group_by(key) |>
    dplyr::summarise(finite = sum(is.finite(pred)), n = dplyr::n(), .groups = "drop") |>
    dplyr::filter(finite == 0L)
  if (nrow(dead))
    vlog("collect_predictions: ", nrow(dead), " cell(s) produced NO finite ",
         "predictions and will be invisible downstream -- ",
         paste(utils::head(dead$key, 4), collapse = ", "),
         if (nrow(dead) > 4) " ..." else "", level = "warn")
  # report which models reached the figures (DeepHit/DeepSurv need RUN_DL and pycox)
  vlog("collect_predictions: models present = ",
       paste(sort(unique(preds$model)), collapse = ", "), level = "ok")
  if (!any(grepl("deep", unique(preds$model), ignore.case = TRUE)))
    vlog("collect_predictions: NO deep-learning models in predictions — ",
         "check cfg$RUN_DL and that the pycox/DL cells fitted", level = "warn")
  preds
}

# --- shared design helpers (description-paper figure style) -----------------
# Discrimination zones on a 0.5-1 axis: red < 0.5, amber 0.5-0.7, green >= 0.7; lines at 0.5 and 0.7.
.discrimination_zones <- function() {
  list(
    ggplot2::annotate("rect", xmin = -Inf, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = "#F4A3A3", alpha = 0.20),
    ggplot2::annotate("rect", xmin = 0.5,  xmax = 0.7, ymin = -Inf, ymax = Inf, fill = "#F6D186", alpha = 0.20),
    ggplot2::annotate("rect", xmin = 0.7,  xmax =  Inf, ymin = -Inf, ymax = Inf, fill = "#A6D96A", alpha = 0.20),
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed",  colour = "grey40",    linewidth = 0.6),
    ggplot2::geom_vline(xintercept = 0.7, linetype = "dotdash", colour = "darkgreen", linewidth = 0.6))
}

# Distinct hold-out test participants (+ those who recurred) per outcome — for
# the "n = … / events = …" annotation documented on every figure.
.outcome_n <- function(preds, cohort = "UKB (MA PRS)") {
  preds |>
    dplyr::filter(cohort == !!cohort, is.finite(pred), !is.na(y)) |>
    dplyr::group_by(outcome) |>
    dplyr::summarise(n     = dplyr::n_distinct(participant_id),
                     n_pos = dplyr::n_distinct(participant_id[y == 1L]),
                     .groups = "drop") |>
    dplyr::mutate(nlab = sprintf("n = %s\nevents = %s",
                                 format(n, big.mark = ","), format(n_pos, big.mark = ",")))
}

# Human-readable target label from a from_event<n>_rec_def<k> outcome code.
.target_label <- function(outcome) {
  ord <- c("1st", "2nd", "3rd", "4th")
  from_event <- suppressWarnings(as.integer(sub("^from_event([0-9]+)_.*", "\\1", outcome)))
  k          <- suppressWarnings(as.integer(sub(".*_rec_def([0-9]+)$", "\\1", outcome)))
  ifelse(is.na(from_event) | is.na(k), outcome,
         sprintf("%s event | >=%d recurrence%s", ord[pmin(from_event, 4)], k, ifelse(k > 1, "s", "")))
}

# --- WITH vs WITHOUT PRS comparison (dumbbell + delta) -----------------------
# Each model's metric without and with PRS as a connected pair, with the delta annotated.
prs_increment_plot <- function(holdout) {
  suppressMessages(library(ggplot2))
  d <- holdout |>
    dplyr::filter(label %in% c("all_portable", "all_portable_prs"),
                  metric %in% c("AUC", "Cindex_5y"), !is.na(value)) |>
    dplyr::select(model, outcome, test_cohort, metric, label, value) |>
    tidyr::pivot_wider(names_from = label, values_from = value)
  if (!nrow(d) || !all(c("all_portable", "all_portable_prs") %in% names(d))) return(invisible(NULL))
  d <- d |>
    dplyr::mutate(delta = all_portable_prs - all_portable,
                  row = paste(model, outcome, sep = " · "),
                  better = ifelse(delta >= 0, "PRS helps", "PRS hurts"))
  data.table::fwrite(d, file.path(cfg$CACHE_DIR, "11_prs_increment.csv"))
  long <- d |>
    tidyr::pivot_longer(c(all_portable, all_portable_prs),
                        names_to = "set", values_to = "v") |>
    dplyr::mutate(set = ifelse(set == "all_portable", "without PRS", "with PRS"))
  ggplot(d, aes(y = reorder(row, delta))) +
    geom_segment(aes(x = all_portable, xend = all_portable_prs,
                     yend = reorder(row, delta), colour = better), linewidth = 1) +
    geom_point(data = long, aes(x = v, shape = set), size = 2.6) +
    geom_text(aes(x = pmax(all_portable, all_portable_prs) + 0.005,
                  label = sprintf("%+.3f", delta)), hjust = 0, size = 2.7) +
    facet_grid(pretty_metric(metric) ~ test_cohort, scales = "free", space = "free_y") +
    scale_colour_manual(values = c(`PRS helps` = "#1b9e77", `PRS hurts` = "#d95f02"), name = NULL) +
    scale_shape_manual(values = c(`without PRS` = 1, `with PRS` = 19), name = NULL) +
    labs(x = "Hold-out metric", y = NULL,
         title = "Incremental value of the PRS (with vs without), per model",
         subtitle = "Filled = with PRS, open = without; Δ = with - without") +
    theme_bw() + theme(legend.position = "top")
}

# Restrict preds to an analysis scope and attach a friendly `facet` label:
#   per_event  -> per-starting-event binary recurrence (from_event1-4 _rec_def1), 4 facets
#   any_event  -> pooled any-event (from_eventAny_rec_def1..3), one facet per k
#   survival   -> recurrent-event models on the binary 5y outcome (ag_bin5y)
#   all        -> everything (facet = outcome)
.apply_scope <- function(pr, scope) {
  ev_of <- function(o) { fe <- sub("^from_event(.*)_rec_def.*$", "\\1", o)
    ifelse(fe == "Any", "Any event",
           paste0(c("1st", "2nd", "3rd", "4th")[suppressWarnings(as.integer(fe))], " event")) }
  if (scope == "per_event") { pr <- pr[grepl("^from_event[0-9]+_rec_def1$", pr$outcome), , drop = FALSE]; pr$facet <- ev_of(pr$outcome) }
  else if (scope == "any_event") { pr <- pr[grepl("^from_eventAny_rec_def[0-9]+$", pr$outcome), , drop = FALSE]
    pr$facet <- paste0("Any event, >=", sub(".*rec_def", "", pr$outcome), " subsequent") }
  else if (scope == "survival")  { pr <- pr[pr$outcome == "ag_bin5y", , drop = FALSE]; pr$facet <- "≥1 recurrence @5y" }
  else pr$facet <- pr$outcome
  pr
}

# --- ROC panels (overlay models on the comprehensive feature sets) -----------
roc_panels <- function(preds, scope = c("all", "per_event", "any_event", "survival")) {
  suppressMessages({ library(ggplot2); library(pROC) })
  scope <- match.arg(scope)
  # both PRS cohorts kept and labelled (MA-discovered vs AoU); no-PRS cells exist
  # only in the MA cohort (AoU swap touches PRS columns only).
  pr <- preds |> dplyr::filter(label %in% c("all_portable", "all_portable_prs"))
  pr <- .apply_scope(pr, scope)
  if (!nrow(pr)) return(invisible(NULL))
  curves <- pr |>
    dplyr::group_by(model, label, outcome, cohort, facet) |>
    dplyr::group_modify(function(g, k) {
      ok <- is.finite(g$pred) & !is.na(g$y)
      if (sum(ok) < 20L || length(unique(g$y[ok])) < 2L) return(tibble::tibble())
      r  <- pROC::roc(g$y[ok], g$pred[ok], quiet = TRUE, direction = "<")
      ci <- tryCatch(as.numeric(pROC::ci.auc(r)),
                     error = function(e) c(NA, as.numeric(r$auc), NA))
      tibble::tibble(fpr = 1 - r$specificities, tpr = r$sensitivities,
                     auc = as.numeric(r$auc), auc_lo = ci[1], auc_hi = ci[3])
    }) |> dplyr::ungroup()
  if (!nrow(curves)) return(invisible(NULL))
  curves <- curves |>
    dplyr::mutate(series = sprintf("%s | %s | AUC %.2f (%.2f-%.2f)",
                                   pretty_series(model, label), cohort,
                                   auc, auc_lo, auc_hi))
  nlab <- pr |> dplyr::filter(is.finite(pred), !is.na(y)) |>
    dplyr::group_by(facet) |>
    dplyr::summarise(n = dplyr::n_distinct(participant_id),
                     n_pos = dplyr::n_distinct(participant_id[y == 1L]), .groups = "drop") |>
    dplyr::mutate(nlab = sprintf("n = %s\nevents = %s",
                                 format(n, big.mark = ","), format(n_pos, big.mark = ",")))
  ttl <- switch(scope,
    per_event = "ROC — per-event binary recurrence (≥1 subsequent @5y), by starting event",
    any_event = "ROC — any-event binary recurrence (≥1 subsequent @5y, pooled)",
    survival  = "ROC — recurrent-event models on binary ≥1 recurrence @5y",
    all       = "ROC curves — ML models (UK Biobank hold-out)")
  ggplot(curves, aes(fpr, tpr, colour = series, linetype = cohort)) +
    geom_abline(slope = 1, intercept = 0, lty = 2, colour = "grey70") +
    geom_path(linewidth = 0.7) +
    geom_text(data = nlab, aes(x = 0.97, y = 0.03, label = nlab), inherit.aes = FALSE,
              hjust = 1, vjust = 0, size = 2.5, colour = "grey25", lineheight = 0.9) +
    facet_wrap(~ facet) +
    coord_equal() +
    labs(x = "1 - specificity", y = "Sensitivity", colour = NULL,
         linetype = "PRS source (test set)", title = ttl,
         subtitle = "AUC (95% CI, DeLong) per curve; n / events per panel (UK Biobank hold-out)") +
    theme_bw() + theme(legend.position = "right",
                       legend.text = element_text(size = 7))
}

# --- Calibration: reliability for binary models; risk-decile observed rate for
#     survival models (both 'all_portable_prs', UKB cohort) ------------------------
calibration_panels <- function(preds, scope = c("all", "per_event", "any_event", "survival")) {
  suppressMessages(library(ggplot2))
  scope <- match.arg(scope)
  pr <- preds |> dplyr::filter(label %in% c("all_portable", "all_portable_prs"))
  pr <- .apply_scope(pr, scope) |> dplyr::filter(is.finite(pred), !is.na(y))
  if (!nrow(pr)) return(invisible(NULL))
  cal <- pr |>
    dplyr::group_by(model, label, outcome, facet, kind, cohort) |>
    dplyr::group_modify(function(g, k) {
      qs <- stats::quantile(g$pred, seq(0, 1, 0.1), na.rm = TRUE)
      g$bin <- cut(g$pred, unique(qs), include.lowest = TRUE, labels = FALSE)
      g |> dplyr::group_by(bin) |>
        dplyr::summarise(x = mean(pred), obs = mean(y), n = dplyr::n(), .groups = "drop")
    }) |> dplyr::ungroup()
  # binary: x is a probability -> reliability vs diagonal; survival: x is a risk
  # score -> rescale 0-1 within model for a common axis (rank calibration).
  cal <- cal |>
    dplyr::group_by(model, label, outcome, cohort) |>
    dplyr::mutate(xx = if (dplyr::first(kind) == "binary") x
                  else (x - min(x, na.rm = TRUE)) /
                       (max(x, na.rm = TRUE) - min(x, na.rm = TRUE) + 1e-9)) |>
    dplyr::ungroup() |>
    dplyr::mutate(series = paste0(pretty_series(model, label), " | ", cohort))
  ## Calibration slope and intercept (Cox): logistic recalibration of the outcome on logit(pred).
  ## Binary models only; survival models emit a relative risk, so these are NA there.
  cal_coef <- pr |>
    dplyr::filter(kind == "binary") |>
    dplyr::group_by(model, label, outcome, facet, cohort) |>
    dplyr::group_modify(function(g, k) {
      eps <- 1e-6
      lp  <- stats::qlogis(pmin(pmax(g$pred, eps), 1 - eps))
      out <- tryCatch({
        m <- stats::glm(g$y ~ lp, family = stats::binomial())
        tibble::tibble(cal_intercept = unname(stats::coef(m)[1]),
                       cal_slope     = unname(stats::coef(m)[2]))
      }, error = function(e) tibble::tibble(cal_intercept = NA_real_, cal_slope = NA_real_))
      out
    }) |> dplyr::ungroup() |>
    dplyr::mutate(series = paste0(pretty_series(model, label), " \u00b7 ", cohort),
                  lab = sprintf("slope %.2f, int %.2f", cal_slope, cal_intercept))
  if (nrow(cal_coef))
    utils::write.csv(cal_coef, file.path(cfg$OUT_DIR,
                     sprintf("calibration_coefficients_%s.csv", scope)), row.names = FALSE)

  ttl <- switch(scope,
    per_event = "Calibration — per-event binary recurrence, by starting event",
    any_event = "Calibration — any-event binary recurrence (pooled)",
    survival  = "Calibration — recurrent-event models (scaled risk)",
    all       = "Calibration — ML models (UK Biobank hold-out)")
  sub <- if (nrow(cal_coef))
    "Slope/intercept (Cox recalibration) per panel in calibration_coefficients_*.csv; slope 1 + intercept 0 = perfect"
  else NULL
  ggplot(cal, aes(xx, obs, colour = series, linetype = cohort)) +
    geom_abline(slope = 1, intercept = 0, lty = 2, colour = "grey70") +
    geom_line() + geom_point(size = 1.4) +
    facet_wrap(~ facet) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Predicted (binary models: probability; survival: scaled risk)",
         y = "Observed event rate", colour = NULL,
         linetype = "PRS source (test set)", title = ttl, subtitle = sub) +
    theme_bw() + theme(legend.position = "right",
                       legend.text = element_text(size = 7))
}

# --- Prognostic-accuracy heatmaps (AUC / Sens / Spec) ------------------------
# feature group (rows) × statistic (cols), faceted by outcome × biobank.
accuracy_heatmaps <- function(holdout) {
  suppressMessages(library(ggplot2))
  keep <- c(AUC = "AUC", Sensitivity_Youden = "Sensitivity",
            Specificity_Youden = "Specificity")
  d <- holdout |>
    # first-event targets only (the event sweep is the make_ml_auc_heatmap grid)
    dplyr::filter(metric %in% names(keep), grepl("^(from_event1_)?rec_def", outcome),
                  model == "xgb", !is.na(value)) |>
    dplyr::mutate(stat = unname(keep[metric]))
  if (!nrow(d)) return(invisible(NULL))
  data.table::fwrite(d, file.path(cfg$CACHE_DIR, "11_accuracy_heatmap.csv"))
  olab <- d |> dplyr::group_by(outcome) |>
    dplyr::summarise(n = suppressWarnings(max(n_test_pids, na.rm = TRUE)), .groups = "drop") |>
    dplyr::mutate(lab = sprintf("%s\n(n=%s)", pretty_outcome(outcome), format(n, big.mark = ",")))
  omap <- stats::setNames(olab$lab, olab$outcome)
  ggplot(d, aes(stat, reorder(pretty_featureset(label), value), fill = value)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f", value)), size = 2.6) +
    facet_grid(test_cohort ~ outcome,
               labeller = ggplot2::labeller(
                 outcome = function(x) ifelse(x %in% names(omap), omap[x], x))) +
    coord_equal() +
    scale_fill_gradient2(low = "red3", mid = "yellow", high = "#1a9850",
                         midpoint = 0.5, limits = c(0, 1), name = NULL) +
    labs(x = NULL, y = "Feature group",
         title = "xgboost prognostic-accuracy statistics (hold-out)",
         subtitle = "n = hold-out test participants per outcome") +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                       panel.grid = element_blank())
}

# --- Unified performance forest (binary AUC + survival C-index + survival-on-
#     binary-5y AUC + EAU/PRS PWP benchmarks) --------------------------------
summary_forest <- function(holdout, preds, clean_df, ag_df) {
  suppressMessages({ library(ggplot2); library(pROC) })
  # keep both PRS cohorts (MA vs AoU) and the comprehensive feature sets only,
  # so the forest stays a readable summary rather than the full factorial.
  comp <- c("all_portable", "all_portable_prs")
  nn   <- function(x) ifelse(is.na(x), "", sprintf(" | n=%s", format(x, big.mark = ",")))
  # binary cut-off (recurrence definition) parsed from the outcome code rec_def<k>
  cont_cut <- "Recurrent-event (continuous)"
  # one constructor for the cut-off label (binary rows, survival rows and factor levels)
  .cut_from_k <- function(k) sprintf("\u2265%d subsequent event%s", k, ifelse(k > 1, "s", ""))
  .cut_lab <- function(outcome) {
    k <- suppressWarnings(as.integer(sub(".*_rec_def([0-9]+)$", "\\1", outcome)))
    ifelse(is.na(k), NA_character_, .cut_from_k(k))
  }
  binAUC <- holdout |>
    dplyr::filter(metric == "AUC", label %in% comp, !is.na(value)) |>
    dplyr::transmute(metric = "Binary AUC", cohort = test_cohort, label, cutoff = .cut_lab(outcome),
                     lab = paste0(pretty_series(model, label), " | ", pretty_outcome(outcome), nn(n_test_pids)),
                     value, ci_lo, ci_hi)
  survC <- holdout |>
    dplyr::filter(metric == "Cindex_5y", label %in% comp, !is.na(value)) |>
    dplyr::transmute(metric = "Recurrent-event C-index", cohort = test_cohort, label, cutoff = cont_cut,
                     lab = paste0(pretty_series(model, label), nn(n_test_pids)), value, ci_lo, ci_hi)
  # survival models judged on binary 5y recurrence, with DeLong 95% CI
  survBin <- preds |>
    dplyr::filter(kind == "survival", label %in% comp, is.finite(pred), !is.na(y)) |>
    dplyr::group_by(model, label, cohort) |>
    dplyr::group_modify(function(g, k) {
      ok <- is.finite(g$pred) & !is.na(g$y)
      if (sum(ok) < 20L || length(unique(g$y[ok])) < 2L) return(tibble::tibble())
      r  <- pROC::roc(g$y[ok], g$pred[ok], quiet = TRUE, direction = "<")
      ci <- tryCatch(as.numeric(pROC::ci.auc(r)),
                     error = function(e) c(NA, as.numeric(r$auc), NA))
      tibble::tibble(value = as.numeric(r$auc), ci_lo = ci[1], ci_hi = ci[3],
                     n = dplyr::n_distinct(g$participant_id[ok]))
    }) |> dplyr::ungroup() |>
    dplyr::transmute(metric = "Survival model · binary 5y AUC", cohort, label,
                     cutoff = .cut_from_k(1L),   # survival models scored at >=1 recurrence @5y
                     lab = paste0(pretty_series(model, label), nn(n)), value, ci_lo, ci_hi)
  bench <- pwp_benchmarks(clean_df, ag_df) |>
    dplyr::transmute(metric = "Recurrent-event C-index", cohort = "UKB (MA PRS)",
                     # EAU-only PWP uses no PRS; PRS-only / EAU+PRS do.
                     label = ifelse(grepl("PRS", model), "all_portable_prs", "all_portable"),
                     cutoff = cont_cut,
                     lab = paste0("PWP benchmark: ", model), value, ci_lo, ci_hi)
  fd <- dplyr::bind_rows(binAUC, survC, survBin, bench) |> dplyr::filter(!is.na(value))
  # order the cut-off facet: binary thresholds ascending, then the continuous column
  cut_levels <- c(.cut_from_k(1:3), cont_cut)
  fd$cutoff <- factor(fd$cutoff, levels = cut_levels)
  # PRS configuration actually used by each row (not just the test-set cohort):
  # no-PRS models use no score at all -> their own (green) group, so they are not
  # mis-read as the MA-PRS cohort they happen to be scored in.
  fd$prs_group <- factor(dplyr::case_when(
    fd$label == "all_portable" ~ "No PRS",
    fd$cohort == "AoU PRS"   ~ "AoU PRS",
    TRUE                     ~ "MA PRS"),
    levels = c("No PRS", "MA PRS", "AoU PRS"))
  data.table::fwrite(fd, file.path(cfg$CACHE_DIR, "11_summary_forest.csv"))
  ggplot(fd, aes(value, reorder(lab, value), colour = prs_group)) +
    .discrimination_zones() +
    geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.25,
                   position = position_dodge(width = 0.5), na.rm = TRUE) +
    facet_grid(metric ~ cutoff, scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c("No PRS" = "#006d2c", "MA PRS" = "#1f78b4",
                                   "AoU PRS" = "#e6550d"),
                        name = "PRS used (test set)", drop = FALSE) +
    labs(x = "Discrimination (AUC / C-index, 95% CI)", y = NULL,
         title = "Model performance summary (UK Biobank hold-out)",
         subtitle = paste0("Columns = binary cut-off (>=k subsequent events @5y); ",
                           "shaded zones red <0.5 / amber 0.5–0.7 / green ≥0.7; ",
                           "n = test participants per row")) +
    theme_bw() + theme(legend.position = "top",
                       strip.text.y = element_text(angle = 0, size = 8),
                       panel.spacing.x = grid::unit(0.4, "lines"))
}

# --- Per-target AUC forest: one panel per binary target (starting event ×
#     recurrence definition), every model/feature-group as a row — so each
#     target is grouped and its models are directly comparable. Clinical-
#     relevance zones + per-panel hold-out n / events. ---------------------------
# Inset comparison box (description-paper Figure 1 style): a monospaced table drawn with
# geom_label() so the columns stay aligned.
.inset_pvals <- function(ec, targets, col1 = 12L, col2 = 6L) {
  if (is.null(ec) || !nrow(ec)) return(NULL)
  e <- as.data.frame(ec)
  mm <- regmatches(e$outcome, regexec("^from_event(\\d+)_rec_def(\\d+)$", e$outcome))
  e$from_event <- vapply(mm, function(x) if (length(x)==3L) as.integer(x[2]) else NA_integer_, integer(1))
  e$k          <- vapply(mm, function(x) if (length(x)==3L) as.integer(x[3]) else NA_integer_, integer(1))
  e <- e[!is.na(e$from_event), , drop = FALSE]
  if (!nrow(e)) return(NULL)
  e$target <- .target_label(e$outcome)
  fmt_pp <- function(p) if (is.na(p)) "--" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
  rowfmt <- function(a, b) sprintf(paste0("%-", col1, "s  %-", col2, "s"), a, b)

  tgs <- intersect(targets, unique(e$target))
  if (!length(tgs)) return(NULL)                     # base::rbind: mice masks rbind (see .inset_pvals_event)
  out <- do.call(base::rbind, lapply(tgs, function(tg) {
    z <- e[e$target == tg, , drop = FALSE]
    # the strongest model in this panel, then the two comparator contrasts that
    # do not depend on which model won
    zm <- z[z$comparison == "model vs EAU binary", , drop = FALSE]
    best <- if (nrow(zm)) zm[which.max(zm$auc1), ] else NULL
    pick <- function(cmp) { r <- z[z$comparison == cmp, , drop = FALSE]
                            if (nrow(r)) r[1, ] else NULL }
    mvp <- if (!is.null(best)) {
      r <- z[z$comparison == "model vs PRS" & z$model == best$model & z$label == best$label, , drop = FALSE]
      if (nrow(r)) r[1, ] else NULL } else NULL
    pvb <- pick("PRS vs EAU binary")
    lines <- c(rowfmt("Comparison", "p"), rowfmt(strrep("-", col1), strrep("-", col2)))
    if (!is.null(best)) lines <- c(lines, rowfmt(paste0(best$model, " vs EAU"), fmt_pp(best$p)))
    if (!is.null(mvp))  lines <- c(lines, rowfmt(paste0(best$model, " vs PRS"), fmt_pp(mvp$p)))
    if (!is.null(pvb))  lines <- c(lines, rowfmt("PRS vs EAU", fmt_pp(pvb$p)))
    if (length(lines) < 3L) return(NULL)
    data.frame(target = tg, p_label = paste(lines, collapse = "\n"),
               stringsAsFactors = FALSE)
  }))
  out
}

# Keys exported for external validation (models_slim manifest); NULL if the manifest is
# absent, in which case callers show every model.
.exported_keys <- function() {
  f <- file.path(cfg$OUT_DIR, "models_slim", "manifest_slim.csv")
  if (!file.exists(f)) return(NULL)
  m <- tryCatch(data.table::fread(f), error = function(e) NULL)
  if (is.null(m) || !"key" %in% names(m)) return(NULL)
  unique(as.character(m$key))
}

target_auc_forest <- function(holdout, preds, cohort = "UKB (MA PRS)", ec = NULL) {
  suppressMessages(library(ggplot2))
  # test split only (validation selected the winners and froze the thresholds)
  d <- holdout |>
    dplyr::filter(metric == "AUC", test_cohort == cohort,
                  !"split" %in% names(holdout) | split == "test",
                  grepl("^from_event[0-9]+_rec_def[0-9]+$", outcome), !is.na(value)) |>
    dplyr::mutate(from_event = as.integer(sub("^from_event([0-9]+)_.*", "\\1", outcome)),
                  k  = as.integer(sub(".*_rec_def([0-9]+)$", "\\1", outcome)),
                  target = .target_label(outcome),
                  lab = pretty_series(model, label))
  if (!nrow(d)) return(invisible(NULL))
  ord <- d |> dplyr::distinct(outcome, target, from_event, k) |> dplyr::arrange(from_event, k)
  d$target <- factor(d$target, levels = ord$target)
  nlab <- .outcome_n(preds, cohort) |>
    dplyr::mutate(target = .target_label(outcome)) |>
    dplyr::filter(target %in% levels(d$target)) |>
    dplyr::mutate(target = factor(target, levels = levels(d$target)),
                  nlab = gsub("\n", " / ", nlab))
  data.table::fwrite(d, file.path(cfg$CACHE_DIR, "11_target_auc_forest.csv"))
  ins <- .inset_pvals(ec, levels(d$target))
  if (!is.null(ins) && nrow(ins))
    ins$target <- factor(ins$target, levels = levels(d$target))
  ggplot(d, aes(value, reorder(lab, value), colour = model)) +
    .discrimination_zones() +
    geom_point(size = 2) +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.3, na.rm = TRUE) +
    geom_text(data = nlab, aes(x = 0.41, y = Inf, label = nlab), inherit.aes = FALSE,
              hjust = 0, vjust = 1.3, size = 2.4, colour = "grey25") +
    {if (!is.null(ins) && nrow(ins))
       geom_label(data = ins, aes(x = 0.995, y = -Inf, label = p_label),
                  inherit.aes = FALSE, hjust = 1, vjust = -0.05,
                  size = 1.9, lineheight = 1.0, family = "mono",
                  colour = "black", fill = "white", label.size = 0.4,
                  label.padding = grid::unit(3.5, "pt"),
                  label.r = grid::unit(2, "pt"))
     else NULL} +
    facet_wrap(~ target, scales = "free_y", ncol = 3,
               labeller = ggplot2::label_wrap_gen(width = 34)) +
    coord_cartesian(xlim = c(0.4, 1)) +
    scale_colour_brewer(palette = "Dark2", name = "Model") +
    labs(x = "Binary AUC (95% CI)", y = NULL,
         title = "Per-target discrimination - binary recurrence (UK Biobank hold-out)",
         subtitle = paste0("One panel per starting event × recurrence definition; ",
                           "zones red <0.5 / amber 0.5–0.7 / green ≥0.7; n / events per panel")) +
    theme_bw() + theme(legend.position = "top", strip.text = element_text(size = 8))
}

# --- Description-paper Figure 1/2 analog: binary discrimination of ML models vs
#     the EAU/PRS comparator classifiers, faceted by starting event (1st-4th +
#     Any), clinical-relevance zones, n per row. `binary_bench` from
#     binary_benchmarks() (ml_10); ML rows from `holdout` (comprehensive sets,
#     rec_def1 + from_eventAny). --------------------------------------------------
# Inset comparison box for the main figures (faceted by starting event), built as
# .inset_pvals(); rec_def1 only.
.inset_pvals_event <- function(ec, ev_levels, col1 = 11L, col2 = 7L,
                               fig_labels = NULL) {
  if (is.null(ec) || !nrow(ec)) return(NULL)
  e <- as.data.frame(ec)
  e <- e[grepl("_rec_def1$", e$outcome) & e$comparison == "model vs EAU binary", , drop = FALSE]
  if (!nrow(e)) return(NULL)
  if (!is.null(fig_labels)) {
    el <- e[e$label %in% fig_labels, , drop = FALSE]
    if (nrow(el)) e <- el
  }
  fe <- sub("^from_event(.*)_rec_def1$", "\\1", e$outcome)
  e$starting_event <- ifelse(fe == "Any", "Any event",
                             paste0(c("1st","2nd","3rd","4th")[suppressWarnings(as.integer(fe))],
                                    " event"))
  # Compact model name: the feature set is carried as a "+PRS" suffix so the
  # column stays narrow enough for the box to sit inside the panel.
  e$short <- paste0(e$model, ifelse(grepl("_prs$", e$label), "+PRS", ""))
  fmt <- function(p) ifelse(is.na(p), "--",
                     ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
  rowf <- function(a, b) sprintf(paste0("%-", col1, "s %", col2, "s"), a, b)
  evs <- intersect(ev_levels, unique(e$starting_event))
  # no comparison for this facet: no box. base::rbind because mice masks rbind().
  if (!length(evs)) return(NULL)
  do.call(base::rbind, lapply(evs, function(ev) {
    z <- e[e$starting_event == ev, , drop = FALSE]
    z <- z[order(-z$auc1), , drop = FALSE]          # strongest model first
    lines <- c(rowf("vs EAU", "p"), strrep("-", col1 + col2 + 1))
    lines <- c(lines, vapply(seq_len(nrow(z)),
                             function(i) rowf(z$short[i], fmt(z$p[i])), character(1)))
    data.frame(starting_event = ev, p_label = paste(lines, collapse = "\n"),
               stringsAsFactors = FALSE)
  }))
}

binary_forest <- function(holdout, binary_bench, cohort = "UKB (MA PRS)",
                          scope = c("all", "per_event", "any_event"), event = NULL,
                          ec = NULL, exported_only = TRUE) {
  suppressMessages(library(ggplot2))
  scope <- match.arg(scope)
  # `event` (e.g. "2nd event") draws a single starting-event forest, one plot per starting event
  ev_levels <- c("1st event", "2nd event", "3rd event", "4th event", "Any event")
  ev_of <- function(outcome) {
    fe <- sub("^from_event(.*)_rec_def.*$", "\\1", outcome)
    ifelse(fe == "Any", "Any event",
           paste0(c("1st", "2nd", "3rd", "4th")[suppressWarnings(as.integer(fe))], " event"))
  }
  nlab <- function(n) ifelse(is.na(n), "", sprintf(" | n=%s", format(n, big.mark = ",")))
  # test split only (validation selected the winners and froze the thresholds)
  ml <- holdout |>
    dplyr::filter(metric == "AUC", test_cohort == cohort,
                  !"split" %in% names(holdout) | split == "test",
                  label %in% c("all_portable", "all_portable_prs"),
                  grepl("^from_event([0-9]+|Any)_rec_def1$", outcome), !is.na(value))
  # restrict to the exported models when the manifest is available
  if (isTRUE(exported_only)) {
    ek <- .exported_keys()
    if (!is.null(ek) && "key" %in% names(ml)) {
      n0 <- nrow(ml); ml <- ml[ml$key %in% ek, , drop = FALSE]
      vlog("binary_forest: restricted to ", nrow(ml), " of ", n0,
           " exported model row(s)", level = "ok")
    } else if (is.null(ek)) {
      vlog("binary_forest: models_slim/manifest_slim.csv not found -- showing every ",
           "model, not only the exported set", level = "warn")
    }
  }
  ml <- ml |>
    dplyr::transmute(starting_event = ev_of(outcome), source_group = "ML model",
                     lab = paste0(model, " (", label, ")", nlab(n_test_pids)),
                     value, ci_lo, ci_hi)
  bench <- binary_bench |>
    dplyr::filter(test_cohort == cohort, !is.na(value)) |>
    dplyr::transmute(starting_event,
                     source_group = dplyr::case_when(grepl("^PRS:", model) ~ "PRS dichotomisation",
                                                     grepl("^EAU", model) ~ "EAU-based",
                                                     TRUE ~ "Other"),
                     lab = paste0(model, nlab(n)), value, ci_lo, ci_hi)
  ml$starting_event    <- as.character(ml$starting_event)     # guard 0-row logical-col clash
  bench$starting_event <- as.character(bench$starting_event)
  if (!nrow(ml)) vlog("binary_forest: no ML AUC rows in holdout for scope='", scope,
                      "' (comparators only) — check that per-event rec_def1 cells were AUC-scored",
                      level = "warn")
  fd <- dplyr::bind_rows(ml, bench)
  ev_keep <- switch(scope, per_event = ev_levels[1:4], any_event = "Any event", all = ev_levels)
  if (!is.null(event)) ev_keep <- event                       # single starting-event forest
  fd <- fd[fd$starting_event %in% ev_keep, , drop = FALSE]
  if (!nrow(fd)) return(invisible(NULL))
  fd$starting_event <- factor(fd$starting_event, levels = intersect(ev_levels, fd$starting_event))
  ttl <- if (!is.null(event)) sprintf("Per-event analysis - %s", event)
         else switch(scope,
           per_event = "Per-event analysis",
           any_event = "Any-event analysis",
           all       = "Per-event and any-event analysis")
  tag <- if (!is.null(event)) gsub("[^a-z0-9]+", "_", tolower(event)) else scope
  data.table::fwrite(fd, file.path(cfg$CACHE_DIR, sprintf("11_binary_forest_%s.csv", tag)))
  ins <- .inset_pvals_event(ec, levels(fd$starting_event),
                            fig_labels = c("all_portable", "all_portable_prs"))
  # anchor the box on the middle row of each facet (an actual factor level)
  if (!is.null(ins) && nrow(ins)) {
    mid <- do.call(rbind, lapply(split(fd, fd$starting_event, drop = TRUE), function(z) {
      z <- z[order(z$value), , drop = FALSE]
      data.frame(starting_event = as.character(z$starting_event[1]),
                 y_mid = z$lab[ceiling(nrow(z) / 2)], stringsAsFactors = FALSE)
    }))
    ins <- merge(ins, mid, by = "starting_event", all.x = TRUE)
    ins$starting_event <- factor(ins$starting_event, levels = levels(fd$starting_event))
  }
  if (!is.null(ins) && nrow(ins))
    ins$starting_event <- factor(ins$starting_event, levels = levels(fd$starting_event))
  ggplot(fd, aes(value, reorder(lab, value), colour = source_group,
                 shape = source_group)) +
    .discrimination_zones() +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.22,
                   linewidth = 0.6, na.rm = TRUE) +
    geom_point(size = 2.6, stroke = 0.5) +
    {if (!is.null(ins) && nrow(ins))
       geom_label(data = ins, aes(x = 0.70, y = y_mid, label = p_label),
                  inherit.aes = FALSE, hjust = 0.5, vjust = 0.5,
                  size = 2.4, lineheight = 1.05, family = "mono",
                  colour = "black", fill = "white", label.size = 0.45,
                  label.padding = grid::unit(5, "pt"),
                  label.r = grid::unit(2, "pt"))
     else NULL} +
    facet_wrap(~ starting_event, scales = "free_y",
               ncol = if (scope == "per_event" && is.null(event)) 2L else 1L) +
    coord_cartesian(xlim = c(0.4, 1)) +
    scale_x_continuous(breaks = seq(0.4, 1, 0.1)) +
    scale_colour_manual(name = NULL,
      values = c("ML model" = "#1b9e77", "EAU-based" = "#d95f02",
                 "PRS dichotomisation" = "#7570b3", "Other" = "grey50")) +
    scale_shape_manual(name = NULL,
      values = c("ML model" = 16, "EAU-based" = 17,
                 "PRS dichotomisation" = 18, "Other" = 15)) +
    labs(x = "Binary AUC (>=1 recurrence at 5 years, 95% CI)", y = NULL, title = ttl) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top",
          plot.title = element_text(face = "bold", size = 12),
          strip.text = element_text(size = 9, face = "bold"),
          strip.background = element_rect(fill = "grey92", colour = NA),
          panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 8))
}

# --- Description-paper Figure 3 idiom: Kaplan–Meier of time-to-next stone event,
#     (A) stratified by STARTING EVENT (per-event: 1st/2nd/3rd/4th) and
#     (B) by PRIOR-EVENT-COUNT group (any-event: 1st event vs ≥2 events). Pure
#     data (no model) from the recurrent-event intervals (ag_df). --------------
km_event_breakdown <- function(ag_df, scope = c("both", "per_event", "any_event")) {
  suppressMessages({ library(ggplot2); library(patchwork) })
  scope <- match.arg(scope)
  d <- ag_df
  d$gap <- pmax(d$tstop - d$tstart, 1e-6)
  d <- d[is.finite(d$gap) & !is.na(d$event) & !is.na(d$from_event_num), , drop = FALSE]
  if (!nrow(d)) return(invisible(NULL))
  xmax <- min(cfg$FOLLOW_UP_YRS %||% 5, max(d$gap, na.rm = TRUE))
  ord  <- c("1st", "2nd", "3rd", "4th")
  d$ev <- factor(paste0(ord[pmin(d$from_event_num, 4)], " event"), levels = paste0(ord, " event"))
  d$grp2 <- factor(ifelse(d$from_event_num >= 2, "≥2 events (recurrent)", "1st event"),
                   levels = c("1st event", "≥2 events (recurrent)"))
  km_df <- function(gcol) {
    f  <- stats::as.formula(paste("survival::Surv(gap, event) ~", gcol))
    sf <- survival::survfit(f, data = d)
    lr <- tryCatch(survival::survdiff(f, data = d), error = function(e) NULL)
    pv <- if (!is.null(lr)) 1 - stats::pchisq(lr$chisq, length(lr$n) - 1) else NA_real_
    list(km = data.frame(time = sf$time, surv = sf$surv,
                         grp = rep(sub(".*=", "", names(sf$strata)), sf$strata)), p = pv)
  }
  a <- km_df("ev"); b <- km_df("grp2")
  mk <- function(x, title, collab) {
    x$km$grp <- factor(x$km$grp, levels = unique(x$km$grp))
    ggplot(x$km, aes(time, surv, colour = grp)) +
      geom_step(linewidth = 0.8) + coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1)) +
      scale_x_continuous(breaks = scales::pretty_breaks(6)) +
      scale_colour_brewer(palette = "Dark2", name = collab) +
      labs(x = "Years to next stone event", y = "Event-free probability", title = title,
           subtitle = sprintf("log-rank p %s", if (is.na(x$p)) "= NA"
                              else if (x$p < 0.001) "< 0.001" else paste0("= ", sprintf("%.3f", x$p)))) +
      theme_bw()
  }
  data.table::fwrite(rbind(cbind(panel = "per_event", a$km), cbind(panel = "any_event", b$km)),
                     file.path(cfg$CACHE_DIR, "11_km_event_breakdown.csv"))
  pA <- mk(a, "Per-event: time to next event by starting event", "Starting event")
  pB <- mk(b, "Any-event: recurrence by prior event count", "Event group")
  switch(scope, per_event = pA, any_event = pB,
         both = pA / pB + patchwork::plot_layout(heights = c(1, 1)))
}

# --- Per-event AUC heatmap (description-paper grid style) -------------------
# feature group (rows) x event presentation (cols), faceted by recurrence definition;
# biobanks stacked with one collected legend. Needs the from_event-tagged per-event grid.
make_ml_auc_heatmap <- function(holdout, model = "xgb") {
  suppressMessages({ library(ggplot2); library(patchwork) })
  ord <- c("st", "nd", "rd", "th")
  d <- holdout |>
    dplyr::filter(metric == "AUC", grepl("^from_event[0-9]+_rec_def", outcome), model == !!model, !is.na(value)) |>
    dplyr::mutate(
      from_event = as.integer(sub("from_event([0-9]+)_.*", "\\1", outcome)),
      k  = as.integer(sub(".*_rec_def([0-9]+)$", "\\1", outcome)),
      event = factor(paste0(from_event, ord[pmin(from_event, 4)], " event"),
                     levels = paste0(1:4, ord, " event")),
      recur = factor(paste0(">=", k, " subsequent"),
                     levels = paste0(">=", 1:3, " subsequent")))
  if (!nrow(d)) return(invisible(NULL))
  data.table::fwrite(d, file.path(cfg$CACHE_DIR, "11_auc_grid.csv"))
  # per-event hold-out n (≥1 base denominator) folded into the x-axis labels
  ev_lab <- d |> dplyr::filter(k == 1, !is.na(n_test_pids)) |>
    dplyr::group_by(event) |>
    dplyr::summarise(n = suppressWarnings(max(n_test_pids, na.rm = TRUE)), .groups = "drop") |>
    dplyr::mutate(lab = sprintf("%s\n(n=%s)", event, format(n, big.mark = ",")))
  ev_map <- stats::setNames(ev_lab$lab, as.character(ev_lab$event))
  one <- function(bb) {
    ggplot(dplyr::filter(d, test_cohort == bb),
           aes(event, reorder(pretty_featureset(label), value), fill = value)) +
      geom_tile(colour = "white", linewidth = 0.4) +
      geom_text(aes(label = sprintf("%.2f", value)), size = 2.4) +
      facet_wrap(~ recur) +
      scale_x_discrete(labels = function(x) ifelse(x %in% names(ev_map), ev_map[x], x)) +
      scale_fill_gradient2(low = "red3", mid = "yellow", high = "#1a9850",
                           midpoint = 0.5, limits = c(0, 1), name = "AUC") +
      coord_equal() + labs(x = NULL, y = NULL, title = bb) +
      theme_bw(base_size = 9) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            strip.text = element_text(face = "bold"),
            plot.title = element_text(face = "bold", hjust = 0.5),
            panel.grid = element_blank())
  }
  bbs <- intersect(c("UKB (MA PRS)", "AoU PRS"), unique(d$test_cohort))
  Reduce(`/`, lapply(bbs, one)) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      caption = paste0("n = hold-out participants reaching each event (>=1 definition); ",
                       "higher recurrence definitions have smaller denominators")) &
    ggplot2::theme(legend.position = "right")
}


# --- Operating characteristics: sens / spec / PPV / NPV ----------------------
# Displays the ml_10 values at each operating mode (Youden, rule-in, rule-out) from `holdout`.
operating_characteristics_panel <- function(holdout,
                                            metrics = c("Sens", "Spec", "PPV", "NPV"),
                                            cohort_keep = "UKB (MA PRS)") {
  suppressMessages(library(ggplot2))
  pat <- paste0("^(", paste(metrics, collapse = "|"), ")_")
  d <- holdout |>
    dplyr::filter(grepl(pat, metric)) |>
    dplyr::mutate(stat = sub("_.*$", "", metric),
                  mode = sub("^[A-Za-z]+_", "", metric),
                  stat = factor(stat, levels = metrics))
  if ("test_cohort" %in% names(d) && !is.null(cohort_keep))
    d <- dplyr::filter(d, test_cohort == cohort_keep)
  if (!nrow(d)) { vlog("operating characteristics: nothing to plot", level = "warn")
                  return(invisible(NULL)) }
  utils::write.csv(d, file.path(cfg$OUT_DIR, "operating_characteristics.csv"),
                   row.names = FALSE)
  p <- ggplot(d, aes(x = value, y = pretty_series(model, label), colour = pretty_mode(mode))) +
    geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
    facet_grid(pretty_outcome(outcome) ~ stat, scales = "free_y", space = "free_y") +
    coord_cartesian(xlim = c(0, 1)) +
    labs(x = "Value on the held-out test split", y = NULL, colour = "Operating point",
         title = "Operating characteristics by threshold mode",
         subtitle = "PPV/NPV depend on prevalence; sensitivity/specificity do not") +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
  print(p)
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "operating_characteristics.pdf"), p,
                  width = 12, height = 9)
  invisible(p)
}

# --- Score distributions -----------------------------------------------------
# Histogram of the predicted score split by the OBSERVED outcome. Separation
# here is what an AUC summarises; overlap that an AUC cannot show (e.g. a
# spike of identical predictions) is visible immediately.
score_histograms <- function(preds, scope = c("all", "per_event", "any_event", "survival"),
                             bins = 40L) {
  suppressMessages(library(ggplot2))
  scope <- match.arg(scope)
  pr <- preds |> dplyr::filter(label %in% c("all_portable", "all_portable_prs"))
  pr <- .apply_scope(pr, scope) |> dplyr::filter(is.finite(pred), !is.na(y))
  if (!nrow(pr)) return(invisible(NULL))
  pr <- pr |> dplyr::mutate(
    Outcome = factor(y, levels = c(0, 1), labels = c("No event", "Event")),
    series  = pretty_series(model, label))
  p <- ggplot(pr, aes(x = pred, fill = Outcome)) +
    geom_histogram(position = "identity", alpha = 0.45, bins = bins, colour = NA) +
    facet_wrap(~ facet + series, scales = "free") +
    scale_fill_manual(values = c("No event" = "#1b9e77", "Event" = "#d95f02"), name = NULL) +
    labs(x = "Predicted score (binary: probability; survival: risk)", y = "Count",
         title = paste0("Score distribution by observed outcome - ", pretty_scope(scope)),
         subtitle = "Held-out test split") +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
  print(p)
  ggplot2::ggsave(file.path(cfg$OUT_DIR, sprintf("score_histograms_%s.pdf", scope)), p,
                  width = 13, height = 9)
  invisible(p)
}


# --- Decision curve analysis -------------------------------------------------
# Net benefit (Vickers & Elkin): NB(t) = TP/n - (FP/n) * t/(1-t), against treat all and treat none.
# Binary (Platt-calibrated) models only: recurrent-event models emit a relative risk, not a probability.
# .net_benefit(prob, actual, pt) is defined in ml_10_validation.R only.

# DCA house style shared with the grid analysis (ukb/recurrence_models): thresholds 0-0.6,
# 0.2 marked, base_size 12, legend beneath, three facet columns.
.dca_style <- function(p, ncol = 3L) {
  p +
    ggplot2::geom_vline(xintercept = 0.2, linetype = "dashed", colour = "grey30") +
    ggplot2::labs(x = "Probability of Recurrence Threshold", y = "Net Benefit",
                  colour = NULL) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}


# EAU and PRS comparator curves for the faceted DCA: EAU flags from the per-event grid, PRS
# dichotomisations from clean_df, restricted to the same held-out test participants.
.dca_comparators <- function(pr, clean_df, thresholds) {
  g <- .grid_outcomes()
  if (is.null(g) || is.null(clean_df)) return(NULL)
  prs_cols <- intersect(c("Optimal_cutpoint_ge", "Top_decile", "Top_quartile"),
                        names(clean_df))
  cov <- clean_df |>
    dplyr::mutate(participant_id = as.character(participant_id)) |>
    dplyr::select(participant_id, dplyr::all_of(prs_cols)) |>
    dplyr::distinct(participant_id, .keep_all = TRUE)
  g$participant_id <- as.character(g$participant_id)
  out <- list()
  for (oc in unique(pr$outcome)) {
    fe <- sub("^from_event(.*)_rec_def.*$", "\\1", oc)
    kk <- suppressWarnings(as.integer(sub(".*_rec_def([0-9]+)$", "\\1", oc)))
    ycol <- paste0("actual_k", if (is.na(kk)) 1L else kk)
    if (!ycol %in% names(g)) next
    pids  <- unique(pr$participant_id[pr$outcome == oc])
    facet <- pr$facet[match(oc, pr$outcome)]
    gg <- g[g$participant_id %in% pids, , drop = FALSE]
    if (!identical(fe, "Any")) gg <- gg[gg$from_event == suppressWarnings(as.integer(fe)), , drop = FALSE]
    gg <- dplyr::left_join(gg, cov, by = "participant_id")
    y  <- suppressWarnings(as.integer(gg[[ycol]]))
    if (!length(y) || length(unique(y[!is.na(y)])) < 2L) next
    wcol <- sub("^actual_", "ipcw_", ycol)               # IPCW weight (ml_04b)
    wt <- if (wcol %in% names(gg)) as.numeric(gg[[wcol]]) else NULL
    fl <- .comparator_flags(gg)
    for (nm in names(fl))
      out[[length(out) + 1L]] <- tibble::tibble(
        facet = facet, threshold = thresholds,
        nb = .net_benefit(as.numeric(fl[[nm]]), y, thresholds, wt), strategy = nm)
  }
  if (!length(out)) return(NULL)
  dplyr::bind_rows(out)
}

dca_panels <- function(preds, clean_df = NULL,
                       scope = c("per_event", "any_event", "all"),
                       thresholds = seq(0.01, 0.60, by = 0.01),
                       cohort_keep = "UKB (MA PRS)",
                       top_n = if (is.null(cfg$DCA_TOP_N)) 3L else cfg$DCA_TOP_N) {
  suppressMessages(library(ggplot2))
  scope <- match.arg(scope)
  pr <- preds |> dplyr::filter(label %in% c("all_portable", "all_portable_prs"))
  pr <- .apply_scope(pr, scope) |>
    dplyr::filter(is.finite(pred), !is.na(y), kind == "binary")
  if ("cohort" %in% names(pr) && !is.null(cohort_keep))
    pr <- dplyr::filter(pr, cohort == cohort_keep)
  if (!nrow(pr)) { vlog("DCA: no binary predictions in scope ", scope, level = "warn")
                   return(invisible(NULL)) }
  if (!"ipcw" %in% names(pr)) pr$ipcw <- 1           # no IPCW column: unit weights
  pr <- dplyr::filter(pr, is.finite(ipcw), ipcw > 0)

  curves <- pr |>
    dplyr::group_by(facet, model, label) |>
    dplyr::group_modify(function(g, k) {
      tibble::tibble(threshold = thresholds,
                     nb = .net_benefit(g$pred, g$y, thresholds, g$ipcw))
    }) |> dplyr::ungroup() |>
    dplyr::mutate(strategy = pretty_series(model, label))

  # default strategies per facet, built by iterating the prevalence table
  prev_tbl <- pr |>
    dplyr::group_by(facet) |>
    dplyr::summarise(prev = sum(ipcw * y) / sum(ipcw), .groups = "drop")   # IPCW base rate
  defaults <- dplyr::bind_rows(lapply(seq_len(nrow(prev_tbl)), function(i) {
    pv <- prev_tbl$prev[i]
    tibble::tibble(
      facet     = prev_tbl$facet[i],
      threshold = rep(thresholds, 2),
      nb        = c(pv - (1 - pv) * thresholds / (1 - thresholds),
                    rep(0, length(thresholds))),
      strategy  = rep(c("Follow-up all", "Follow-up none"), each = length(thresholds)))
  }))

  cmp <- .dca_comparators(pr, clean_df, thresholds)
  d <- dplyr::bind_rows(curves |> dplyr::select(facet, threshold, nb, strategy),
                        defaults |> dplyr::select(facet, threshold, nb, strategy),
                        if (!is.null(cmp)) cmp |> dplyr::select(facet, threshold, nb, strategy))
  if (!is.null(cmp))
    vlog("DCA (", scope, "): ", dplyr::n_distinct(cmp$strategy),
         " EAU/PRS comparator curve(s) added", level = "ok")
  utils::write.csv(d, file.path(cfg$OUT_DIR, sprintf("dca_%s.csv", scope)), row.names = FALSE)

  # the figure shows the defaults, the EAU comparators and the top_n models per facet by
  # IPCW AUC on the same rows; the CSV keeps every strategy and the ranking is saved
  rk <- pr |> dplyr::group_by(facet, model, label) |>
    dplyr::summarise(auc_ipcw = auc_weighted(y, pred, ipcw), .groups = "drop") |>
    dplyr::mutate(strategy = pretty_series(model, label)) |>
    dplyr::group_by(facet) |> dplyr::mutate(rank = rank(-auc_ipcw, ties.method = "first")) |>
    dplyr::ungroup()
  utils::write.csv(rk, file.path(cfg$OUT_DIR, sprintf("dca_%s_model_rank.csv", scope)), row.names = FALSE)
  .eau_lab <- c(`EAU high-risk` = "EAU high risk",
                `EAU + recurrent-disease >=2` = "EAU high risk or >= 2 stones")
  d <- d |> dplyr::left_join(dplyr::select(rk, facet, strategy, rank), by = c("facet", "strategy")) |>
    dplyr::filter(strategy %in% c("Follow-up all", "Follow-up none", names(.eau_lab)) |
                  (!is.na(rank) & rank <= top_n)) |>
    dplyr::mutate(strategy = dplyr::recode(strategy, !!!.eau_lab))
  if (!any(d$strategy == "EAU high risk"))
    vlog("DCA (", scope, "): no EAU curve -- eau_high missing from the outcome grid", level = "warn")

  ymax <- max(d$nb[is.finite(d$nb)], na.rm = TRUE)
  p <- ggplot(d, aes(threshold, nb, colour = strategy, linetype = strategy)) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~ facet, ncol = 3L, scales = "free_y") +
    coord_cartesian(xlim = c(0, 0.6),
                    ylim = c(min(-0.02, -0.05 * ymax), ymax * 1.05)) +
    scale_linetype_manual(values = c(`Follow-up all` = "dashed", `Follow-up none` = "dotted"),
                          na.value = "solid", guide = "none") +
    labs(title = paste0("Decision curve analysis - ", pretty_scope(scope)),
         subtitle = sprintf(paste0("Held-out test split; Platt-calibrated probabilities. EAU comparators and the %d ",
                                   "models with the highest test AUC per panel\n(all in dca_%s.csv). ",
                                   "Useful where a curve exceeds both defaults."), top_n, scope))
  p <- .dca_style(p) + theme(legend.text = element_text(size = 8))
  print(p)
  ggplot2::ggsave(file.path(cfg$OUT_DIR, sprintf("dca_%s.pdf", scope)), p,
                  width = 12, height = 8)
  invisible(p)
}

# --- Feature importance: plots from the cached importance CSVs ---------------
# Read-only: draws cfg$CACHE_DIR/10_importance_<key>.csv for every winner (compute_importance()
# draws SHAP for xgboost cells only).
# Split a registry key into its parts; model prefixes are matched longest-first.
.split_key <- function(key) {
  models <- c("cpiu_xgb", "cpiu_rf", "xgb_ag", "pwp_gt", "pwp_tt", "deephit",
              "deepsurv", "boruta", "lasso", "rsf", "glm", "rf", "xgb")
  m <- models[vapply(models, function(mm) startsWith(key, paste0(mm, "_")), logical(1))]
  m <- if (length(m)) m[which.max(nchar(m))] else sub("_.*$", "", key)
  rest <- sub(paste0("^", m, "_"), "", key)
  if (grepl("_ag$", rest) || identical(rest, "ag")) {
    out <- "ag"; lab <- sub("_?ag$", "", rest)
  } else {
    out <- regmatches(rest, regexpr("from_event(Any|[0-9]+)_rec_def[0-9]+$", rest))
    out <- if (length(out) && nzchar(out)) out else ""
    lab <- if (nzchar(out)) sub(paste0("_?", out, "$"), "", rest) else rest
  }
  if (!nzchar(lab)) lab <- if (m %in% c("lasso", "boruta")) paste0("selected_", m) else NA_character_
  list(model = m, label = lab, outcome = out)
}

importance_plots <- function(top_n = 20L, skip_if_shap = TRUE) {
  suppressMessages(library(ggplot2))
  f <- list.files(cfg$CACHE_DIR, "^10_importance_.*\\.csv$", full.names = TRUE)
  if (!length(f)) { vlog("importance: no cached importance tables", level = "warn")
                    return(invisible(NULL)) }
  made <- character(0)
  for (p in f) {
    key <- sub("^10_importance_", "", sub("\\.csv$", "", basename(p)))
    if (skip_if_shap &&
        file.exists(file.path(cfg$OUT_DIR, paste0("shap_summary_", key, ".pdf")))) next
    d <- tryCatch(data.table::fread(p, data.table = FALSE), error = function(e) NULL)
    if (is.null(d) || !nrow(d)) next
    # xgboost writes Gain/Cover/Frequency; the permutation path writes Importance.
    vcol <- if ("Gain" %in% names(d)) "Gain" else if ("Importance" %in% names(d)) "Importance" else NULL
    if (is.null(vcol) || !"Feature" %in% names(d)) next
    dd <- d[order(-d[[vcol]]), c("Feature", vcol)][seq_len(min(top_n, nrow(d))), ]
    names(dd) <- c("Feature", "value")
    kp <- .split_key(key)
    dd$Feature <- pretty_feature(dd$Feature)
    g <- ggplot(dd, aes(x = value, y = stats::reorder(Feature, value))) +
      geom_col(fill = "#3367d6") +
      labs(x = if (vcol == "Gain") "Gain" else "Permutation importance", y = NULL,
           title = paste("Feature importance -", pretty_series(kp$model, kp$label)),
           subtitle = "Held-out winner; importance on the model's own scale") +
      theme_bw(base_size = 9)
    ggplot2::ggsave(file.path(cfg$OUT_DIR, paste0("importance_", key, ".pdf")),
                    g, width = 7, height = 6)
    made <- c(made, key)
  }
  vlog("importance plots: ", length(made), " figure(s) written", level = "ok")
  invisible(made)
}

# --- Consolidated top factors across every winner ----------------------------
# Importance scales differ by model, so features are ranked within each cell before
# summarising how often each reaches the top.
top_factors_panel <- function(top_n = 15L, per_cell = 10L) {
  suppressMessages(library(ggplot2))
  f <- list.files(cfg$CACHE_DIR, "^10_importance_.*\\.csv$", full.names = TRUE)
  if (!length(f)) return(invisible(NULL))
  rk <- dplyr::bind_rows(lapply(f, function(p) {
    d <- tryCatch(data.table::fread(p, data.table = FALSE), error = function(e) NULL)
    if (is.null(d) || !nrow(d) || !"Feature" %in% names(d)) return(NULL)
    vcol <- if ("Gain" %in% names(d)) "Gain" else if ("Importance" %in% names(d)) "Importance" else return(NULL)
    key <- sub("^10_importance_", "", sub("\\.csv$", "", basename(p)))
    d <- d[order(-d[[vcol]]), ]
    tibble::tibble(cell = key, model = sub("_.*$", "", key),
                   Feature = d$Feature[seq_len(min(per_cell, nrow(d)))],
                   rank = seq_len(min(per_cell, nrow(d))))
  }))
  if (!nrow(rk)) return(invisible(NULL))
  n_cells <- dplyr::n_distinct(rk$cell)
  summ <- rk |>
    dplyr::group_by(Feature) |>
    dplyr::summarise(n_cells = dplyr::n_distinct(cell),
                     best_rank = min(rank), median_rank = stats::median(rank),
                     .groups = "drop") |>
    dplyr::mutate(pct_cells = 100 * n_cells / !!n_cells) |>
    dplyr::arrange(dplyr::desc(n_cells), median_rank)
  utils::write.csv(summ, file.path(cfg$OUT_DIR, "top_factors_across_winners.csv"),
                   row.names = FALSE)
  d <- utils::head(summ, top_n)
  d$Feature <- pretty_feature(d$Feature)
  p <- ggplot(d, aes(x = n_cells, y = stats::reorder(Feature, n_cells))) +
    geom_col(fill = "#1b9e77") +
    geom_text(aes(label = sprintf("median rank %.0f", median_rank)),
              hjust = -0.08, size = 2.7) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.22)),
                       limits = c(0, n_cells)) +
    labs(x = sprintf("Number of winning cells ranking it top-%d (of %d)", per_cell, n_cells),
         y = NULL, title = "Most consistently important predictors",
         subtitle = paste("Ranked within each cell before pooling - importance scales",
                          "differ by model and are not directly comparable")) +
    theme_bw(base_size = 10)
  print(p)
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "top_factors_across_winners.pdf"), p,
                  width = 9, height = 6)
  vlog("top factors: ", nrow(summ), " features across ", n_cells, " winning cells",
       level = "ok")
  invisible(p)
}

# --- Effect-size forests for the interpretable (statistical) models ----------
# Hazard ratios (PWP, cluster-robust CI) and odds ratios (logistic, Wald CI), ranked by effect size.
.coef_table <- function(fit, kind) {
  if (kind == "coxme") {
    # coxme has no summary()$coefficients; assemble from fixef + vcov. Wald
    # p-values, matching how the GWAS null model's covariate effects are read.
    b  <- coxme::fixef(fit)
    se <- sqrt(diag(as.matrix(stats::vcov(fit))))
    se <- se[seq_along(b)]
    z  <- b / se
    return(tibble::tibble(term = names(b), estimate = exp(b),
                          lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
                          p = 2 * stats::pnorm(-abs(z)),
                          effect = "Hazard ratio"))
  }
  if (kind == "coxph") {
    s  <- summary(fit)$coefficients
    if (is.null(s) || !nrow(s)) return(NULL)
    se <- if ("robust se" %in% colnames(s)) s[, "robust se"] else s[, "se(coef)"]
    b  <- s[, "coef"]; p <- s[, ncol(s)]
    tibble::tibble(term = rownames(s), estimate = exp(b),
                   lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
                   p = p, effect = "Hazard ratio")
  } else {
    s <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
    if (is.null(s) || !nrow(s)) return(NULL)
    s <- s[rownames(s) != "(Intercept)", , drop = FALSE]
    b <- s[, "Estimate"]; se <- s[, "Std. Error"]
    tibble::tibble(term = rownames(s), estimate = exp(b),
                   lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
                   p = s[, ncol(s)], effect = "Odds ratio")
  }
}

# Predictors that are functions or near-duplicates of another predictor in the same model:
# excluded from the ranked figure and flagged in the CSV (display only; the models keep them).
.COLLINEAR_BY_CONSTRUCTION <- c(
  age_lt_25            = "deterministic function of age_at_first_stone",
  adjca                = "albumin-adjusted calcium; r = 0.85 with calcium",
  Optimal_cutpoint_ge  = "dichotomisation of PRS_cont",
  Optimal_cutpoint_le  = "dichotomisation of PRS_cont",
  Top_decile           = "dichotomisation of PRS_cont",
  Bottom_decile        = "dichotomisation of PRS_cont",
  Top_quartile         = "dichotomisation of PRS_cont",
  Bottom_quartile      = "dichotomisation of PRS_cont")

effect_size_forest <- function(registry, clean_df, ag_df, tags = NULL,
                               top_n = 25L, sig_only = FALSE,
                               min_support = 10L, drop_unstable = TRUE) {
  suppressMessages(library(ggplot2))
  want <- names(registry)[vapply(registry, function(e)
    isTRUE(e$model %in% c("pwp_gt", "pwp_tt", "frailty", "glm")), logical(1))]
  if (!is.null(tags)) want <- intersect(want, tags)
  if (!length(want)) { vlog("effect-size forest: no PWP/logistic cells in the registry",
                            level = "warn"); return(invisible(NULL)) }
  rows <- list()
  for (tg in want) {
    ent  <- registry[[tg]]
    cell <- tryCatch(load_cell(ent, clean_df, ag_df), error = function(e) NULL)
    if (is.null(cell)) next
    fit <- cell$res$final_fit
    ct  <- .coef_table(fit$model,
                       if (identical(fit$kind, "glm_binary")) "glm"
                       else if (identical(fit$kind, "frailty")) "coxme" else "coxph")
    if (!is.null(ct)) {
      # sparse binary predictors are flagged rather than ranked
      tr <- cell$df[cell$splits$train_idx, , drop = FALSE]
      # exposed participants (not rows) per binary predictor
      pid <- if ("participant_id" %in% names(tr)) as.character(tr$participant_id) else seq_len(nrow(tr))
      ct$support <- vapply(ct$term, function(tm) {
        if (!tm %in% names(tr)) return(NA_real_)
        v <- suppressWarnings(as.numeric(tr[[tm]]))
        if (length(setdiff(unique(v[is.finite(v)]), c(0, 1)))) return(NA_real_)  # continuous
        length(unique(pid[which(v == 1)]))
      }, numeric(1))
      # continuous terms rescaled to per 1 SD; binary terms stay present vs absent
      ct$per_sd <- FALSE
      for (i in seq_len(nrow(ct))) {
        tm <- ct$term[i]
        if (!tm %in% names(tr) || !is.na(ct$support[i])) next   # absent or binary
        sdv <- stats::sd(suppressWarnings(as.numeric(tr[[tm]])), na.rm = TRUE)
        if (!is.finite(sdv) || sdv <= 0) next
        ct$estimate[i] <- ct$estimate[i]^sdv
        ct$lo[i] <- ct$lo[i]^sdv; ct$hi[i] <- ct$hi[i]^sdv
        ct$per_sd[i] <- TRUE
      }
      sparse    <- !is.na(ct$support) & ct$support < min_support
      separated <- !is.finite(ct$estimate) | ct$estimate > 100 | ct$estimate < 0.01
      collinear <- ct$term %in% names(.COLLINEAR_BY_CONSTRUCTION) &
                   vapply(ct$term, function(tm) {
                     # only collinear if the partner term is ALSO in this model
                     pt <- if (tm == "age_lt_25") "age_at_first_stone"
                           else if (tm == "adjca") "calcium" else "PRS_cont"
                     pt %in% ct$term
                   }, logical(1))
      ct$reason <- ifelse(separated, "separated",
                   ifelse(sparse, "few exposed participants",
                   ifelse(collinear, "collinear by construction", NA_character_)))
      ct$unstable <- sparse | separated | collinear
      ct$frailty_var <- if (identical(fit$kind, "frailty")) fit$frailty_var %||% NA_real_ else NA_real_
      rows[[tg]] <- dplyr::mutate(ct, tag = tg, model = ent$model,
                                  label = ent$label, outcome = ent$outcome)
    }
    rm(cell, fit); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }
  if (!length(rows)) return(invisible(NULL))
  d <- dplyr::bind_rows(rows)
  utils::write.csv(d, file.path(cfg$OUT_DIR, "effect_sizes_pwp_logistic.csv"),
                   row.names = FALSE)
  plots <- list()
  for (tg in unique(d$tag)) {
    dd <- dplyr::filter(d, tag == tg, is.finite(estimate), is.finite(lo), is.finite(hi))
    n_drop <- sum(dd$unstable, na.rm = TRUE)
    if (drop_unstable) dd <- dplyr::filter(dd, !unstable)
    if (sig_only) dd <- dplyr::filter(dd, p < 0.05)
    if (!nrow(dd)) next
    # rank by distance from the null on the log scale, so a protective effect of
    # the same strength as a harmful one sorts alongside it
    fv <- suppressWarnings(dd$frailty_var[1])
    dd <- dd |> dplyr::mutate(mag = abs(log(estimate))) |>
      dplyr::arrange(dplyr::desc(mag)) |> utils::head(top_n)
    attr(dd, "frailty_var") <- fv
    eff <- dd$effect[1]
    dd$term <- pretty_feature(dd$term)
    p <- ggplot(dd, aes(x = estimate, y = stats::reorder(term, mag))) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
      geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                    width = 0.25, colour = "grey35") +
      geom_point(aes(colour = p < 0.05), size = 2.3) +
      scale_colour_manual(values = c(`TRUE` = "#d95f02", `FALSE` = "grey55"),
                          labels = c(`TRUE` = "p < 0.05", `FALSE` = "n.s."), name = NULL) +
      scale_x_continuous(trans = "log10") +
      labs(x = paste0(eff, " per 1 SD (continuous) / present vs absent (binary), 95% CI, log scale"),
           y = NULL,
           title = paste0(eff, "s ranked by effect size - ",
                          pretty_series(dd$model[1], dd$label[1])),
           subtitle = paste0("Continuous predictors per 1 SD; binary predictors present vs absent. ",
                             "Correlated predictors (e.g. PRS and its dichotomisations, calcium and ",
                             "adjusted calcium) inflate individual coefficient variance. ",
                             if (grepl("^pwp", tg)) "Cluster-robust CI. "
                             else if (grepl("^frailty", tg))
                               sprintf("Shared-frailty (GWAS null-model) specification; frailty variance %s. ",
                                       { fv <- attr(dd, "frailty_var")
                                         if (is.null(fv) || !is.finite(fv)) "NA" else sprintf("%.3f", fv) })
                             else "Wald CI. ",
                             if (n_drop) sprintf("%d term(s) suppressed (see CSV): fewer than %d exposed participants, a separated estimate, or collinear by construction.",
                                                 n_drop, min_support) else "")) +
      theme_bw(base_size = 9)
    print(p)
    ggplot2::ggsave(file.path(cfg$OUT_DIR, paste0("effect_forest_", tg, ".pdf")), p,
                    width = 8, height = 7)
    plots[[tg]] <- p
  }
  vlog("effect-size forests: ", length(plots), " figure(s) from ",
       dplyr::n_distinct(d$tag), " model(s)", level = "ok")
  invisible(plots)
}

# --- KM + recurrent-event (MCF) curves by model-defined risk group -----------
# Each model is dichotomised at its three operating points (Youden; rule-out, sensitivity >=
# cfg$RULEOUT_MIN_SENS; rule-in, specificity >= cfg$RULEIN_MIN_SPEC), derived on the validation
# split. KM: time to the next stone; MCF: Nelson-Aalen mean cumulative number of events.
.OP_MODE_LABELS <- c(balanced = "Optimised (Youden)",
                     rule_out = "Sensitivity-biased (rule-out)",
                     rule_in  = "Specificity-biased (rule-in)")

.mcf_by_group <- function(d) {
  sf <- survival::survfit(survival::Surv(tstart, tstop, event) ~ grp, data = d)
  st <- if (is.null(sf$strata)) stats::setNames(length(sf$time), "grp=all") else sf$strata
  data.frame(time = sf$time, mcf = sf$cumhaz,
             grp = rep(sub("^grp=", "", names(st)), st))
}

km_mcf_by_operating_point <- function(winners, registry, clean_df, ag_df,
                                      outcomes = c("ag", "from_event1_rec_def1",
                                                   "from_eventAny_rec_def1"),
                                      extra_tags = NULL) {
  suppressMessages({ library(ggplot2); library(survival) })
  # winners for the requested outcomes plus any cell named in extra_tags (e.g. PWP gap-time)
  tags <- unique(c(winners$key[winners$outcome %in% outcomes],
                   intersect(extra_tags, names(registry))))
  tags <- tags[tags %in% names(registry)]
  if (!length(tags)) { vlog("KM/MCF: no eligible cell among ",
                            paste(outcomes, collapse = ", "), level = "warn")
                       return(invisible(NULL)) }
  y5 <- clean_df |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     y5 = suppressWarnings(as.integer(actual_k1)))
  ag <- ag_df |> dplyr::mutate(participant_id = as.character(participant_id))
  made <- list(); km_all <- list(); mcf_all <- list()

  for (tg in tags) {
    ent <- registry[[tg]]
    if (is.null(ent)) next
    cell <- tryCatch(load_cell(ent, clean_df, ag_df), error = function(e) NULL)
    if (is.null(cell)) next
    is_bin <- identical(ent$kind, "binary")

    # one score per participant, on both the validation and test splits
    score_split <- function(idx) {
      pp <- cell$recipe$transform(cell$res$recipe_state,
                                  cell$df[idx, , drop = FALSE], in_training = FALSE)
      pr <- tryCatch(cell$res$final_fit$predict_risk(pp), error = function(e) NULL)
      if (is.null(pr)) return(NULL)
      if (is_bin) pr <- apply_platt(cell$res$platt, pr)
      if (!is_bin) {                       # AG frame: keep the first interval only
        o <- order(pp$participant_id, pp$tstart); pp <- pp[o, ]; pr <- pr[o]
        f1 <- !duplicated(pp$participant_id); pp <- pp[f1, ]; pr <- pr[f1]
      }
      out <- data.frame(participant_id = as.character(pp$participant_id), score = as.numeric(pr))
      out$y <- if (is_bin) suppressWarnings(as.integer(pp$actual)) else
        y5$y5[match(out$participant_id, y5$participant_id)]
      out[is.finite(out$score) & !is.na(out$y), , drop = FALSE]
    }
    v <- score_split(cell$splits$val_idx); t <- score_split(cell$splits$test_idx)
    if (is.null(v) || is.null(t) || !nrow(v) || !nrow(t)) next
    # thresholds frozen in the model bundle; re-derived only if absent
    ops <- tryCatch(.stored_operating_points(ent), error = function(e) NULL)
    if (is.null(ops)) ops <- derive_operating_points(v$score, v$y)
    if (is.null(ops)) { vlog("KM/MCF: no operating points for ", tg, level = "warn"); next }

    for (md in names(.OP_MODE_LABELS)) {
      thr <- ops[[md]]; if (is.null(thr) || !is.finite(thr)) next
      grp <- factor(ifelse(t$score >= thr, "High risk", "Low risk"),
                    levels = c("Low risk", "High risk"))
      flag <- data.frame(participant_id = t$participant_id, grp = grp)
      d <- dplyr::inner_join(ag, flag, by = "participant_id") |>
        dplyr::filter(!is.na(grp), is.finite(tstart), is.finite(tstop), tstop > tstart)
      if (!nrow(d) || dplyr::n_distinct(d$grp) < 2L) next

      # KM: time to the next event, first interval per participant
      d1 <- d |> dplyr::arrange(participant_id, tstart) |>
        dplyr::distinct(participant_id, .keep_all = TRUE)
      sf <- survival::survfit(survival::Surv(tstop - tstart, event) ~ grp, data = d1)
      lr <- tryCatch(survival::survdiff(survival::Surv(tstop - tstart, event) ~ grp, data = d1),
                     error = function(e) NULL)
      pv <- if (!is.null(lr)) 1 - stats::pchisq(lr$chisq, length(lr$n) - 1) else NA_real_
      st <- if (is.null(sf$strata)) stats::setNames(length(sf$time), "grp=all") else sf$strata
      km_all[[length(km_all) + 1L]] <- data.frame(
        time = sf$time, surv = sf$surv, grp = rep(sub("^grp=", "", names(st)), st),
        mode = unname(.OP_MODE_LABELS[md]), tag = tg,
        n_high = sum(d1$grp == "High risk"), n_low = sum(d1$grp == "Low risk"),
        p = pv)
      mcf_all[[length(mcf_all) + 1L]] <- cbind(.mcf_by_group(d),
        mode = unname(.OP_MODE_LABELS[md]), tag = tg)
    }
    made[[tg]] <- TRUE
    rm(cell); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }
  if (!length(km_all)) { vlog("KM/MCF: nothing to plot", level = "warn"); return(invisible(NULL)) }

  kmd <- dplyr::bind_rows(km_all); mcd <- dplyr::bind_rows(mcf_all)
  ord <- unname(.OP_MODE_LABELS)
  kmd$mode <- factor(kmd$mode, levels = ord); mcd$mode <- factor(mcd$mode, levels = ord)
  utils::write.csv(kmd, file.path(cfg$OUT_DIR, "km_by_operating_point.csv"), row.names = FALSE)
  utils::write.csv(mcd, file.path(cfg$OUT_DIR, "mcf_by_operating_point.csv"), row.names = FALSE)

  cols <- c(`Low risk` = "#1b9e77", `High risk` = "#d95f02")
  out <- list()
  for (tg in unique(kmd$tag)) {
    ent <- registry[[tg]]; ttl <- pretty_series(ent$model, ent$label)
    k <- dplyr::filter(kmd, tag == tg); m <- dplyr::filter(mcd, tag == tg)
    ann <- k |> dplyr::group_by(mode) |>
      dplyr::summarise(lab = sprintf("high %d / low %d\nlog-rank p %s",
                                     dplyr::first(n_high), dplyr::first(n_low),
                                     { pp <- dplyr::first(p)
                                       if (is.na(pp)) "= NA" else if (pp < 0.001) "< 0.001"
                                       else paste0("= ", sprintf("%.3f", pp)) }), .groups = "drop")
    p_km <- ggplot(k, aes(time, surv, colour = grp)) +
      geom_step(linewidth = 0.8) + facet_wrap(~ mode) +
      geom_text(data = ann, aes(x = Inf, y = Inf, label = lab), inherit.aes = FALSE,
                hjust = 1.05, vjust = 1.15, size = 2.7) +
      scale_colour_manual(values = cols, name = NULL) + ylim(0, 1) +
      coord_cartesian(xlim = c(0, cfg$PLOT_MAX_YEARS %||% 10)) +
      labs(x = "Years to next stone event", y = "Event-free probability",
           title = paste0("Time to next stone by model risk group - ", ttl),
           subtitle = "Thresholds derived on the validation split; curves on the held-out test split") +
      theme_bw(base_size = 10) + theme(legend.position = "bottom")
    p_mcf <- ggplot(m, aes(time, mcf, colour = grp)) +
      geom_step(linewidth = 0.8) + facet_wrap(~ mode) +
      scale_colour_manual(values = cols, name = NULL) +
      coord_cartesian(xlim = c(0, cfg$PLOT_MAX_YEARS %||% 10)) +
      labs(x = "Years since index", y = "Mean cumulative stone events",
           title = paste0("Recurrent-event burden by model risk group - ", ttl),
           subtitle = "Nelson-Aalen mean cumulative function; counts every episode, not just the first") +
      theme_bw(base_size = 10) + theme(legend.position = "bottom")
    print(p_km); print(p_mcf)
    ggplot2::ggsave(file.path(cfg$OUT_DIR, paste0("km_operating_points_", tg, ".pdf")),
                    p_km, width = 11, height = 4.5)
    ggplot2::ggsave(file.path(cfg$OUT_DIR, paste0("mcf_operating_points_", tg, ".pdf")),
                    p_mcf, width = 11, height = 4.5)
    out[[tg]] <- list(km = p_km, mcf = p_mcf)
  }
  vlog("KM/MCF by operating point: ", length(out), " model(s) x 3 thresholds", level = "ok")
  invisible(out)
}
