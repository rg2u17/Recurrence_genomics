## ml_14_extra_validation.R: time-dependent AUC for the recurrent-event models and
## discrimination within subgroups (with n and event counts, suppressed below
## cfg$SUBGROUP_MIN_N / cfg$SUBGROUP_MIN_EVENTS).

## ---- 1. time-dependent AUC --------------------------------------------------
## Cumulative/dynamic AUC(t): cases are those with an event by t, controls those
## still event-free at t.
##
## timeROC has no left-truncation argument, so this is computed on gap time (the
## scale the gap-time learners are fitted on), not as an Andersen-Gill AUC on total
## time. Intervals are treated as independent, so CIs are not reported by default.
time_dependent_auc <- function(registry, clean_df, ag_df,
                               times = cfg$TD_AUC_TIMES %||% c(1, 2, 5, 10),
                               tags = NULL) {
  if (!requireNamespace("timeROC", quietly = TRUE)) {
    vlog("time-dependent AUC: timeROC not installed - skipped", level = "warn")
    return(NULL)
  }
  ag_tags <- names(registry)[vapply(registry, function(e) identical(e$kind, "ag"), logical(1))]
  if (!is.null(tags)) ag_tags <- intersect(ag_tags, tags)
  if (!length(ag_tags)) { vlog("time-dependent AUC: no recurrent-event cells", level = "warn")
                          return(NULL) }

  rows <- list()
  for (tg in ag_tags) {
    ent  <- registry[[tg]]
    cell <- tryCatch(load_cell(ent, clean_df, ag_df), error = function(e) NULL)
    if (is.null(cell)) next
    test_pp <- cell$recipe$transform(cell$res$recipe_state,
                                     cell$df[cell$splits$test_idx, , drop = FALSE],
                                     in_training = FALSE)
    pr <- tryCatch(cell$res$final_fit$predict_risk(test_pp), error = function(e) NULL)
    if (is.null(pr) || !any(is.finite(pr))) next

    gap <- pmax(test_pp$tstop - test_pp$tstart, 1e-6)
    ok  <- is.finite(pr) & is.finite(gap) & !is.na(test_pp$event)
    tt  <- times[times < max(gap[ok], na.rm = TRUE)]
    if (!length(tt)) next
    r <- tryCatch(
      timeROC::timeROC(T = gap[ok], delta = as.integer(test_pp$event[ok]),
                       marker = pr[ok], cause = 1, times = tt, iid = FALSE),
      error = function(e) { vlog("timeROC failed for ", tg, ": ",
                                 conditionMessage(e), level = "warn"); NULL })
    if (is.null(r)) next
    rows[[tg]] <- tibble::tibble(
      tag = tg, model = ent$model, label = ent$label, outcome = ent$outcome,
      time = tt, auc = as.numeric(r$AUC),
      n_cases = as.integer(r$Stats[, "Cases"]),
      n_controls = as.integer(r$Stats[, "survivor at t"]))
    rm(cell, test_pp, pr); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }
  if (!length(rows)) return(NULL)
  out <- dplyr::bind_rows(rows)
  utils::write.csv(out, file.path(cfg$OUT_DIR, "time_dependent_auc.csv"), row.names = FALSE)
  vlog("time-dependent AUC: ", dplyr::n_distinct(out$tag), " cell(s) x ",
       dplyr::n_distinct(out$time), " horizon(s)", level = "ok")
  out
}

time_dependent_auc_plot <- function(td) {
  if (is.null(td) || !nrow(td)) return(invisible(NULL))
  suppressMessages(library(ggplot2))
  p <- ggplot(td, aes(time, auc, colour = pretty_series(model, label))) +
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
    geom_line() + geom_point(size = 2) +
    coord_cartesian(ylim = c(0.4, 1)) +
    labs(x = "Years since previous event (gap time)", y = "Cumulative/dynamic AUC(t)",
         colour = NULL, title = "Time-dependent AUC - recurrent-event models",
         subtitle = "Gap-time scale (timeROC has no left-truncation term); intervals clustered within participant") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom",
                                     legend.text = element_text(size = 7))
  print(p)
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "time_dependent_auc.pdf"), p, width = 10, height = 6)
  invisible(p)
}

## ---- 2. subgroup performance ------------------------------------------------
## Headline metric within each level of the requested variables, with subgroup n
## and event count. There is no ancestry column in the feature frame; pass it via
## `extra` to stratify by it.
subgroup_performance <- function(preds, clean_df,
                                 vars = cfg$SUBGROUP_VARS %||% c("sex", "age_band"),
                                 min_n = cfg$SUBGROUP_MIN_N %||% 50L,
                                 min_events = cfg$SUBGROUP_MIN_EVENTS %||% 10L,
                                 extra = NULL) {
  if (!"participant_id" %in% names(preds)) {
    vlog("subgroup: predictions carry no participant_id - cannot join covariates",
         level = "warn"); return(NULL)
  }
  cov <- clean_df |> dplyr::select(dplyr::any_of(c("participant_id", "sex",
                                                   "age_at_first_stone")))
  if (!is.null(extra)) cov <- dplyr::left_join(cov, extra, by = "participant_id")
  cov <- cov |>
    dplyr::mutate(participant_id = as.character(participant_id),
                  age_band = if ("age_at_first_stone" %in% names(cov))
                    cut(age_at_first_stone, breaks = c(-Inf, 40, 55, 70, Inf),
                        labels = c("<40", "40-54", "55-69", ">=70")) else NA)

  d <- preds |>
    dplyr::mutate(participant_id = as.character(participant_id)) |>
    dplyr::left_join(cov, by = "participant_id") |>
    dplyr::filter(is.finite(pred), !is.na(y))

  vars <- intersect(vars, names(d))
  if (!length(vars)) { vlog("subgroup: none of the requested variables are present",
                            level = "warn"); return(NULL) }

  out <- purrr::map_dfr(vars, function(v) {
    d |>
      dplyr::filter(!is.na(.data[[v]])) |>
      dplyr::group_by(variable = v, level = as.character(.data[[v]]),
                      model, label, outcome, kind, cohort) |>
      dplyr::summarise(
        n = dplyr::n(), n_events = sum(y == 1L, na.rm = TRUE),
        metric = dplyr::first(ifelse(kind == "binary", "AUC", "AUC_5y")),
        value = {
          # suppressed below the minimum n / events
          if (dplyr::n() < min_n || sum(y == 1L, na.rm = TRUE) < min_events ||
              length(unique(y)) < 2L) NA_real_ else auc_binary(y, pred)
        },
        .groups = "drop")
  })
  # Drop stratifiers with a single level within an outcome (e.g. from_event in
  # the per-event targets).
  out <- out |>
    dplyr::group_by(variable, model, label, outcome, cohort) |>
    dplyr::filter(dplyr::n_distinct(level) > 1L) |>
    dplyr::ungroup()
  utils::write.csv(out, file.path(cfg$OUT_DIR, "subgroup_performance.csv"), row.names = FALSE)
  n_sup <- sum(is.na(out$value))
  vlog("subgroup performance: ", nrow(out), " rows (", n_sup,
       " suppressed for n < ", min_n, " or events < ", min_events, ")", level = "ok")
  out
}

subgroup_plot <- function(sg, cohort_keep = "UKB (MA PRS)") {
  if (is.null(sg) || !nrow(sg)) return(invisible(NULL))
  suppressMessages(library(ggplot2))
  d <- sg |> dplyr::filter(!is.na(value))
  if ("cohort" %in% names(d) && !is.null(cohort_keep))
    d <- dplyr::filter(d, cohort == cohort_keep)
  if (!nrow(d)) return(invisible(NULL))
  d$level <- pretty_subgroup_level(d$variable, d$level)
  # Same discrimination banding as the ml_11 forests (red < 0.5, amber 0.5-0.7,
  # green >= 0.7); bands drawn first so they sit behind the points.
  p <- ggplot(d, aes(x = value, y = level, colour = pretty_series(model, label))) +
    .discrimination_zones() +
    geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
    facet_grid(pretty_subgroup_var(variable) ~ pretty_outcome(outcome),
               scales = "free_y", space = "free_y") +
    coord_cartesian(xlim = c(0.4, 1)) +
    labs(x = "AUC within subgroup", y = NULL, colour = NULL,
         title = "Subgroup performance",
         subtitle = sprintf("Suppressed where n < %d or events < %d",
                            cfg$SUBGROUP_MIN_N %||% 50L, cfg$SUBGROUP_MIN_EVENTS %||% 10L)) +
    theme_bw(base_size = 9) + theme(legend.position = "bottom",
                                    legend.text = element_text(size = 7))
  print(p)
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "subgroup_performance.pdf"), p,
                  width = 11, height = 8)
  invisible(p)
}
