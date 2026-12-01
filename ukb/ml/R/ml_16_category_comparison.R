## ml_16_category_comparison.R: per-event, any-event and recurrent-event models compared on the same
## endpoint (>=k further events within 5 years) within each starting-event stratum, against EAU.
## Inputs: held-out predictions, registry, cached frames. Outputs: cfg$OUT_DIR/category_comparison_*,
## recurrent_on_binary.csv, category_verdict.csv, category_eau_tests.csv.

.CAT_LABELS <- c(per_event  = "Per-event (one model per starting event)",
                 any_event  = "Any-event (single pooled model)",
                 recurrent  = "Recurrent-event (single counting-process model)",
                 eau        = "EAU")

.auc_ci <- function(y, p) {
  ok <- is.finite(p) & !is.na(y)
  if (sum(ok) < 30L || length(unique(y[ok])) < 2L)
    return(c(value = NA_real_, lo = NA_real_, hi = NA_real_, n = sum(ok),
             ev = sum(y[ok] == 1L, na.rm = TRUE)))
  r  <- pROC::roc(y[ok], p[ok], quiet = TRUE, direction = "<")
  ci <- tryCatch(as.numeric(pROC::ci.auc(r, method = "delong")),
                 error = function(e) c(NA, as.numeric(r$auc), NA))
  c(value = as.numeric(r$auc), lo = ci[1], hi = ci[3],
    n = sum(ok), ev = sum(y[ok] == 1L, na.rm = TRUE))
}

# Cumulative/dynamic AUC at the horizon (Uno): IPCW-weighted Mann-Whitney AUC using the ml_04b
# `ipcw` weights; same estimand as ml_24 .ext_auc_cd. Participant-clustered bootstrap CI.
.auc_cd <- function(y, p, w, id) {
  ok <- is.finite(p) & !is.na(y) & is.finite(w) & w > 0
  if (sum(ok) < 30L || length(unique(y[ok])) < 2L)
    return(c(value = NA_real_, lo = NA_real_, hi = NA_real_, n = sum(ok),
             ev = sum(y[ok] == 1L, na.rm = TRUE)))
  ci <- boot_ci_cluster(auc_weighted, y[ok], p[ok], w[ok], id[ok])
  c(value = auc_weighted(y[ok], p[ok], w[ok]), lo = ci[1], hi = ci[2],
    n = sum(ok), ev = sum(y[ok] == 1L))
}
# one row's AUC from a frame carrying y, pred, ipcw, participant_id
.auc_by <- function(x, method, marker = "pred") {
  if (identical(method, "cd")) .auc_cd(x$y, x[[marker]], x$ipcw, x$participant_id)
  else .auc_ci(x$y, x[[marker]])
}
.CD_XLAB <- "Time-dependent AUC at 5 years for >=1 subsequent event (IPCW, 95% CI)"
# Footnote for the pooled column: pooling strata with different base rates credits stratum membership.
.ALL_TRANSITIONS_NOTE <- paste0(
  "\"Any event\" pools every starting event (the any-event analysis), so its AUC also rewards telling early from late events, which recur at different rates.\n",
  "It can exceed every within-event value (see EAU and XGBoost-Cox); compare models within the event columns.")

## ---- primary endpoint 1: >=1 subsequent event within 5 years ----------------
# EAU benchmark rows on the same endpoint and strata: the composite flag within each starting
# event, and "EAU high risk or >= 2 events" pooled (from_event is constant within a stratum).
.eau_category_rows <- function(p, k, method = "complete") {
  pe <- p |> dplyr::filter(kind == "binary",
                           grepl(sprintf("^from_event[0-9]+_rec_def%d$", k), outcome))
  if (!nrow(pe) || !"from_event" %in% names(pe)) return(NULL)
  base <- pe |>
    dplyr::mutate(participant_id = as.character(participant_id),
                  from_event = as.integer(from_event)) |>
    dplyr::distinct(participant_id, from_event, y, .keep_all = TRUE) |>
    dplyr::select(participant_id, from_event, y, dplyr::any_of("ipcw"))
  g <- tryCatch(.grid_outcomes(), error = function(e) NULL)
  if (is.null(g) || !all(c("participant_id", "from_event", "eau_high") %in% names(g))) {
    vlog("category comparison: eau_high unavailable -- EAU benchmark column omitted",
         level = "warn")
    return(NULL)
  }
  d <- base |>
    dplyr::inner_join(
      g |> dplyr::transmute(participant_id = as.character(participant_id),
                            from_event = as.integer(from_event),
                            eau_high = suppressWarnings(as.integer(eau_high))),
      by = c("participant_id", "from_event")) |>
    dplyr::filter(!is.na(eau_high), !is.na(y))
  if (!nrow(d)) return(NULL)

  .row <- function(z, x, cat, stratum, lab) {
    y <- z$y
    if (length(unique(x)) < 2L || length(unique(y)) < 2L) return(NULL)
    # .auc_ci/.auc_cd return a named vector
    a <- if (identical(method, "cd")) .auc_cd(y, x, z$ipcw, z$participant_id)
         else .auc_ci(y, x)
    if (!is.finite(a[["value"]])) return(NULL)
    tibble::tibble(category = cat, stratum = stratum, model = "EAU", label = lab,
                   value = unname(a[["value"]]), lo = unname(a[["lo"]]),
                   hi = unname(a[["hi"]]), n = unname(a[["n"]]),
                   ev = unname(a[["ev"]]))
  }
  # one row per stratum; pooled flag fixed at >= 2 events rather than chosen on the outcome
  out <- list()
  for (j in sort(unique(d$from_event))) {
    z <- d[d$from_event == j, ]
    out[[length(out) + 1L]] <- .row(z, z$eau_high, "eau", j, "EAU")
  }
  pooled_flag <- pmax(d$eau_high, as.integer(d$from_event >= 2L), na.rm = TRUE)
  out[[length(out) + 1L]] <- .row(d, pooled_flag, "eau", NA_integer_, "EAU")
  vlog("category comparison: EAU comparator = composite within each starting ",
       "event, and 'EAU + >=2 events' pooled", level = "ok")

  dplyr::bind_rows(out)
}

# Rows per (category, stratum, model, label) for recurrence definition k.
# method = "cd": time-dependent AUC (needs attr(recurrent, "preds") for the recurrent rows);
# "complete": complete-case AUC, written to *_completecase.csv as the sensitivity analysis.
# `recurrent` (recurrent_on_binary() output) places the counting-process model in every stratum.
category_comparison_binary <- function(preds, cohort = "UKB (MA PRS)",
                                       labels = c("all_portable", "clinical"),
                                       k = 1L, recurrent = NULL,
                                       method = c("cd", "complete")) {
  suppressMessages(library(pROC))
  method <- match.arg(method)
  if (method == "cd" && !"ipcw" %in% names(preds))
    stop("method = 'cd' needs the `ipcw` column on preds (ml_04b)")
  p <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels,
                  is.finite(pred), !is.na(y))

  rows <- list()

  # (a) PER-EVENT: each dedicated model, in its own stratum by construction
  pe <- p |> dplyr::filter(grepl(sprintf("^from_event[0-9]+_rec_def%d$", k), outcome))
  if (nrow(pe)) {
    pe$stratum <- as.integer(sub("^from_event([0-9]+)_rec_def[0-9]+$", "\\1", pe$outcome))
    rows[[length(rows) + 1L]] <- pe |>
      dplyr::group_by(category = "per_event", stratum, model, label) |>
      dplyr::group_modify(~ tibble::as_tibble_row(.auc_by(.x, method))) |>
      dplyr::ungroup()
  }

  # (b) ANY-EVENT: the single pooled model, broken down by starting event
  ae <- p |> dplyr::filter(outcome == sprintf("from_eventAny_rec_def%d", k))
  if (nrow(ae) && "from_event" %in% names(ae) && any(!is.na(ae$from_event))) {
    rows[[length(rows) + 1L]] <- ae |>
      dplyr::filter(!is.na(from_event)) |>
      dplyr::group_by(category = "any_event", stratum = as.integer(from_event),
                      model, label) |>
      dplyr::group_modify(~ tibble::as_tibble_row(.auc_by(.x, method))) |>
      dplyr::ungroup()
    # and pooled across all transitions (stratum = NA -> "All")
    rows[[length(rows) + 1L]] <- ae |>
      dplyr::group_by(category = "any_event", stratum = NA_integer_, model, label) |>
      dplyr::group_modify(~ tibble::as_tibble_row(.auc_by(.x, method))) |>
      dplyr::ungroup()
  } else if (k > 1L) {
    tr <- any_event_transported(preds, k = k, cohort = cohort, labels = labels)
    if (!is.null(tr) && nrow(tr)) rows[[length(rows) + 1L]] <- tr
  } else if (nrow(ae)) {
    vlog("category comparison: any-event predictions carry no `from_event`, so the ",
         "pooled model cannot be broken down by starting event. Re-render so ",
         "prep_binary_grid() -> collect_predictions() carry the column.",
         level = "warn")
  }

  # (c) RECURRENT-EVENT: the counting-process score on the same binary endpoint. The fallback
  #     (first interval only, stratum 1) applies at k = 1 only, as survival rows carry actual_k1.
  rp <- if (!is.null(recurrent)) attr(recurrent, "preds") else NULL
  if (method == "cd" && !is.null(rp) && nrow(rp)) {
    # re-scored from per-participant scores with the grid IPCW weight for each transition
    g <- tryCatch(.grid_outcomes(), error = function(e) NULL)
    wc <- paste0("ipcw_k", k)
    if (!is.null(g) && wc %in% names(g)) {
      gw <- g |> dplyr::transmute(participant_id = as.character(participant_id),
                                  from_event = as.integer(from_event),
                                  ipcw = as.numeric(.data[[wc]]))
      rk <- rp |> dplyr::filter(k == !!k) |>
        dplyr::mutate(participant_id = as.character(participant_id),
                      from_event = as.integer(from_event)) |>
        dplyr::inner_join(gw, by = c("participant_id", "from_event"))
      if (nrow(rk))
        rows[[length(rows) + 1L]] <- dplyr::bind_rows(
          rk |> dplyr::group_by(category = "recurrent", stratum = as.integer(stratum), model, label) |>
            dplyr::group_modify(~ tibble::as_tibble_row(.auc_by(.x, method))) |> dplyr::ungroup(),
          rk |> dplyr::group_by(category = "recurrent", stratum = NA_integer_, model, label) |>
            dplyr::group_modify(~ tibble::as_tibble_row(.auc_by(.x, method))) |> dplyr::ungroup()) |>
          dplyr::mutate(rec_split = "test")
    } else vlog("category comparison: grid has no ", wc, " -- recurrent rows omitted", level = "warn")
  } else if (method == "cd" && !is.null(recurrent)) {
    vlog("category comparison: `recurrent` carries no per-participant scores -- ",
         "re-run recurrent_on_binary(); recurrent rows omitted", level = "warn")
  } else if (!is.null(recurrent) && nrow(recurrent) && "k" %in% names(recurrent)) {
    rk <- recurrent |> dplyr::filter(k == !!k)
    if (nrow(rk))
      rows[[length(rows) + 1L]] <- rk |>
        dplyr::transmute(category = "recurrent", stratum, model, label,
                         value, lo, hi, n, ev,
                         rec_split = if ("split" %in% names(rk)) split else NA_character_)
  } else {
    # fallback: first interval only, so stratum 1 alone
    sv <- if (k == 1L) p |> dplyr::filter(kind == "survival") else p[0, ]
    if (nrow(sv))
      rows[[length(rows) + 1L]] <- sv |>
        dplyr::group_by(category = "recurrent", stratum = 1L, model, label) |>
        dplyr::group_modify(~ tibble::as_tibble_row(.auc_ci(.x$y, .x$pred))) |>
        dplyr::ungroup()
  }

  # (d) the EAU benchmark
  rows[[length(rows) + 1L]] <- .eau_category_rows(p, k, method)

  if (!length(rows)) return(NULL)
  out <- dplyr::bind_rows(rows) |> dplyr::filter(!is.na(value))
  # `transported` exists only when some row carried it
  if (!"transported" %in% names(out)) out$transported <- FALSE
  out <- out |>
    dplyr::mutate(transported = dplyr::coalesce(transported, FALSE),
                  category_label = ifelse(transported,
                    paste0(unname(.CAT_LABELS[category]), " - applied, not trained"),
                    unname(.CAT_LABELS[category])),
                  stratum_label = ifelse(is.na(stratum), "Any event",
                                         paste0("From event ", stratum)))
  out$k <- k
  out$method <- if (method == "cd")
    "cumulative/dynamic AUC at 5 y (IPCW, censoring-aware)"
  else "complete-case AUC (excludes censored < horizon)"
  if ("rec_split" %in% names(out)) {
    rs <- unique(stats::na.omit(out$rec_split))
    if (length(rs) && !all(rs == "test"))
      vlog("category comparison: the recurrent-event rows come from the ",
           paste(rs, collapse = "/"), " split while the other categories are ",
           "scored on test -- pass recurrent_on_binary(split = \"test\") for a ",
           "like-for-like figure", level = "warn")
  }
  utils::write.csv(out, file.path(cfg$OUT_DIR,
                   sprintf("category_comparison_binary_k%d%s.csv", k,
                           if (method == "cd") "" else "_completecase")), row.names = FALSE)
  vlog("category comparison (>=", k, " @5y): ", nrow(out), " rows across ",
       dplyr::n_distinct(out$category), " categories", level = "ok")
  out
}

## ---- applying the k=1 pooled model to the stricter targets ------------------
# The any-event model is trained on >=1 subsequent event; its scores are evaluated against the
# >=2 and >=3 targets for the same (participant, transition) rows without refitting.
any_event_transported <- function(preds, k, cohort = "UKB (MA PRS)",
                                  labels = c("all_portable", "clinical")) {
  if (k == 1L) return(NULL)
  ae <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels,
                  outcome == "from_eventAny_rec_def1",
                  is.finite(pred))
  if (!nrow(ae) || !"from_event" %in% names(ae)) return(NULL)
  g <- tryCatch(.grid_outcomes(), error = function(e) NULL)
  ycol <- paste0("actual_k", k)
  if (is.null(g) || !all(c("participant_id", "from_event", ycol) %in% names(g))) {
    vlog("transport: grid outcomes lack ", ycol, level = "warn"); return(NULL)
  }
  gg <- g |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     from_event = as.integer(from_event),
                     y_alt = suppressWarnings(as.integer(.data[[ycol]])))
  d <- ae |>
    dplyr::mutate(participant_id = as.character(participant_id),
                  from_event = as.integer(from_event)) |>
    dplyr::inner_join(gg, by = c("participant_id", "from_event")) |>
    dplyr::filter(!is.na(y_alt))
  if (!nrow(d)) return(NULL)
  dplyr::bind_rows(
    d |> dplyr::group_by(category = "any_event", stratum = from_event, model, label) |>
      dplyr::group_modify(~ tibble::as_tibble_row(.auc_ci(.x$y_alt, .x$pred))) |>
      dplyr::ungroup(),
    d |> dplyr::group_by(category = "any_event", stratum = NA_integer_, model, label) |>
      dplyr::group_modify(~ tibble::as_tibble_row(.auc_ci(.x$y_alt, .x$pred))) |>
      dplyr::ungroup()) |>
    dplyr::mutate(transported = TRUE)
}

## ---- can the counting-process score predict the PER-EVENT binary endpoints? --
# Scores each AG cell on every interval and evaluates the score at the start of transition e
# against the binary target for (participant, e), giving a row per stratum and definition.
# Defaults to the validation split; the split is recorded in the output.
# Models in .NON_DEPLOYABLE are dropped when deployable_only = TRUE (the list is empty).
.NON_DEPLOYABLE <- character(0)

recurrent_on_binary <- function(registry, clean_df, ag_df, split = c("val", "test"),
                                labels = c("all_portable", "all_portable_prs"),
                                ks = 1:3, deployable_only = FALSE) {
  split <- match.arg(split)
  suppressMessages(library(pROC))
  g <- tryCatch(.grid_outcomes(), error = function(e) NULL)
  if (is.null(g)) { vlog("recurrent_on_binary: no grid outcomes", level = "warn"); return(NULL) }
  ycols <- paste0("actual_k", ks)
  ycols <- ycols[ycols %in% names(g)]
  if (!length(ycols)) return(NULL)
  gg <- g |>
    dplyr::mutate(participant_id = as.character(participant_id),
                  from_event = as.integer(from_event)) |>
    dplyr::select(participant_id, from_event, dplyr::all_of(ycols))

  tags <- names(registry)[vapply(registry, function(e)
    !is.null(e) && identical(e$outcome, "ag") && e$label %in% labels &&
    (!deployable_only || !e$model %in% .NON_DEPLOYABLE), logical(1))]
  if (!length(tags)) { vlog("recurrent_on_binary: no AG cells", level = "warn"); return(NULL) }

  acc <- list(); praw <- list()
  for (tg in tags) {
    ent  <- registry[[tg]]
    cell <- tryCatch(load_cell(ent, clean_df, ag_df), error = function(e) NULL)
    if (is.null(cell)) next
    idx <- if (split == "val") cell$splits$val_idx else cell$splits$test_idx
    pp  <- cell$recipe$transform(cell$res$recipe_state,
                                 cell$df[idx, , drop = FALSE], in_training = FALSE)
    pr  <- tryCatch(cell$res$final_fit$predict_risk(pp), error = function(e) NULL)
    if (is.null(pr) || !"from_event_num" %in% names(pp)) { rm(cell); next }
    d <- tibble::tibble(participant_id = as.character(pp$participant_id),
                        from_event = as.integer(pp$from_event_num),
                        score = as.numeric(pr)) |>
      dplyr::filter(is.finite(score)) |>
      # one score per (participant, transition); intervals map 1:1 to transitions
      dplyr::distinct(participant_id, from_event, .keep_all = TRUE) |>
      dplyr::inner_join(gg, by = c("participant_id", "from_event"))
    if (!nrow(d)) { rm(cell); next }
    for (yc in ycols) {
      k <- as.integer(sub("actual_k", "", yc))
      dk <- d[!is.na(d[[yc]]), , drop = FALSE]
      if (!nrow(dk)) next
      # per-participant scores, kept for the paired tests
      praw[[length(praw) + 1L]] <- tibble::tibble(
        participant_id = dk$participant_id, from_event = dk$from_event,
        stratum = dk$from_event, pred = dk$score, y = as.integer(dk[[yc]]),
        model = ent$model, label = ent$label, k = k,
        key = paste(ent$model, ent$label, sep = "_"))
      per <- dk |>
        dplyr::group_by(stratum = from_event) |>
        dplyr::group_modify(~ tibble::as_tibble_row(.auc_ci(.x[[yc]], .x$score))) |>
        dplyr::ungroup()
      pooled <- tibble::as_tibble_row(.auc_ci(dk[[yc]], dk$score)) |>
        dplyr::mutate(stratum = NA_integer_)
      acc[[length(acc) + 1L]] <- dplyr::bind_rows(per, pooled) |>
        dplyr::mutate(tag = tg, model = ent$model, label = ent$label, k = k, split = split)
    }
    rm(cell); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }
  if (!length(acc)) return(NULL)
  out <- dplyr::bind_rows(acc) |> dplyr::filter(!is.na(value)) |>
    dplyr::mutate(stratum_label = ifelse(is.na(stratum), "Any event",
                                         paste0("From event ", stratum)))
  # per-participant scores attached as an attribute
  if (length(praw)) attr(out, "preds") <- dplyr::bind_rows(praw)
  utils::write.csv(out, file.path(cfg$OUT_DIR, "recurrent_on_binary.csv"), row.names = FALSE)
  vlog("recurrent_on_binary (", split, " split): ", nrow(out), " rows across ",
       dplyr::n_distinct(out$k), " endpoint(s)", level = "ok")
  out
}

## ---- primary endpoint 2: recurrent-event burden -----------------------------
# C-index ranking within the counting-process models only.
category_comparison_recurrent <- function(holdout, cohort = "UKB (MA PRS)",
                                          labels = c("all_portable", "all_portable_prs",
                                                     "eau_components")) {
  d <- holdout |>
    dplyr::filter(metric == "Cindex_5y", test_cohort == cohort,
                  label %in% labels, !is.na(value)) |>
    dplyr::transmute(model, label, value, ci_lo, ci_hi, n = n_test_pids) |>
    dplyr::arrange(dplyr::desc(value))
  if (!nrow(d)) return(NULL)
  utils::write.csv(d, file.path(cfg$OUT_DIR, "category_comparison_recurrent.csv"),
                   row.names = FALSE)
  d
}

## ---- the deployability verdict ----------------------------------------------
# Per-participant scores for one (category, stratum, model) cell, built as in
# category_comparison_binary(), including the transported any-event case at k > 1.
.verdict_scores <- function(row, preds, recurrent, k, cohort) {
  if (is.na(row$category) || is.na(row$model)) return(NULL)

  if (row$category == "recurrent") {
    rp <- attr(recurrent, "preds")
    if (is.null(rp)) return(NULL)
    z <- rp[rp$model == row$model & rp$label == row$label &
            rp$k == k & !is.na(rp$stratum) & rp$stratum == row$stratum, , drop = FALSE]
    if (!nrow(z)) return(NULL)
    return(data.frame(participant_id = as.character(z$participant_id),
                      pred = as.numeric(z$pred), y = as.integer(z$y)))
  }

  # the any-event model at k > 1 is TRANSPORTED: k = 1 scores, actual_k{k} labels
  transported <- identical(row$category, "any_event") && k > 1L
  oc <- if (row$category == "per_event") sprintf("from_event%d_rec_def%d", row$stratum, k)
        else sprintf("from_eventAny_rec_def%d", if (transported) 1L else k)
  z <- preds[preds$kind == "binary" & preds$cohort == cohort &
             preds$model == row$model & preds$label == row$label &
             preds$outcome == oc & is.finite(preds$pred), , drop = FALSE]
  if (row$category == "any_event") {
    if (!"from_event" %in% names(z)) return(NULL)
    z <- z[!is.na(z$from_event) & as.integer(z$from_event) == row$stratum, , drop = FALSE]
  }
  if (!nrow(z)) return(NULL)

  y <- z$y
  if (transported) {
    g <- tryCatch(.grid_outcomes(), error = function(e) NULL)
    yc <- paste0("actual_k", k)
    if (is.null(g) || !yc %in% names(g)) return(NULL)
    gg <- data.frame(participant_id = as.character(g$participant_id),
                     from_event     = as.integer(g$from_event),
                     y_alt          = suppressWarnings(as.integer(g[[yc]])))
    z <- merge(data.frame(participant_id = as.character(z$participant_id),
                          from_event = as.integer(z$from_event), pred = z$pred),
               gg, by = c("participant_id", "from_event"))
    z <- z[!is.na(z$y_alt), , drop = FALSE]
    if (!nrow(z)) return(NULL)
    y <- z$y_alt
  }
  data.frame(participant_id = as.character(z$participant_id),
             pred = as.numeric(z$pred), y = as.integer(y))
}

# Per stratum: gap between the best per-event model and the best single (any-event or
# recurrent-event) model. With `preds`/`recurrent` supplied the gap is tested by paired DeLong on
# the participants both models scored; `ci_overlap` is descriptive only.
category_verdict <- function(cc, preds = NULL, recurrent = NULL,
                             k = 1L, cohort = "UKB (MA PRS)") {
  if (is.null(cc) || !nrow(cc)) return(NULL)
  best <- cc |>
    dplyr::filter(category != "eau") |>   # a benchmark, not a candidate model
    dplyr::mutate(single = category %in% c("any_event", "recurrent")) |>
    dplyr::filter(!is.na(stratum)) |>
    dplyr::group_by(stratum, single) |>
    dplyr::slice_max(value, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()
  w <- best |>
    dplyr::select(stratum, single, model, label, category, value, lo, hi, n) |>
    tidyr::pivot_wider(names_from = single, values_from = c(model, label, category,
                                                            value, lo, hi, n),
                       names_prefix = "single_")
  nm <- names(w)
  names(w) <- sub("_single_FALSE$", "_per_event", nm) |> sub("_single_TRUE$", "_single", x = _)
  if (all(c("value_per_event", "value_single") %in% names(w)))
    w <- w |>
      dplyr::mutate(gap = value_per_event - value_single,
                    ci_overlap = !(lo_per_event > hi_single | lo_single > hi_per_event))

  # Paired DeLong on the participants both models scored.
  if (!is.null(preds) && nrow(w)) {
    suppressMessages(library(pROC))
    tests <- do.call(rbind, lapply(seq_len(nrow(w)), function(i) {
      r <- w[i, ]
      a <- .verdict_scores(data.frame(category = r$category_per_event, model = r$model_per_event,
                                      label = r$label_per_event, stratum = r$stratum),
                           preds, recurrent, k, cohort)
      b <- .verdict_scores(data.frame(category = r$category_single, model = r$model_single,
                                      label = r$label_single, stratum = r$stratum),
                           preds, recurrent, k, cohort)
      if (is.null(a) || is.null(b)) return(data.frame(delong_p = NA_real_, n_paired = NA_integer_))
      m <- merge(a, b, by = "participant_id", suffixes = c("_pe", "_sg"))
      m <- m[is.finite(m$pred_pe) & is.finite(m$pred_sg) & !is.na(m$y_pe), , drop = FALSE]
      if (nrow(m) < 50L || length(unique(m$y_pe)) < 2L)
        return(data.frame(delong_p = NA_real_, n_paired = nrow(m)))
      r1 <- tryCatch(pROC::roc(m$y_pe, m$pred_pe, quiet = TRUE, direction = "<"), error = function(e) NULL)
      r2 <- tryCatch(pROC::roc(m$y_pe, m$pred_sg, quiet = TRUE, direction = "<"), error = function(e) NULL)
      if (is.null(r1) || is.null(r2)) return(data.frame(delong_p = NA_real_, n_paired = nrow(m)))
      tt <- tryCatch(pROC::roc.test(r1, r2, method = "delong", paired = TRUE), error = function(e) NULL)
      data.frame(delong_p = if (is.null(tt)) NA_real_ else tt$p.value, n_paired = nrow(m))
    }))
    w <- dplyr::bind_cols(w, tests)
    vlog("category verdict: paired DeLong on ", sum(!is.na(w$delong_p)), " of ",
         nrow(w), " strata; ", sum(w$delong_p < 0.05, na.rm = TRUE),
         " show a significant per-event advantage", level = "ok")
  }
  utils::write.csv(w, file.path(cfg$OUT_DIR, "category_verdict.csv"), row.names = FALSE)
  w
}

## ---- figure -----------------------------------------------------------------
# `recurrent_models` restricts the recurrent-event facet (the main figure shows
# the three pre-specified models; the exploratory ones go to the supplement).
category_comparison_plot <- function(cc, recurrent_models = NULL,
                                     file = "category_comparison.pdf") {
  if (is.null(cc) || !nrow(cc)) return(invisible(NULL))
  if (!is.null(recurrent_models))
    cc <- cc[cc$category != "recurrent" | cc$model %in% recurrent_models, , drop = FALSE]
  xlab <- if ("method" %in% names(cc) && any(grepl("cumulative/dynamic", cc$method)))
            .CD_XLAB else "AUC for >=1 subsequent event within 5 years (95% CI)"
  suppressMessages(library(ggplot2))
  d <- cc |>
    dplyr::mutate(stratum_label = factor(sub("^All transitions$", "Any event", stratum_label),
                    levels = c(paste0("From event ", 1:4), "Any event")),
                  category_label = factor(category_label,
                    levels = c(unname(.CAT_LABELS),
                               paste0(.CAT_LABELS[["any_event"]],
                                      " - applied, not trained"))),
                  row = paste0(pretty_series(model, label)))
  p <- ggplot(d, aes(value, reorder(row, value), colour = category_label)) +
    { if (exists(".discrimination_zones")) .discrimination_zones() else NULL } +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22) +
    geom_point(size = 2.4) +
    facet_grid(category_label ~ stratum_label, scales = "free_y", space = "free_y") +
    # three fixed breaks keep the narrow facets readable
    scale_x_continuous(breaks = c(0.5, 0.6, 0.7), labels = c("0.5", "0.6", "0.7")) +
    scale_colour_manual(values = c(
      # one colour per entry of .CAT_LABELS
      stats::setNames(c("#1f78b4", "#d95f02", "#006d2c", "#666666"),
                      unname(.CAT_LABELS)),
      stats::setNames("#fdae61", paste0(.CAT_LABELS[["any_event"]],
                                        " - applied, not trained"))),
      drop = FALSE, na.value = "grey60") +
    labs(x = xlab, y = NULL,
         colour = NULL, caption = .ALL_TRANSITIONS_NOTE,
         title = "Which modelling category should be deployed?",
         subtitle = paste0("All categories scored on the SAME endpoint within the SAME ",
                           "starting-event strata.\nA pooled or recurrent-event model that ",
                           "matches the per-event models everywhere replaces four ",
                           "artefacts with one.")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top", strip.text.y = element_text(angle = 0, size = 8),
          plot.title = element_text(face = "bold"),
          plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey30"))
  ggplot2::ggsave(file.path(cfg$OUT_DIR, file), p, width = 12, height = 7.4)
  p
}

## ---- statistical comparison against EAU, by category and stratum ----------
# One paired DeLong per (category, stratum, model) against the EAU definition the figure uses
# (composite within a stratum, "EAU + >=2 events" pooled), on participants with both scores.
category_eau_tests <- function(preds, cohort = "UKB (MA PRS)",
                               labels = c("all_portable", "all_portable_prs", "clinical"),
                               k = 1L, recurrent = NULL, p_adjust = "holm") {
  suppressMessages(library(pROC))
  g <- tryCatch(.grid_outcomes(), error = function(e) NULL)
  if (is.null(g) || !all(c("participant_id", "from_event", "eau_high") %in% names(g))) {
    vlog("category EAU tests: eau_high unavailable", level = "warn"); return(NULL)
  }
  eau <- g |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     from_event = as.integer(from_event),
                     eau_high = suppressWarnings(as.integer(eau_high)))

  p <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels, is.finite(pred), !is.na(y)) |>
    dplyr::mutate(participant_id = as.character(participant_id))

  # (category, stratum, model) rows drawn from the same places the figure uses
  src <- list()
  pe <- p |> dplyr::filter(kind == "binary",
                           grepl(sprintf("^from_event[0-9]+_rec_def%d$", k), outcome))
  if (nrow(pe)) src[["per_event"]] <- pe |>
    dplyr::mutate(stratum = as.integer(sub("^from_event([0-9]+)_.*", "\\1", outcome)))
  ae <- p |> dplyr::filter(kind == "binary",
                           grepl(sprintf("^from_eventAny_rec_def%d$", k), outcome))
  if (nrow(ae) && "from_event" %in% names(ae))
    src[["any_event"]] <- ae |> dplyr::mutate(stratum = as.integer(from_event))
  # per-participant recurrent-event scores come from attr(recurrent, "preds")
  rp <- if (!is.null(recurrent)) attr(recurrent, "preds") else NULL
  if (is.null(rp) && !is.null(recurrent) && all(c("pred", "y") %in% names(recurrent)))
    rp <- recurrent
  if (!is.null(rp) && nrow(rp)) {
    rp <- rp |> dplyr::mutate(participant_id = as.character(participant_id))
    if ("k" %in% names(rp)) rp <- rp |> dplyr::filter(k == !!k)
    if (nrow(rp)) src[["recurrent"]] <- rp
  } else if (!is.null(recurrent)) {
    vlog("category EAU tests: recurrent-event scores carry no per-participant ",
         "predictions -- that category is absent from the test table", level = "warn")
  }

  one <- function(d, cat, stratum) {
    d <- dplyr::inner_join(d, eau, by = c("participant_id", "from_event"))
    # pooled stratum uses the recurrent-disease form, matching the figure
    d$eau <- if (is.na(stratum)) pmax(d$eau_high, as.integer(d$from_event >= 2L), na.rm = TRUE)
             else d$eau_high
    d <- d[is.finite(d$pred) & !is.na(d$y) & !is.na(d$eau), , drop = FALSE]
    if (nrow(d) < 50L || length(unique(d$y)) < 2L || length(unique(d$eau)) < 2L) return(NULL)
    r1 <- tryCatch(pROC::roc(d$y, d$pred, quiet = TRUE, direction = "<"), error = function(e) NULL)
    r2 <- tryCatch(pROC::roc(d$y, d$eau,  quiet = TRUE, direction = "<"), error = function(e) NULL)
    if (is.null(r1) || is.null(r2)) return(NULL)
    tt <- tryCatch(pROC::roc.test(r1, r2, method = "delong", paired = TRUE),
                   error = function(e) NULL)
    if (is.null(tt)) return(NULL)
    tibble::tibble(category = cat, stratum = stratum,
                   model = d$model[1], label = d$label[1],
                   auc_model = as.numeric(pROC::auc(r1)), auc_eau = as.numeric(pROC::auc(r2)),
                   delta = as.numeric(pROC::auc(r1)) - as.numeric(pROC::auc(r2)),
                   p = tt$p.value, n = nrow(d), ev = sum(d$y == 1L))
  }

  rows <- list()
  for (cat in names(src)) {
    d <- src[[cat]]
    if (!"from_event" %in% names(d)) next
    for (s in sort(unique(d$stratum))) {
      z <- d[d$stratum == s, , drop = FALSE]
      for (key in unique(z$key %||% paste(z$model, z$label)))
        rows[[length(rows) + 1L]] <-
          one(z[(z$key %||% paste(z$model, z$label)) == key, , drop = FALSE], cat, s)
    }
    # pooled across transitions
    for (key in unique(d$key %||% paste(d$model, d$label)))
      rows[[length(rows) + 1L]] <-
        one(d[(d$key %||% paste(d$model, d$label)) == key, , drop = FALSE], cat, NA_integer_)
  }
  out <- dplyr::bind_rows(rows)
  if (!nrow(out)) return(NULL)
  out <- out |>
    dplyr::group_by(category) |>
    dplyr::mutate(p_adj = stats::p.adjust(p, method = p_adjust)) |>
    dplyr::ungroup() |>
    dplyr::mutate(stratum_label = ifelse(is.na(stratum), "Any event",
                                         paste("From event", stratum)),
                  category_label = unname(.CAT_LABELS[category])) |>
    dplyr::arrange(category, stratum, dplyr::desc(auc_model))
  utils::write.csv(out, file.path(cfg$OUT_DIR, "category_eau_tests.csv"), row.names = FALSE)
  vlog("category EAU tests: ", nrow(out), " paired comparison(s); ",
       sum(out$p_adj < 0.05, na.rm = TRUE), " significant after ", p_adjust, level = "ok")
  out
}
