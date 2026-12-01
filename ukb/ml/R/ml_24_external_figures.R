## ml_24_external_figures.R: self-contained estimators and figures shared by both cohorts
## (per-event forests with inset tests, category comparison, MCF/KM curves by risk group).
## Needs only pROC, survival, ggplot2 and a long prediction frame; copied into models_slim/
## and sourced by 07_ml_external_validation, and by the UK Biobank runners.
##
## Input: one row per (cell, participant, outcome) with key, model, label, outcome,
## participant_id, pred, y, plus any comparator columns (eau_binary, eau_count, PRS_cont).
## Every comparator is scored on the same rows as the model, so tests are paired.

# defined here because ml_00_utils.R is not available in All of Us
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

.ext_roc <- function(y, x) {
  ok <- is.finite(x) & !is.na(y)
  if (sum(ok) < 30L || length(unique(y[ok])) < 2L || length(unique(x[ok])) < 2L) return(NULL)
  tryCatch(pROC::roc(y[ok], x[ok], quiet = TRUE, direction = "<"), error = function(e) NULL)
}

.ext_delong <- function(r1, r2, lab1, lab2) {
  if (is.null(r1) || is.null(r2)) return(NULL)
  tt <- tryCatch(pROC::roc.test(r1, r2, method = "delong", paired = TRUE),
                 error = function(e) NULL)
  if (is.null(tt)) return(NULL)
  data.frame(comparison = paste(lab1, "vs", lab2),
             auc1 = as.numeric(pROC::auc(r1)), auc2 = as.numeric(pROC::auc(r2)),
             delta = as.numeric(pROC::auc(r1)) - as.numeric(pROC::auc(r2)),
             p = tt$p.value, stringsAsFactors = FALSE)
}

## ---- cumulative/dynamic (time-dependent) AUC: the primary estimand ----
## Uno's IPCW AUC keeps participants censored before the horizon and re-weights:
##   cases    T <= horizon & event   weight 1/G(T-)
##   controls T >  horizon           weight 1/G(horizon)  (constant, cancels)
## with G the Kaplan-Meier of the censoring distribution. DeLong is not defined for
## this estimand, so paired tests use a participant bootstrap on the difference.
## The complete-case AUC with DeLong is the sensitivity analysis.

.ext_auc_cd <- function(time, status, marker, horizon) {
  ok <- is.finite(time) & is.finite(marker) & !is.na(status)
  time <- time[ok]; status <- status[ok]; marker <- marker[ok]
  if (!length(time)) return(NA_real_)
  cfit <- survival::survfit(survival::Surv(time, 1 - status) ~ 1)
  Gf   <- stats::stepfun(cfit$time, c(1, cfit$surv))    # right-continuous
  ca <- which(time <= horizon & status == 1)
  co <- which(time >  horizon)
  if (length(ca) < 10L || length(co) < 10L) return(NA_real_)
  w  <- 1 / pmax(Gf(pmax(time[ca] - 1e-8, 0)), 1e-8)    # G(T-)
  mi <- marker[ca]; sj <- sort(marker[co])
  n_lt  <- findInterval(mi, sj, left.open = TRUE)       # controls strictly below
  n_leq <- findInterval(mi, sj)                         # controls at or below
  sum(w * (n_lt + 0.5 * (n_leq - n_lt))) / (sum(w) * length(sj))
}

# Participant-level bootstrap: repeated transitions from one person move together.
.ext_boot_idx <- function(pid) {
  idx <- split(seq_along(pid), pid)
  list(idx = idx, ids = names(idx))
}

.ext_auc_cd_ci <- function(df, marker_col, horizon, B = 400L, seed = 1L) {
  est <- .ext_auc_cd(df$time, df$status, df[[marker_col]], horizon)
  if (!is.finite(est)) return(c(value = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_))
  bi <- .ext_boot_idx(as.character(df$participant_id))
  set.seed(seed)
  bs <- vapply(seq_len(B), function(b) {
    r <- unlist(bi$idx[sample(bi$ids, length(bi$ids), replace = TRUE)], use.names = FALSE)
    .ext_auc_cd(df$time[r], df$status[r], df[[marker_col]][r], horizon)
  }, numeric(1))
  bs <- bs[is.finite(bs)]
  if (length(bs) < 50L) return(c(value = est, ci_lo = NA_real_, ci_hi = NA_real_))
  q <- unname(stats::quantile(bs, c(0.025, 0.975)))
  c(value = est, ci_lo = q[1], ci_hi = q[2])
}

# Paired bootstrap on the difference: both markers are recomputed on the same resample.
.ext_cd_paired <- function(df, col1, col2, lab1, lab2, horizon, B = 400L, seed = 1L) {
  ok <- is.finite(df[[col1]]) & is.finite(df[[col2]]) &
        is.finite(df$time) & !is.na(df$status)
  g <- df[ok, , drop = FALSE]
  if (nrow(g) < 50L) return(NULL)
  a1 <- .ext_auc_cd(g$time, g$status, g[[col1]], horizon)
  a2 <- .ext_auc_cd(g$time, g$status, g[[col2]], horizon)
  if (!is.finite(a1) || !is.finite(a2)) return(NULL)
  bi <- .ext_boot_idx(as.character(g$participant_id))
  set.seed(seed)
  dd <- vapply(seq_len(B), function(b) {
    r <- unlist(bi$idx[sample(bi$ids, length(bi$ids), replace = TRUE)], use.names = FALSE)
    .ext_auc_cd(g$time[r], g$status[r], g[[col1]][r], horizon) -
      .ext_auc_cd(g$time[r], g$status[r], g[[col2]][r], horizon)
  }, numeric(1))
  dd <- dd[is.finite(dd)]
  if (length(dd) < 50L) return(NULL)
  # two-sided bootstrap p: twice the smaller tail mass, floored at 1/B so it is
  # never reported as exactly zero on a finite number of replicates
  p <- 2 * min(mean(dd <= 0), mean(dd >= 0))
  data.frame(comparison = paste(lab1, "vs", lab2),
             auc1 = a1, auc2 = a2, delta = a1 - a2,
             p = max(min(p, 1), 1 / length(dd)), stringsAsFactors = FALSE)
}

# Attach (time, status) to a scoring frame. Joins on (participant_id,
# from_event) when the surv frame is per-stratum, else on participant alone.
.ext_attach_surv <- function(g, surv) {
  if (is.null(surv)) stop("method = 'cd' needs a `surv` frame (participant_id, time, status)")
  g$participant_id <- as.character(g$participant_id)
  surv$participant_id <- as.character(surv$participant_id)
  by <- if (all(c("from_event") %in% names(g)) && "from_event" %in% names(surv) &&
            any(!is.na(g$from_event))) c("participant_id", "from_event") else "participant_id"
  keep <- c(by, "time", "status")
  merge(g[, setdiff(names(g), c("time", "status")), drop = FALSE],
        unique(surv[, keep, drop = FALSE]), by = by, all.x = TRUE, sort = FALSE)
}

# Paired comparisons for every cell: model vs each comparator, and the
# comparator-vs-comparator contrasts (which do not involve the model).
external_delong_table <- function(d, p_adjust = "holm", method = c("complete", "cd"),
                                  surv = NULL, horizon = 5, B = 400L) {
  method <- match.arg(method)
  stopifnot(all(c("model", "label", "outcome", "pred", "y") %in% names(d)))
  if (method == "cd") d <- .ext_attach_surv(d, surv)
  comps <- intersect(c("eau_binary", "eau_count", "PRS_cont"), names(d))
  nm <- c(eau_binary = "EAU binary", eau_count = "EAU count", PRS_cont = "PRS")
  out <- do.call(rbind, lapply(split(d, list(d$model, d$label, d$outcome), drop = TRUE), function(g) {
    keep <- is.finite(g$pred)
    # complete-case needs y; cumulative/dynamic needs (time, status) and keeps
    # the censored participants that y would have dropped
    keep <- keep & if (method == "cd") (is.finite(g$time) & !is.na(g$status)) else !is.na(g$y)
    for (cn in comps) keep <- keep & !is.na(g[[cn]])
    g <- g[keep, , drop = FALSE]
    if (nrow(g) < 50L) return(NULL)
    if (method == "complete" && length(unique(g$y)) < 2L) return(NULL)
    rows <- list()
    if (method == "cd") {
      for (cn in comps)
        rows[[length(rows)+1L]] <- .ext_cd_paired(g, "pred", cn, "model", nm[[cn]], horizon, B)
      if (all(c("eau_count","eau_binary") %in% comps))
        rows[[length(rows)+1L]] <- .ext_cd_paired(g, "eau_count", "eau_binary",
                                                  "EAU count", "EAU binary", horizon, B)
      if (all(c("PRS_cont","eau_binary") %in% comps))
        rows[[length(rows)+1L]] <- .ext_cd_paired(g, "PRS_cont", "eau_binary",
                                                  "PRS", "EAU binary", horizon, B)
    } else {
      r_mod <- .ext_roc(g$y, g$pred)
      rc <- setNames(lapply(comps, function(cn) .ext_roc(g$y, g[[cn]])), comps)
      for (cn in comps) rows[[length(rows)+1L]] <- .ext_delong(r_mod, rc[[cn]], "model", nm[[cn]])
      if (all(c("eau_count","eau_binary") %in% comps))
        rows[[length(rows)+1L]] <- .ext_delong(rc$eau_count, rc$eau_binary, "EAU count", "EAU binary")
      if (all(c("PRS_cont","eau_binary") %in% comps))
        rows[[length(rows)+1L]] <- .ext_delong(rc$PRS_cont, rc$eau_binary, "PRS", "EAU binary")
    }
    r <- do.call(rbind, rows); if (is.null(r)) return(NULL)
    cbind(model = g$model[1], label = g$label[1], outcome = g$outcome[1],
          r, n = nrow(g), n_events = sum(g$y == 1L), stringsAsFactors = FALSE)
  }))
  if (is.null(out)) return(NULL)
  out <- do.call(rbind, lapply(split(out, out$comparison), function(z) {
    z$p_adj <- stats::p.adjust(z$p, method = p_adjust); z }))
  rownames(out) <- NULL
  out
}

## ---- presentation: mirrors binary_forest()/.inset_pvals_event() in ml_11 ----

.EXT_EV_LEVELS <- c("1st event", "2nd event", "3rd event", "4th event", "Any event")

.ext_event_of <- function(outcome) {
  fe <- sub("^from_event(.*)_rec_def.*$", "\\1", outcome)
  ifelse(fe == "Any", "Any event",
         paste0(c("1st", "2nd", "3rd", "4th")[suppressWarnings(as.integer(fe))], " event"))
}

# Inset text block (pre-formatted, monospaced) with one row per model against EAU.
external_inset_event <- function(ec, ev_levels, col1 = 11L, col2 = 7L,
                                 rec_def = 1L, fig_labels = NULL) {
  if (is.null(ec) || !nrow(ec)) return(NULL)
  e <- as.data.frame(ec)
  e <- e[grepl(sprintf("_rec_def%d$", rec_def), e$outcome) &
         e$comparison == "model vs EAU binary", , drop = FALSE]
  if (!nrow(e)) return(NULL)
  if (!is.null(fig_labels)) {
    el <- e[e$label %in% fig_labels, , drop = FALSE]
    if (nrow(el)) e <- el
  }
  e$starting_event <- .ext_event_of(e$outcome)
  # compact model name with a "+PRS" suffix for the PRS feature set
  e$short <- paste0(e$model, ifelse(grepl("_prs$", e$label), "+PRS", ""))
  fmt <- function(p) ifelse(is.na(p), "--",
                     ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
  rowf <- function(a, b) sprintf(paste0("%-", col1, "s %", col2, "s"), a, b)
  do.call(rbind, lapply(intersect(ev_levels, unique(e$starting_event)), function(ev) {
    z <- e[e$starting_event == ev, , drop = FALSE]
    z <- z[order(-z$auc1), , drop = FALSE]          # strongest model first
    lines <- c(rowf("vs EAU", "p"), strrep("-", col1 + col2 + 1))
    lines <- c(lines, vapply(seq_len(nrow(z)),
                             function(i) rowf(z$short[i], fmt(z$p[i])), character(1)))
    data.frame(starting_event = ev, p_label = paste(lines, collapse = "\n"),
               stringsAsFactors = FALSE)
  }))
}

# AUC rows for the forest: the models and the comparators, the comparators scored
# on exactly the participants that cell's model was scored on.
external_auc_rows <- function(d, rec_def = 1L, method = c("complete", "cd"),
                              surv = NULL, horizon = 5, B = 400L) {
  method <- match.arg(method)
  stopifnot(all(c("model", "label", "outcome", "participant_id", "pred", "y") %in% names(d)))
  if (method == "cd") d <- .ext_attach_surv(d, surv)
  d <- d[grepl(sprintf("^from_event([0-9]+|Any)_rec_def%d$", rec_def), d$outcome), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  comps <- intersect(c("eau_binary", "eau_count", "PRS_cont"), names(d))
  nm <- c(eau_binary = "EAU high risk", eau_count = "EAU component count",
          PRS_cont = "PRS: continuous")
  grp <- c(eau_binary = "EAU-based", eau_count = "EAU-based",
           PRS_cont = "PRS dichotomisation")
  nlab <- function(n) sprintf(" | n=%s", format(n, big.mark = ","))
  # same return shape for both estimands
  ciauc <- function(y, x) {
    r <- .ext_roc(y, x); if (is.null(r)) return(NULL)
    ci <- suppressWarnings(as.numeric(pROC::ci.auc(r)))
    data.frame(value = ci[2], ci_lo = ci[1], ci_hi = ci[3])
  }
  cdauc <- function(g, col) {
    v <- .ext_auc_cd_ci(g, col, horizon, B = B)
    if (!is.finite(v[["value"]])) return(NULL)
    data.frame(value = v[["value"]], ci_lo = v[["ci_lo"]], ci_hi = v[["ci_hi"]])
  }
  # complete-case requires y; cumulative/dynamic requires (time, status) and ignores y
  .usable <- function(g, col) {
    if (method == "cd")
      g[is.finite(g[[col]]) & is.finite(g$time) & !is.na(g$status), , drop = FALSE]
    else
      g[is.finite(g[[col]]) & !is.na(g$y), , drop = FALSE]
  }
  rows <- list()
  for (oc in unique(d$outcome)) {
    z <- d[d$outcome == oc, , drop = FALSE]
    ev <- .ext_event_of(oc)
    for (ky in unique(paste(z$model, z$label, sep = "\r"))) {
      mm <- strsplit(ky, "\r", fixed = TRUE)[[1]]
      g <- z[z$model == mm[1] & z$label == mm[2], , drop = FALSE]
      g <- .usable(g, "pred")
      a <- if (method == "cd") cdauc(g, "pred") else ciauc(g$y, g$pred)
      if (is.null(a)) next
      rows[[length(rows) + 1L]] <- cbind(
        data.frame(starting_event = ev, source_group = "ML model",
                   lab = paste0(mm[1], " (", mm[2], ")", nlab(nrow(g))),
                   stringsAsFactors = FALSE), a)
    }
    # comparators on the model's rows, de-duplicated on (participant, from_event)
    # because the any-event model has one row per transition
    z2 <- .usable(z, "pred")
    kk <- if ("from_event" %in% names(z2))
            paste(z2$participant_id, z2$from_event) else as.character(z2$participant_id)
    zz <- z2[!duplicated(kk), , drop = FALSE]
    for (cn in comps) {
      w <- .usable(zz, cn)
      a <- if (method == "cd") cdauc(w, cn) else ciauc(w$y, w[[cn]])
      if (is.null(a)) next
      rows[[length(rows) + 1L]] <- cbind(
        data.frame(starting_event = ev, source_group = unname(grp[[cn]]),
                   lab = paste0(nm[[cn]], nlab(nrow(w))), stringsAsFactors = FALSE), a)
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out$method <- if (method == "cd")
    sprintf("cumulative/dynamic AUC at %g y (IPCW, censoring-aware)", horizon)
  else
    "complete-case AUC (excludes censored < horizon)"
  out
}

# The forest itself. `event` (e.g. "2nd event") renders a SINGLE starting-event
# panel; `scope` renders the per-event set or the pooled any-event analysis.
external_forest <- function(auc_df, ec = NULL, scope = c("all", "per_event", "any_event"),
                            event = NULL, rec_def = 1L,
                            fig_labels = c("all_portable", "all_portable_prs"),
                            cohort_note = "All of Us") {
  suppressMessages(library(ggplot2))
  scope <- match.arg(scope)
  if (is.null(auc_df) || !nrow(auc_df)) return(invisible(NULL))
  fd <- as.data.frame(auc_df)
  stopifnot(all(c("starting_event", "source_group", "lab", "value", "ci_lo", "ci_hi") %in% names(fd)))
  ev_keep <- switch(scope, per_event = .EXT_EV_LEVELS[1:4],
                    any_event = "Any event", all = .EXT_EV_LEVELS)
  if (!is.null(event)) ev_keep <- event
  fd <- fd[fd$starting_event %in% ev_keep, , drop = FALSE]
  if (!nrow(fd)) return(invisible(NULL))
  fd$starting_event <- factor(fd$starting_event,
                              levels = intersect(.EXT_EV_LEVELS, fd$starting_event))

  ttl <- if (!is.null(event)) sprintf("Per-event analysis - %s", event)
         else switch(scope,
           per_event = "Per-event analysis",
           any_event = "Any-event analysis",
           all       = "Per-event and any-event analysis")
  if (nzchar(cohort_note %||% "")) ttl <- paste0(ttl, " - ", cohort_note)

  ins <- external_inset_event(ec, levels(fd$starting_event),
                              rec_def = rec_def, fig_labels = fig_labels)
  # anchor the inset on the middle row (by AUC) of each panel
  if (!is.null(ins) && nrow(ins)) {
    mid <- do.call(rbind, lapply(split(fd, fd$starting_event, drop = TRUE), function(z) {
      z <- z[order(z$value), , drop = FALSE]
      data.frame(starting_event = as.character(z$starting_event[1]),
                 y_mid = z$lab[ceiling(nrow(z) / 2)], stringsAsFactors = FALSE)
    }))
    ins <- merge(ins, mid, by = "starting_event", all.x = TRUE)
    ins <- ins[!is.na(ins$y_mid), , drop = FALSE]
    ins$starting_event <- factor(ins$starting_event, levels = levels(fd$starting_event))
  }

  ggplot(fd, aes(value, stats::reorder(lab, value), colour = source_group,
                 shape = source_group)) +
    annotate("rect", xmin = -Inf, xmax = 0.5, ymin = -Inf, ymax = Inf,
             fill = "#F4A3A3", alpha = 0.18) +
    annotate("rect", xmin = 0.5, xmax = 0.7, ymin = -Inf, ymax = Inf,
             fill = "#FDD9A0", alpha = 0.18) +
    annotate("rect", xmin = 0.7, xmax = Inf, ymin = -Inf, ymax = Inf,
             fill = "#A6D96A", alpha = 0.18) +
    geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey40") +
    geom_vline(xintercept = 0.7, linetype = "dotdash", colour = "darkgreen") +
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

# Per-event forest wrapper around external_forest().
external_per_event_forest <- function(auc_df, ec, title = NULL) {
  external_forest(auc_df, ec, scope = "per_event", cohort_note = "All of Us")
}

## ---- category comparison ("one model or four?"), standalone version of ml_16 ----
## Externally every model scores the whole cohort, so per-event, any-event and
## recurrent-event models are compared on the same participants.
## Input `d`: one row per (cell, participant, stratum) with participant_id, model,
## label, outcome, from_event, pred, y and, for the benchmark rows and tests, eau_binary.

.EXT_CAT_LABELS <- c(per_event  = "Per-event (one model per starting event)",
                     any_event  = "Any-event (single pooled model)",
                     recurrent  = "Recurrent-event (single counting-process model)",
                     eau        = "EAU")

# named vector, as ml_16's .auc_ci
.ext_auc_ci <- function(y, p) {
  ok <- is.finite(p) & !is.na(y)
  if (sum(ok) < 30L || length(unique(y[ok])) < 2L)
    return(c(value = NA_real_, lo = NA_real_, hi = NA_real_,
             n = sum(ok), ev = sum(y[ok] == 1L, na.rm = TRUE)))
  r  <- pROC::roc(y[ok], p[ok], quiet = TRUE, direction = "<")
  ci <- tryCatch(as.numeric(pROC::ci.auc(r, method = "delong")),
                 error = function(e) c(NA, as.numeric(r$auc), NA))
  c(value = as.numeric(r$auc), lo = ci[1], hi = ci[3],
    n = sum(ok), ev = sum(y[ok] == 1L, na.rm = TRUE))
}

.ext_cat_row <- function(y, p, category, stratum, model, label, transported = FALSE) {
  a <- .ext_auc_ci(y, p)
  if (!is.finite(a[["value"]])) return(NULL)
  data.frame(category = category, stratum = stratum, model = model, label = label,
             value = unname(a[["value"]]), lo = unname(a[["lo"]]), hi = unname(a[["hi"]]),
             n = unname(a[["n"]]), ev = unname(a[["ev"]]), transported = transported,
             stringsAsFactors = FALSE)
}

# Cumulative/dynamic counterpart of .ext_cat_row with the same columns; `ev` counts
# events by the horizon.
.ext_cat_row_cd <- function(g, marker, category, stratum, model, label,
                            horizon, B, transported = FALSE) {
  g <- g[is.finite(g[[marker]]) & is.finite(g$time) & !is.na(g$status), , drop = FALSE]
  if (nrow(g) < 30L) return(NULL)
  v <- .ext_auc_cd_ci(g, marker, horizon, B = B)
  if (!is.finite(v[["value"]])) return(NULL)
  data.frame(category = category, stratum = stratum, model = model, label = label,
             value = v[["value"]], lo = v[["ci_lo"]], hi = v[["ci_hi"]],
             n = nrow(g), ev = sum(g$status == 1L & g$time <= horizon),
             transported = transported, stringsAsFactors = FALSE)
}

# Display names, copied from ml_00_utils.R because ml_00 is not available in All of Us.
.EXT_MODEL_LABELS <- c(
  glm = "Logistic regression", rf = "Random forest", xgb = "XGBoost",
  rsf = "Random survival forest", xgb_ag = "XGBoost (Cox)",
  pwp_gt = "PWP gap-time", pwp_tt = "PWP total-time",
  cpiu_xgb = "CPIU XGBoost", cpiu_rf = "CPIU random forest",
  deephit = "DeepHit", deepsurv = "DeepSurv",
  lasso = "LASSO-selected", boruta = "Boruta-selected")
.EXT_FEATURESET_LABELS <- c(
  all_portable = "All features (no PRS)", all_portable_prs = "All features + PRS",
  all_no_prs = "All features (no PRS)", all_with_prs = "All features + PRS",
  clinical = "Clinical only", eau_components = "EAU component count")
.ext_pretty_series <- function(model, label) {
  mm <- unname(.EXT_MODEL_LABELS[as.character(model)]); mm[is.na(mm)] <- as.character(model)[is.na(mm)]
  ll <- unname(.EXT_FEATURESET_LABELS[as.character(label)]); ll[is.na(ll)] <- as.character(label)[is.na(ll)]
  ifelse(is.na(label) | !nzchar(as.character(label)) | mm == ll, mm, paste0(mm, " - ", ll))
}

# The counting-process score in each starting-event stratum against the binary
# outcome (external analogue of recurrent_on_binary()). With `from_event` there is
# one score per (participant, transition); without it, one score per participant is
# broadcast to every stratum, which is flagged.
.ext_recurrent_rows <- function(recurrent, pe) {
  if (is.null(recurrent) || !nrow(recurrent)) return(NULL)
  r <- as.data.frame(recurrent)
  if (!all(c("participant_id", "pred") %in% names(r))) return(NULL)
  if (!"model" %in% names(r)) r$model <- "recurrent"
  if (!"label" %in% names(r)) r$label <- "all_portable"
  r$participant_id <- as.character(r$participant_id)
  key <- unique(pe[, c("participant_id", "from_event", "y")])
  if ("from_event" %in% names(r)) {
    r$from_event <- as.integer(r$from_event)
    r <- r[!is.na(r$from_event), , drop = FALSE]
    r <- r[!duplicated(r[, c("participant_id", "from_event", "model", "label")]), , drop = FALSE]
    m <- merge(key, r[, c("participant_id", "from_event", "model", "label", "pred")],
               by = c("participant_id", "from_event"))
  } else {
    message("recurrent-event scores carry no `from_event`: one score per ",
            "participant is being broadcast to every stratum. Score the AG ",
            "bundles on the interval frame to get a stratum-specific score.")
    m <- merge(key, r[, c("participant_id", "model", "label", "pred")],
               by = "participant_id")
  }
  if (!nrow(m)) return(NULL)
  m
}

# method = "cd": cumulative/dynamic AUC at `horizon` (IPCW), needs `surv`
# (participant_id, from_event, time, status), rec_def 1 only because `surv` is time
# to the next event. method = "complete": complete-case AUC (sensitivity analysis).
external_category_comparison <- function(d, rec_def = 1L, recurrent = NULL,
                                         targets = NULL, method = c("complete", "cd"),
                                         surv = NULL, horizon = 5, B = 400L) {
  suppressMessages(library(pROC))
  method <- match.arg(method)
  if (method == "cd" && rec_def != 1L)
    stop("method = 'cd' is defined for rec_def = 1 only (surv is time to the next event)")
  stopifnot(all(c("participant_id", "model", "label", "outcome",
                  "from_event", "pred", "y") %in% names(d)))
  d <- as.data.frame(d)
  d$participant_id <- as.character(d$participant_id)
  d$from_event <- as.integer(d$from_event)
  # complete-case needs y; cumulative/dynamic keeps y = NA rows and needs (time, status)
  if (method == "cd") {
    d <- .ext_attach_surv(d, surv)
    d <- d[is.finite(d$pred) & is.finite(d$time) & !is.na(d$status) &
           !is.na(d$from_event), , drop = FALSE]
  } else {
    d <- d[is.finite(d$pred) & !is.na(d$y) & !is.na(d$from_event), , drop = FALSE]
  }
  row_of <- function(g, marker, category, stratum, model, label, transported = FALSE) {
    if (method == "cd")
      .ext_cat_row_cd(g, marker, category, stratum, model, label, horizon, B, transported)
    else .ext_cat_row(g$y, g[[marker]], category, stratum, model, label, transported)
  }
  rows <- list()

  # (a) PER-EVENT: each dedicated model, in its own stratum by construction
  pe <- d[grepl(sprintf("^from_event[0-9]+_rec_def%d$", rec_def), d$outcome), , drop = FALSE]
  if (nrow(pe)) for (s in sort(unique(pe$from_event))) {
    z <- pe[pe$from_event == s, , drop = FALSE]
    for (ky in unique(paste(z$model, z$label, sep = "\r"))) {
      mm <- strsplit(ky, "\r", fixed = TRUE)[[1]]
      g <- z[z$model == mm[1] & z$label == mm[2], , drop = FALSE]
      rows[[length(rows) + 1L]] <- row_of(g, "pred", "per_event", s, mm[1], mm[2])
    }
  }

  # (b) ANY-EVENT: the pooled model by starting event and pooled (stratum NA -> "Any event")
  ae <- d[d$outcome == sprintf("from_eventAny_rec_def%d", rec_def), , drop = FALSE]
  transported <- FALSE
  if (!nrow(ae) && rec_def > 1L && !is.null(targets)) {
    # the pooled model is trained at rec_def 1 only and applied to the stricter targets
    a1 <- d[d$outcome == "from_eventAny_rec_def1", , drop = FALSE]
    yc <- paste0("actual_k", rec_def)
    tg <- as.data.frame(targets)
    if (nrow(a1) && yc %in% names(tg)) {
      tg <- data.frame(participant_id = as.character(tg$participant_id),
                       from_event = as.integer(tg$from_event),
                       y_alt = suppressWarnings(as.integer(tg[[yc]])))
      a1$y <- NULL
      ae <- merge(a1, tg, by = c("participant_id", "from_event"))
      ae <- ae[!is.na(ae$y_alt), , drop = FALSE]
      names(ae)[names(ae) == "y_alt"] <- "y"
      transported <- nrow(ae) > 0L
    }
  }
  if (nrow(ae)) {
    for (ky in unique(paste(ae$model, ae$label, sep = "\r"))) {
      mm <- strsplit(ky, "\r", fixed = TRUE)[[1]]
      g <- ae[ae$model == mm[1] & ae$label == mm[2], , drop = FALSE]
      for (s in sort(unique(g$from_event)))
        rows[[length(rows) + 1L]] <- row_of(g[g$from_event == s, , drop = FALSE], "pred",
                                            "any_event", s, mm[1], mm[2], transported)
      rows[[length(rows) + 1L]] <- row_of(g, "pred", "any_event",
                                          NA_integer_, mm[1], mm[2], transported)
    }
  }

  # (c) RECURRENT-EVENT: the counting-process score on the same binary endpoint
  rr <- .ext_recurrent_rows(recurrent, pe)
  if (!is.null(rr) && method == "cd") rr <- .ext_attach_surv(rr, surv)
  if (!is.null(rr)) for (ky in unique(paste(rr$model, rr$label, sep = "\r"))) {
    mm <- strsplit(ky, "\r", fixed = TRUE)[[1]]
    g <- rr[rr$model == mm[1] & rr$label == mm[2], , drop = FALSE]
    for (s in sort(unique(g$from_event)))
      rows[[length(rows) + 1L]] <- row_of(g[g$from_event == s, , drop = FALSE], "pred",
                                          "recurrent", s, mm[1], mm[2])
    rows[[length(rows) + 1L]] <- row_of(g, "pred", "recurrent",
                                        NA_integer_, mm[1], mm[2])
  }

  # (d) EAU BENCHMARK in every stratum: EAU high risk within a starting-event stratum;
  # pooled, EAU high risk or >= 2 events (fixed clinical threshold). Labelled "EAU".
  if ("eau_binary" %in% names(d) && nrow(pe)) {
    ecols <- c("participant_id", "from_event", "y", "eau_binary",
               if (method == "cd") c("time", "status"))
    e <- unique(pe[!is.na(pe$eau_binary), ecols])
    if (nrow(e)) {
      for (s in sort(unique(e$from_event)))
        rows[[length(rows) + 1L]] <- row_of(e[e$from_event == s, , drop = FALSE],
                                            "eau_binary", "eau", s, "EAU", "EAU")
      e$eau_pooled <- pmax(e$eau_binary, as.integer(e$from_event >= 2L), na.rm = TRUE)
      rows[[length(rows) + 1L]] <- row_of(e, "eau_pooled", "eau", NA_integer_, "EAU", "EAU")
    }
  } else if (!"eau_binary" %in% names(d)) {
    message("external_category_comparison: no `eau_binary` column -- the EAU ",
            "benchmark rows are omitted")
  }

  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  out$stratum_label <- ifelse(is.na(out$stratum), "Any event",
                              paste0("From event ", out$stratum))
  out$category_label <- ifelse(out$transported,
    paste0(unname(.EXT_CAT_LABELS[out$category]), " - applied, not trained"),
    unname(.EXT_CAT_LABELS[out$category]))
  out$rec_def <- rec_def
  out$method <- if (method == "cd")
    sprintf("cumulative/dynamic AUC at %g y (IPCW, censoring-aware)", horizon)
  else "complete-case AUC (excludes censored < horizon)"
  rownames(out) <- NULL
  out
}

## ---- statistical comparison against EAU, by category and stratum ----
# One paired test per (category, stratum, model) against the EAU definition the
# figure plots, on participants with both the prediction and the EAU flag.
external_category_eau_tests <- function(d, rec_def = 1L, recurrent = NULL,
                                        p_adjust = "holm") {
  suppressMessages(library(pROC))
  d <- as.data.frame(d)
  if (!"eau_binary" %in% names(d)) return(NULL)
  d$participant_id <- as.character(d$participant_id)
  d$from_event <- as.integer(d$from_event)
  d <- d[is.finite(d$pred) & !is.na(d$y) & !is.na(d$from_event), , drop = FALSE]

  src <- list()
  pe <- d[grepl(sprintf("^from_event[0-9]+_rec_def%d$", rec_def), d$outcome), , drop = FALSE]
  if (nrow(pe)) src[["per_event"]] <- pe
  ae <- d[d$outcome == sprintf("from_eventAny_rec_def%d", rec_def), , drop = FALSE]
  if (nrow(ae)) src[["any_event"]] <- ae
  rr <- .ext_recurrent_rows(recurrent, pe)
  if (!is.null(rr)) {
    eb <- unique(pe[, c("participant_id", "from_event", "eau_binary")])
    rr <- merge(rr, eb, by = c("participant_id", "from_event"), all.x = TRUE)
    rr$outcome <- "recurrent"
    src[["recurrent"]] <- rr
  }

  one <- function(z, category, stratum) {
    z$eau <- if (is.na(stratum)) pmax(z$eau_binary, as.integer(z$from_event >= 2L), na.rm = TRUE)
             else z$eau_binary
    z <- z[is.finite(z$pred) & !is.na(z$y) & !is.na(z$eau), , drop = FALSE]
    if (nrow(z) < 50L || length(unique(z$y)) < 2L || length(unique(z$eau)) < 2L) return(NULL)
    r1 <- tryCatch(pROC::roc(z$y, z$pred, quiet = TRUE, direction = "<"), error = function(e) NULL)
    r2 <- tryCatch(pROC::roc(z$y, z$eau,  quiet = TRUE, direction = "<"), error = function(e) NULL)
    if (is.null(r1) || is.null(r2)) return(NULL)
    tt <- tryCatch(pROC::roc.test(r1, r2, method = "delong", paired = TRUE),
                   error = function(e) NULL)
    if (is.null(tt)) return(NULL)
    data.frame(category = category, stratum = stratum,
               model = z$model[1], label = z$label[1],
               auc_model = as.numeric(pROC::auc(r1)), auc_eau = as.numeric(pROC::auc(r2)),
               delta = as.numeric(pROC::auc(r1)) - as.numeric(pROC::auc(r2)),
               p = tt$p.value, n = nrow(z), ev = sum(z$y == 1L), stringsAsFactors = FALSE)
  }

  rows <- list()
  for (category in names(src)) {
    z0 <- src[[category]]
    for (ky in unique(paste(z0$model, z0$label, sep = "\r"))) {
      mm <- strsplit(ky, "\r", fixed = TRUE)[[1]]
      g <- z0[z0$model == mm[1] & z0$label == mm[2], , drop = FALSE]
      for (s in sort(unique(g$from_event)))
        rows[[length(rows) + 1L]] <- one(g[g$from_event == s, , drop = FALSE], category, s)
      rows[[length(rows) + 1L]] <- one(g, category, NA_integer_)
    }
  }
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  # Holm adjustment within category (separate families)
  out <- do.call(rbind, lapply(split(out, out$category), function(z) {
    z$p_adj <- stats::p.adjust(z$p, method = p_adjust); z }))
  out$stratum_label <- ifelse(is.na(out$stratum), "Any event",
                              paste0("From event ", out$stratum))
  out$category_label <- unname(.EXT_CAT_LABELS[out$category])
  out <- out[order(out$category, out$stratum, -out$auc_model), , drop = FALSE]
  rownames(out) <- NULL
  out
}

## ---- the deployability verdict ----
# Best per-event model against the best single model (any-event or recurrent-event)
# in each stratum, by a paired test on the participants both scored. `ci_overlap`
# is descriptive only.
external_category_verdict <- function(cc, d, rec_def = 1L, recurrent = NULL) {
  if (is.null(cc) || !nrow(cc)) return(NULL)
  suppressMessages(library(pROC))
  cc <- as.data.frame(cc)
  b <- cc[cc$category != "eau" & !is.na(cc$stratum) & is.finite(cc$value), , drop = FALSE]
  if (!nrow(b)) return(NULL)
  b$single <- b$category %in% c("any_event", "recurrent")

  d <- as.data.frame(d)
  d$participant_id <- as.character(d$participant_id)
  d$from_event <- as.integer(d$from_event)
  pe_all <- d[grepl(sprintf("^from_event[0-9]+_rec_def%d$", rec_def), d$outcome), , drop = FALSE]
  rr <- .ext_recurrent_rows(recurrent, pe_all)

  scores <- function(row) {
    if (row$category == "recurrent") {
      if (is.null(rr)) return(NULL)
      z <- rr[rr$model == row$model & rr$label == row$label &
              rr$from_event == row$stratum, , drop = FALSE]
      if (!nrow(z)) return(NULL)
      return(data.frame(participant_id = z$participant_id, pred = z$pred, y = z$y))
    }
    oc <- if (row$category == "per_event")
            sprintf("from_event%d_rec_def%d", row$stratum, rec_def)
          else sprintf("from_eventAny_rec_def%d", rec_def)
    z <- d[d$outcome == oc & d$model == row$model & d$label == row$label &
           d$from_event == row$stratum & is.finite(d$pred) & !is.na(d$y), , drop = FALSE]
    if (!nrow(z)) return(NULL)
    data.frame(participant_id = z$participant_id, pred = z$pred, y = z$y)
  }

  out <- list()
  for (s in sort(unique(b$stratum))) {
    z <- b[b$stratum == s, , drop = FALSE]
    pe <- z[!z$single, , drop = FALSE]; sg <- z[z$single, , drop = FALSE]
    if (!nrow(pe) || !nrow(sg)) next
    pe <- pe[which.max(pe$value), ]; sg <- sg[which.max(sg$value), ]
    r <- data.frame(stratum = s,
                    category_per_event = pe$category, model_per_event = pe$model,
                    label_per_event = pe$label, value_per_event = pe$value,
                    lo_per_event = pe$lo, hi_per_event = pe$hi,
                    category_single = sg$category, model_single = sg$model,
                    label_single = sg$label, value_single = sg$value,
                    lo_single = sg$lo, hi_single = sg$hi,
                    gap = pe$value - sg$value,
                    ci_overlap = !(pe$lo > sg$hi | sg$lo > pe$hi),
                    delong_p = NA_real_, n_paired = NA_integer_,
                    stringsAsFactors = FALSE)
    a <- scores(pe); bb <- scores(sg)
    if (!is.null(a) && !is.null(bb)) {
      m <- merge(a, bb, by = "participant_id", suffixes = c("_pe", "_sg"))
      m <- m[is.finite(m$pred_pe) & is.finite(m$pred_sg) & !is.na(m$y_pe), , drop = FALSE]
      r$n_paired <- nrow(m)
      if (nrow(m) >= 50L && length(unique(m$y_pe)) > 1L) {
        r1 <- tryCatch(pROC::roc(m$y_pe, m$pred_pe, quiet = TRUE, direction = "<"),
                       error = function(e) NULL)
        r2 <- tryCatch(pROC::roc(m$y_pe, m$pred_sg, quiet = TRUE, direction = "<"),
                       error = function(e) NULL)
        tt <- if (is.null(r1) || is.null(r2)) NULL else
                tryCatch(pROC::roc.test(r1, r2, method = "delong", paired = TRUE),
                         error = function(e) NULL)
        if (!is.null(tt)) r$delong_p <- tt$p.value
      }
    }
    out[[length(out) + 1L]] <- r
  }
  if (!length(out)) return(NULL)
  w <- do.call(rbind, out); rownames(w) <- NULL
  w
}

## ---- figure: formatted as ml_16's category_comparison_plot() ----
# Footnote for the pooled column.
.EXT_ALL_TRANSITIONS_NOTE <- paste0(
  "\"Any event\" pools every starting event (the any-event analysis), so its AUC also rewards telling early from late events, which recur at different rates.\n",
  "It can exceed every within-event value (see EAU and XGBoost-Cox); compare models within the event columns.")

external_category_plot <- function(cc, cohort_note = "All of Us") {
  if (is.null(cc) || !nrow(cc)) return(invisible(NULL))
  suppressMessages(library(ggplot2))
  d <- as.data.frame(cc)
  # "Any event" = every starting event pooled; "All transitions" is read as the same label
  d$stratum_label <- factor(sub("^All transitions$", "Any event", d$stratum_label),
                            levels = c(paste0("From event ", 1:4), "Any event"))
  d$category_label <- factor(d$category_label,
    levels = c(unname(.EXT_CAT_LABELS),
               paste0(.EXT_CAT_LABELS[["any_event"]], " - applied, not trained")))
  d$row <- ifelse(d$category == "eau", "EAU", .ext_pretty_series(d$model, d$label))
  cd <- "method" %in% names(d) && any(grepl("cumulative/dynamic", d$method))
  xlab <- if (cd) "Time-dependent AUC at 5 years for >=1 subsequent event (IPCW, 95% CI)"
          else "AUC for >=1 subsequent event within 5 years (95% CI)"
  ttl <- "Which modelling category should be deployed?"
  if (nzchar(cohort_note %||% "")) ttl <- paste0(ttl, " - ", cohort_note)
  ggplot(d, aes(value, stats::reorder(row, value), colour = category_label)) +
    annotate("rect", xmin = -Inf, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = "#F4A3A3", alpha = 0.20) +
    annotate("rect", xmin = 0.5,  xmax = 0.7, ymin = -Inf, ymax = Inf, fill = "#F6D186", alpha = 0.20) +
    annotate("rect", xmin = 0.7,  xmax =  Inf, ymin = -Inf, ymax = Inf, fill = "#A6D96A", alpha = 0.20) +
    geom_vline(xintercept = 0.5, linetype = "dashed",  colour = "grey40",    linewidth = 0.6) +
    geom_vline(xintercept = 0.7, linetype = "dotdash", colour = "darkgreen", linewidth = 0.6) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, na.rm = TRUE) +
    geom_point(size = 2.4) +
    facet_grid(category_label ~ stratum_label, scales = "free_y", space = "free_y") +
    scale_x_continuous(breaks = c(0.5, 0.6, 0.7), labels = c("0.5", "0.6", "0.7")) +
    scale_colour_manual(values = c(
      stats::setNames(c("#1f78b4", "#d95f02", "#006d2c", "#666666"),
                      unname(.EXT_CAT_LABELS)),
      stats::setNames("#fdae61", paste0(.EXT_CAT_LABELS[["any_event"]],
                                        " - applied, not trained"))),
      drop = FALSE, na.value = "grey60") +
    labs(x = xlab, y = NULL, colour = NULL, title = ttl, caption = .EXT_ALL_TRANSITIONS_NOTE,
         subtitle = paste0("All categories scored on the SAME endpoint within the SAME ",
                           "starting-event strata.\nA pooled or recurrent-event model that ",
                           "matches the per-event models everywhere replaces four ",
                           "artefacts with one.")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top", strip.text.y = element_text(angle = 0, size = 8),
          plot.title = element_text(face = "bold"),
          plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey30"))
}

## ---- curves by risk group: Nelson-Aalen MCF and Kaplan-Meier with 95% bands ----
## Counterparts of ml_17's mcf_by_tier() and ml_21's km_by_tier() under the All of Us
## egress rules: curves are read off a 0.05-year grid and stop where fewer than
## `min_risk` remain at risk; smaller groups get no curve. The MCF band uses a
## participant-clustered (robust) variance, because recurrent events within a person
## are correlated; if survfit() rejects `cluster`, the naive band is used and `ci` says so.
.EXT_GRID <- seq(0, 10, by = 0.05)

.ext_keep_at_risk <- function(n_risk, min_risk) cumprod(n_risk >= min_risk) == 1

external_mcf_curves <- function(ag, grp, grid = .EXT_GRID, min_risk = 20L) {
  ag <- as.data.frame(ag)
  ag$participant_id <- as.character(ag$participant_id)
  ag$.g <- as.character(ag[[grp]])
  ag <- ag[!is.na(ag$.g) & is.finite(ag$tstart) & is.finite(ag$tstop) &
           ag$tstop > ag$tstart, , drop = FALSE]
  out <- list()
  for (lv in sort(unique(ag$.g))) {
    z <- ag[ag$.g == lv, , drop = FALSE]
    if (length(unique(z$participant_id)) < min_risk) next
    ci <- "robust (participant-clustered)"
    f <- tryCatch(survival::survfit(survival::Surv(tstart, tstop, event) ~ 1, data = z,
                                    cluster = participant_id), error = function(e) NULL)
    if (is.null(f)) {
      ci <- "naive (cluster not supported)"
      f <- survival::survfit(survival::Surv(tstart, tstop, event) ~ 1, data = z)
    }
    i   <- findInterval(grid, f$time)
    est <- ifelse(i == 0L, 0, f$cumhaz[pmax(i, 1L)])
    se  <- ifelse(i == 0L, 0, f$std.chaz[pmax(i, 1L)])
    # participants under observation at t (one interval at a time per person)
    nr  <- vapply(grid, function(t) sum(z$tstart <= t & z$tstop > t), numeric(1))
    k   <- .ext_keep_at_risk(nr, min_risk)
    if (!any(k)) next
    r   <- ifelse(est > 0, exp(1.96 * se / est), 1)     # log-scale band
    out[[lv]] <- data.frame(time = grid[k], est = est[k], lo = (est / r)[k],
                            hi = (est * r)[k], group = lv, ci = ci,
                            stringsAsFactors = FALSE)
  }
  if (!length(out)) return(NULL)
  do.call(rbind, unname(out))
}

# `sv`: one row per participant with (time, status) from the index event and the
# group column. Returns cumulative incidence (%) with the survfit log-scale band.
external_km_curves <- function(sv, grp, grid = .EXT_GRID, min_risk = 20L) {
  sv <- as.data.frame(sv)
  sv$.g <- as.character(sv[[grp]])
  sv <- sv[!is.na(sv$.g) & is.finite(sv$time) & !is.na(sv$status), , drop = FALSE]
  out <- list()
  for (lv in sort(unique(sv$.g))) {
    z <- sv[sv$.g == lv, , drop = FALSE]
    if (nrow(z) < min_risk) next
    f  <- survival::survfit(survival::Surv(time, status) ~ 1, data = z)
    i  <- findInterval(grid, f$time)
    at <- function(v, v0) ifelse(i == 0L, v0, v[pmax(i, 1L)])
    s  <- at(f$surv, 1); lw <- at(f$lower, 1); up <- at(f$upper, 1)
    nr <- vapply(grid, function(t) sum(z$time >= t), numeric(1))
    k  <- .ext_keep_at_risk(nr, min_risk)
    if (!any(k)) next
    out[[lv]] <- data.frame(time = grid[k], risk = 100 * (1 - s[k]),
                            lo = 100 * (1 - up[k]), hi = 100 * (1 - lw[k]),
                            group = lv, stringsAsFactors = FALSE)
  }
  if (!length(out)) return(NULL)
  do.call(rbind, unname(out))
}

.EXT_TIER_COLS <- c(`Low (discharge)` = "#1b9e77", Intermediate = "#7570b3",
                    `High (investigate)` = "#d95f02",
                    `Low risk` = "#1b9e77", `High risk` = "#d95f02")

# ml_17's "Recurrent-event burden by risk tier", with the CI as a ribbon.
# `curves` needs time, est, lo, hi, group and a `panel` column to facet on.
external_mcf_plot <- function(curves, title = "Recurrent-event burden by risk tier",
                              subtitle = NULL, horizon = 10) {
  suppressMessages(library(ggplot2))
  curves$group <- factor(curves$group, levels = intersect(names(.EXT_TIER_COLS),
                                                         unique(curves$group)))
  ggplot(curves, aes(time, est, colour = group, fill = group)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_step(linewidth = 0.85) +
    facet_wrap(~ panel, ncol = 4, scales = "free_y") +
    scale_colour_manual(values = .EXT_TIER_COLS, name = NULL) +
    scale_fill_manual(values = .EXT_TIER_COLS, name = NULL) +
    coord_cartesian(xlim = c(0, horizon)) +
    labs(x = "Years from the index event", y = "Mean cumulative events (95% CI)",
         title = title,
         subtitle = subtitle %||% paste0(
           "Nelson-Aalen mean cumulative function -- counts every episode, not just ",
           "the first.\nCut points frozen on the UK Biobank validation split; band = ",
           "participant-clustered 95% CI; curves stop where fewer than 20 remain at risk.")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top", plot.title = element_text(face = "bold"),
          strip.text = element_text(size = 7))
}

# ml_21's "Time to recurrence by three-tier risk group", with the CI as a ribbon.
external_km_plot <- function(curves, horizon = 5,
                             title = "Time to recurrence by three-tier risk group") {
  suppressMessages(library(ggplot2))
  curves$group <- factor(curves$group, levels = intersect(names(.EXT_TIER_COLS),
                                                         unique(curves$group)))
  ggplot(curves, aes(time, risk, colour = group, fill = group)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_step(linewidth = 0.7) +
    geom_vline(xintercept = horizon, linetype = 3, colour = "grey40") +
    facet_wrap(~ panel, ncol = 4, scales = "free_y") +
    scale_colour_manual(values = .EXT_TIER_COLS, name = NULL) +
    scale_fill_manual(values = .EXT_TIER_COLS, name = NULL) +
    labs(x = "Years from the index event", y = "Probability of recurrence (%)",
         title = title,
         subtitle = paste0("Kaplan-Meier cumulative incidence; dotted line = ", horizon,
                           " years. Tiers from the frozen sens/spec cuts (low = rule_out, ",
                           "high = rule_in).\nBand = 95% CI; curves stop where fewer ",
                           "than 20 remain at risk.")) +
    theme_bw(base_size = 10) +
    theme(legend.position = "top", plot.title = element_text(face = "bold"),
          strip.text = element_text(size = 6.5))
}
