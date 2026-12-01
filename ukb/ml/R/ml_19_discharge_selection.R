## ml_19_discharge_selection.R: model choice for discharge use, by partial AUC over the
## high-sensitivity region (bootstrap test) and a paired participant-clustered bootstrap of the
## discharge yield at a fixed recurrence rate. Inputs: held-out predictions.
## Outputs: cfg$OUT_DIR/discharge_pauc.csv, discharge_yield_boot.csv.

## ---- 1. partial AUC in the rule-out region ---------------------------------
# `min_sens` = the sensitivity floor a discharge policy must respect. The pAUC is
# standardised (McClish) so it remains comparable to an ordinary AUC: 0.5 is
# chance within the region.
discharge_pauc <- function(preds, cohort = "UKB (MA PRS)",
                           labels = c("all_portable", "clinical"),
                           min_sens = 0.90, decision_events = 1:2,
                           p_adjust = "holm") {
  suppressMessages(library(pROC))
  d <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels, kind == "binary",
                  is.finite(pred), !is.na(y))
  if ("from_event" %in% names(d))
    d <- d |> dplyr::filter(is.na(from_event) | from_event %in% decision_events)
  if (!nrow(d)) return(NULL)

  # partial.auc in roc() is ignored by auc(), and DeLong in roc.test() ignores partial.auc,
  # so plain ROCs are built, the pAUC is taken via auc() and compared by bootstrap.
  .PA <- list(partial.auc = c(1, min_sens), partial.auc.focus = "sensitivity",
              partial.auc.correct = TRUE)
  mk <- function(g) tryCatch(
    pROC::roc(g$y, g$pred, quiet = TRUE, direction = "<"),
    error = function(e) NULL)
  pauc_of <- function(r) tryCatch(as.numeric(do.call(pROC::auc, c(list(r), .PA))),
                                  error = function(e) NA_real_)

  out <- list()
  for (oc in unique(d$outcome)) {
    do <- d[d$outcome == oc, , drop = FALSE]
    # paired test: restrict to participants scored by every model
    tab <- table(do$participant_id, paste(do$model, do$label))
    common <- rownames(tab)[rowSums(tab > 0) == ncol(tab)]
    do <- do[do$participant_id %in% common, , drop = FALSE]
    if (!nrow(do)) next
    keys <- unique(paste(do$model, do$label))
    if (length(keys) < 2L) next
    rocs <- lapply(keys, function(k) {
      g <- do[paste(do$model, do$label) == k, , drop = FALSE]
      if (nrow(g) < 50L || length(unique(g$y)) < 2L) NULL else mk(g)
    })
    names(rocs) <- keys
    rocs <- rocs[!vapply(rocs, is.null, logical(1))]
    if (length(rocs) < 2L) next
    # rank within the region, then test each challenger against the leader
    pa <- vapply(rocs, pauc_of, numeric(1))
    if (all(is.na(pa))) next
    best <- names(which.max(pa))
    for (k in setdiff(names(rocs), best)) {
      tt <- tryCatch(do.call(pROC::roc.test,
                             c(list(rocs[[best]], rocs[[k]], method = "bootstrap",
                                    paired = TRUE,
                                    boot.n = cfg$PAUC_BOOT %||% 400L), .PA)),
                     error = function(e) NULL)
      out[[length(out) + 1L]] <- tibble::tibble(
        outcome = oc, leader = best, challenger = k,
        pauc_leader = pa[[best]], pauc_challenger = pa[[k]],
        delta = pa[[best]] - pa[[k]],
        p = if (is.null(tt)) NA_real_ else tt$p.value, test = "bootstrap pAUC",
        n = dplyr::n_distinct(do$participant_id), min_sens = min_sens)
    }
  }
  if (!length(out)) return(NULL)
  res <- dplyr::bind_rows(out) |>
    dplyr::mutate(p_adj = stats::p.adjust(p, method = p_adjust),
                  # challenger not significantly worse than the leader
                  equivalent = !is.na(p_adj) & p_adj >= 0.05)
  utils::write.csv(res, file.path(cfg$OUT_DIR, "discharge_pauc.csv"), row.names = FALSE)
  vlog("discharge pAUC (sens >= ", min_sens, "): ", nrow(res), " comparisons; ",
       sum(res$equivalent, na.rm = TRUE), " challengers statistically equivalent ",
       "to the leader", level = "ok")
  res
}

## ---- 2. paired cluster bootstrap of the discharge yield ---------------------
# Share of patients each model can discharge at a fixed acceptable recurrence rate.
# Participants are resampled (clustering over transitions) and differences are paired
# within each resample.
.yield_at <- function(pred, y, max_recur, min_group = 30L) {
  ok <- is.finite(pred) & !is.na(y); p <- pred[ok]; a <- as.integer(y[ok])
  if (length(unique(a)) < 2L || length(p) < min_group) return(NA_real_)
  thr <- sort(unique(p))
  best <- 0
  for (t in thr) {
    low <- p < t
    n_low <- sum(low)
    if (n_low < min_group) next
    if (mean(a[low] == 1L) <= max_recur) best <- max(best, n_low / length(p))
  }
  100 * best
}

discharge_yield_boot <- function(preds, cohort = "UKB (MA PRS)",
                                 labels = c("all_portable", "clinical"),
                                 max_recur = 0.10, decision_events = 1:2,
                                 B = cfg$DISCHARGE_BOOT %||% 500L,
                                 seed = cfg$SEED %||% 1L) {
  d <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels, kind == "binary",
                  is.finite(pred), !is.na(y))
  if ("from_event" %in% names(d))
    d <- d |> dplyr::filter(is.na(from_event) | from_event %in% decision_events)
  if (!nrow(d)) return(NULL)
  d$key <- paste(d$model, d$label)

  out <- list()
  for (oc in unique(d$outcome)) {
    do <- d[d$outcome == oc, , drop = FALSE]
    keys <- unique(do$key)
    if (length(keys) < 2L) next
    pids <- unique(do$participant_id)
    obs <- vapply(keys, function(k) {
      g <- do[do$key == k, , drop = FALSE]; .yield_at(g$pred, g$y, max_recur) },
      numeric(1))
    if (all(!is.finite(obs)) || max(obs, na.rm = TRUE) == 0) next
    lead <- names(which.max(obs))

    set.seed(seed)
    # rows indexed by participant once, for speed
    by_pid <- split(seq_len(nrow(do)), do$participant_id)
    boot <- matrix(NA_real_, B, length(keys), dimnames = list(NULL, keys))
    for (b in seq_len(B)) {
      take <- sample(pids, length(pids), replace = TRUE)
      rs   <- do[unlist(by_pid[take], use.names = FALSE), , drop = FALSE]
      for (k in keys) {
        g <- rs[rs$key == k, , drop = FALSE]
        boot[b, k] <- .yield_at(g$pred, g$y, max_recur)
      }
    }
    for (k in setdiff(keys, lead)) {
      diff <- boot[, lead] - boot[, k]
      diff <- diff[is.finite(diff)]
      if (!length(diff)) next
      out[[length(out) + 1L]] <- tibble::tibble(
        outcome = oc, leader = lead, challenger = k,
        yield_leader = obs[[lead]], yield_challenger = obs[[k]],
        delta_pct_points = obs[[lead]] - obs[[k]],
        lo = unname(stats::quantile(diff, 0.025)),
        hi = unname(stats::quantile(diff, 0.975)),
        p_boot = 2 * min(mean(diff <= 0), mean(diff >= 0)),
        n_participants = length(pids), B = B, max_recur_pct = 100 * max_recur)
    }
  }
  if (!length(out)) return(NULL)
  res <- dplyr::bind_rows(out) |>
    dplyr::mutate(decisive = is.finite(lo) & lo > 0)   # CI excludes zero
  utils::write.csv(res, file.path(cfg$OUT_DIR, "discharge_yield_boot.csv"),
                   row.names = FALSE)
  vlog("discharge yield bootstrap (accept ", 100 * max_recur, "%): ", nrow(res),
       " comparisons; ", sum(res$decisive, na.rm = TRUE),
       " where the leader is decisively better", level = "ok")
  res
}
