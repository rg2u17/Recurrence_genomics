## ml_18_eau_comparison.R: paired DeLong tests of each binary model against EAU high risk,
## the EAU component count and the PRS, all scored on the same participants.
## The binary EAU "AUC" is a single operating point, so continuous scores are favoured by that contrast.
## Inputs: held-out predictions, grid outcomes, cached comorbidities. Outputs: eau_statistical_comparison.*, eau_comparison_per_event.csv.

# EAU comparators aligned to the prediction rows: the guideline binary from the
# per-event grid, and the graded count summed from the time-varying comorbidity
# frame so both sit on the same clock as the outcome.
.eau_comparators <- function() {
  g <- tryCatch(.grid_outcomes(), error = function(e) NULL)
  if (is.null(g) || !all(c("participant_id", "from_event", "eau_high") %in% names(g)))
    return(NULL)
  out <- g |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     from_event = as.integer(from_event),
                     eau_binary = suppressWarnings(as.integer(eau_high)))
  f <- file.path(cfg$CACHE_DIR, "05_pmhx_timevarying.csv")
  if (file.exists(f)) {
    tv <- tibble::as_tibble(data.table::fread(f))
    flags <- intersect(c(eau_cond_cols, uti_col), names(tv))
    if (length(flags)) {
      cnt <- tv |>
        dplyr::mutate(participant_id = as.character(participant_id),
                      from_event = as.integer(from_event)) |>
        dplyr::mutate(dplyr::across(dplyr::all_of(flags),
                                    ~ dplyr::coalesce(as.integer(.x), 0L))) |>
        dplyr::transmute(participant_id, from_event,
                         eau_count = rowSums(dplyr::across(dplyr::all_of(flags))))
      out <- dplyr::left_join(out, cnt, by = c("participant_id", "from_event"))
    }
  }
  if (!"eau_count" %in% names(out))
    vlog("EAU comparison: no time-varying frame -- count comparator unavailable",
         level = "warn")
  # PRS scored on its own as an additional comparator
  cf <- file.path(cfg$CACHE_DIR, if (isTRUE(cfg$DR_ENABLE)) "07b_clean_dr.csv" else "07_clean.csv")
  if (file.exists(cf)) {
    cl <- tibble::as_tibble(data.table::fread(cf, select = c("participant_id", "PRS_cont")))
    if ("PRS_cont" %in% names(cl))
      out <- dplyr::left_join(out,
               dplyr::mutate(cl, participant_id = as.character(participant_id)),
               by = "participant_id")
  }
  if (!"PRS_cont" %in% names(out))
    vlog("EAU comparison: PRS_cont unavailable -- PRS comparator skipped", level = "warn")
  out
}

.roc_or_null <- function(y, x) {
  ok <- is.finite(x) & !is.na(y)
  if (sum(ok) < 30L || length(unique(y[ok])) < 2L || length(unique(x[ok])) < 2L)
    return(NULL)
  tryCatch(pROC::roc(y[ok], x[ok], quiet = TRUE, direction = "<"),
           error = function(e) NULL)
}

# One paired DeLong test, returned as a tidy row (requires identical case/control sets).
.delong <- function(r1, r2, lab1, lab2) {
  if (is.null(r1) || is.null(r2)) return(NULL)
  tt <- tryCatch(pROC::roc.test(r1, r2, method = "delong", paired = TRUE),
                 error = function(e) NULL)
  if (is.null(tt)) return(NULL)
  tibble::tibble(comparison = paste(lab1, "vs", lab2),
                 auc1 = as.numeric(pROC::auc(r1)), auc2 = as.numeric(pROC::auc(r2)),
                 delta = as.numeric(pROC::auc(r1)) - as.numeric(pROC::auc(r2)),
                 z = unname(tt$statistic), p = tt$p.value)
}

## ---- the comparison ---------------------------------------------------------
# Default labels include the PRS feature set, matching the cells shown in the main figures.
eau_statistical_comparison <- function(preds, cohort = "UKB (MA PRS)",
                                       labels = c("all_portable", "all_portable_prs",
                                                  "clinical"),
                                       p_adjust = "holm") {
  suppressMessages(library(pROC))
  cmp <- .eau_comparators()
  if (is.null(cmp)) { vlog("EAU comparison: no comparators available", level = "warn")
                      return(NULL) }
  d <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels, kind == "binary",
                  is.finite(pred), !is.na(y))
  if (!"from_event" %in% names(d)) {
    vlog("EAU comparison: preds carry no `from_event`, cannot align comparators",
         level = "warn"); return(NULL)
  }
  d <- d |>
    dplyr::mutate(participant_id = as.character(participant_id),
                  from_event = as.integer(from_event)) |>
    dplyr::inner_join(cmp, by = c("participant_id", "from_event"))
  if (!nrow(d)) return(NULL)

  res <- d |>
    dplyr::group_by(model, label, outcome) |>
    dplyr::group_modify(function(g, k) {
      # complete cases across all predictors, so every curve uses the same case/control set
      keep <- is.finite(g$pred) & !is.na(g$y) & !is.na(g$eau_binary) &
              (!"eau_count" %in% names(g) | !is.na(g$eau_count)) &
              (!"PRS_cont"  %in% names(g) | !is.na(g$PRS_cont))
      g <- g[keep, , drop = FALSE]
      if (nrow(g) < 50L || length(unique(g$y)) < 2L) return(tibble::tibble())
      r_mod <- .roc_or_null(g$y, g$pred)
      r_bin <- .roc_or_null(g$y, g$eau_binary)
      r_cnt <- if ("eau_count" %in% names(g)) .roc_or_null(g$y, g$eau_count) else NULL
      r_prs <- if ("PRS_cont"  %in% names(g)) .roc_or_null(g$y, g$PRS_cont)  else NULL
      rows <- dplyr::bind_rows(
        .delong(r_mod, r_bin, "model", "EAU binary"),
        .delong(r_mod, r_cnt, "model", "EAU count"),
        .delong(r_mod, r_prs, "model", "PRS"),
        .delong(r_cnt, r_bin, "EAU count", "EAU binary"),
        .delong(r_prs, r_bin, "PRS", "EAU binary"),
        .delong(r_prs, r_cnt, "PRS", "EAU count"))
      if (!nrow(rows)) return(tibble::tibble())
      rows$n <- nrow(g); rows$n_events <- sum(g$y == 1L)
      rows
    }) |>
    dplyr::ungroup()
  if (!nrow(res)) return(NULL)

  # Multiplicity: one family per comparison type across outcomes.
  res <- res |>
    dplyr::group_by(comparison) |>
    dplyr::mutate(p_adj = stats::p.adjust(p, method = p_adjust)) |>
    dplyr::ungroup() |>
    dplyr::mutate(sig = p_adj < 0.05)
  utils::write.csv(res, file.path(cfg$OUT_DIR, "eau_statistical_comparison.csv"),
                   row.names = FALSE)
  vlog("EAU comparison: ", nrow(res), " paired DeLong tests; ",
       sum(res$sig, na.rm = TRUE), " significant after ", p_adjust, " adjustment",
       level = "ok")
  res
}

## ---- figure -----------------------------------------------------------------
eau_comparison_plot <- function(ec) {
  if (is.null(ec) || !nrow(ec)) return(invisible(NULL))
  suppressMessages(library(ggplot2))
  d <- ec |> dplyr::mutate(
    lab = paste0(outcome, "  (", model, ")"),
    sig_lab = ifelse(is.na(p_adj), "", ifelse(p_adj < 0.001, "***",
              ifelse(p_adj < 0.01, "**", ifelse(p_adj < 0.05, "*", "ns")))))
  p <- ggplot(d, aes(delta, reorder(lab, delta), colour = sig)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
    geom_point(size = 2.6) +
    geom_text(aes(label = sig_lab), vjust = -0.8, size = 3, show.legend = FALSE) +
    facet_wrap(~ comparison, ncol = 3, scales = "free_x") +
    scale_colour_manual(values = c(`TRUE` = "#d95f02", `FALSE` = "grey55"),
                        labels = c(`TRUE` = "significant", `FALSE` = "not significant"),
                        name = NULL, na.value = "grey55") +
    labs(x = "Difference in AUC (positive favours the first predictor)", y = NULL,
         title = "Is the model statistically better than EAU risk stratification?",
         subtitle = paste0("Paired DeLong tests on identical case/control sets; ",
                           "Holm-adjusted within each comparison family.\n",
                           "NB `EAU binary` is dichotomous, so its AUC is one ",
                           "operating point -- continuous scores are flattered ",
                           "by that contrast.")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top", plot.title = element_text(face = "bold"))
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "eau_statistical_comparison.pdf"), p,
                  width = 12, height = 6.5)
  p
}

## ---- per-event comparison table -------------------------------------------
# One block per starting event: Definition A | Definition B | AUC A | AUC B | difference | p.
# p_adj is Holm-adjusted within each comparison family across outcomes; the unadjusted p is kept.
eau_comparison_table <- function(ec, from_events = 1:4, digits = 3) {
  if (is.null(ec) || !nrow(ec)) return(invisible(NULL))
  d <- as.data.frame(ec)
  m <- regmatches(d$outcome, regexec("^from_event(\\d+)_rec_def(\\d+)$", d$outcome))
  d$from_event <- vapply(m, function(x) if (length(x) == 3L) as.integer(x[2]) else NA_integer_, integer(1))
  d$k          <- vapply(m, function(x) if (length(x) == 3L) as.integer(x[3]) else NA_integer_, integer(1))
  d <- d[!is.na(d$from_event) & d$from_event %in% from_events, , drop = FALSE]
  if (!nrow(d)) return(invisible(NULL))

  # name the model in place of the generic "model" label
  A <- sub(" vs .*$", "", d$comparison)
  B <- sub("^.* vs ", "", d$comparison)
  A[A == "model"] <- paste0(d$model[A == "model"], " (", d$label[A == "model"], ")")

  fmt_p <- function(p) ifelse(is.na(p), "--",
                       ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
  out <- data.frame(
    `Starting event`     = d$from_event,
    `Recurrence`         = paste0(">=", d$k),
    `Definition A`       = A,
    `Definition B`       = B,
    `AUC A`              = sprintf(paste0("%.", digits, "f"), d$auc1),
    `AUC B`              = sprintf(paste0("%.", digits, "f"), d$auc2),
    `Difference`         = sprintf(paste0("%+.", digits, "f"), d$delta),
    `DeLong p`           = fmt_p(d$p),
    `Holm p`             = fmt_p(d$p_adj),
    check.names = FALSE, stringsAsFactors = FALSE)
  # model-independent comparisons (PRS vs EAU, count vs binary) repeat for every model; keep one
  is_model_row <- grepl("(", out$`Definition A`, fixed = TRUE) |
                  grepl("(", out$`Definition B`, fixed = TRUE)
  keep <- is_model_row |
          !duplicated(paste(out$`Starting event`, out$Recurrence,
                            out$`Definition A`, out$`Definition B`))
  n_drop <- sum(!keep)
  out <- out[keep, , drop = FALSE]
  if (n_drop) vlog("per-event table: collapsed ", n_drop,
                   " duplicate model-independent comparison(s)", level = "ok")
  out <- out[order(out$`Starting event`, out$Recurrence, out$`Definition A`), ]
  utils::write.csv(out, file.path(cfg$OUT_DIR, "eau_comparison_per_event.csv"),
                   row.names = FALSE)
  vlog("per-event comparison table: ", nrow(out), " pairwise test(s) across ",
       dplyr::n_distinct(out$`Starting event`), " starting event(s)", level = "ok")
  out
}
