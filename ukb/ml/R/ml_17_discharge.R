## ml_17_discharge.R: the binary models evaluated as an early-discharge rule: discharge yield,
## recurrence among the discharged against the baseline rate, three-tier schemes and MCF by tier.
## Inputs: held-out predictions, counting-process intervals, frozen cut-offs (optional).
## Outputs: cfg$OUT_DIR/discharge_*.csv/pdf, three_tier_policy.csv, mcf_by_tier*.csv/pdf.

.DISCHARGE_SENS <- c(0.80, 0.85, 0.90, 0.95)

# Highest threshold meeting a required sensitivity; scores below it are discharged.
.discharge_at <- function(pred, y, min_sens) {
  ok <- is.finite(pred) & !is.na(y); p <- pred[ok]; a <- as.integer(y[ok])
  if (length(unique(a)) < 2L || length(p) < 50L) return(NULL)
  thr <- sort(unique(p))
  npos <- sum(a == 1L)
  # sens(t) = P(pred >= t | recur): retained recurrers
  sens <- vapply(thr, function(t) sum(p >= t & a == 1L) / npos, numeric(1))
  keep <- which(sens >= min_sens)
  if (!length(keep)) return(NULL)
  t <- thr[keep[which.max(thr[keep])]]        # highest threshold meeting the constraint
  low <- p < t
  n_dis <- sum(low)
  if (!n_dis) return(NULL)
  data.frame(
    min_sens        = min_sens,
    threshold       = t,
    n              = length(p),
    baseline_pct   = 100 * mean(a == 1L),
    discharged_pct = 100 * n_dis / length(p),
    recur_pct      = 100 * mean(a[low] == 1L),          # = 1 - NPV
    sens_achieved  = 100 * sum(p >= t & a == 1L) / npos,
    n_discharged   = n_dis,
    n_missed       = sum(a[low] == 1L))
}

## ---- fixed acceptable recurrence rate, maximise yield ---------------------
# Largest low-risk group whose observed recurrence rate stays at or below max_recur
# (an NPV floor); NULL when no such group exists.
.discharge_at_npv <- function(pred, y, max_recur, min_group = 30L) {
  ok <- is.finite(pred) & !is.na(y); p <- pred[ok]; a <- as.integer(y[ok])
  if (length(unique(a)) < 2L || length(p) < 50L) return(NULL)
  thr <- sort(unique(p))
  rate <- vapply(thr, function(t) { low <- p < t
    if (sum(low) < min_group) NA_real_ else mean(a[low] == 1L) }, numeric(1))
  size <- vapply(thr, function(t) sum(p < t), numeric(1))
  keep <- which(is.finite(rate) & rate <= max_recur)
  if (!length(keep)) return(NULL)                     # no safe group exists
  i <- keep[which.max(size[keep])]                    # largest group that stays safe
  t <- thr[i]; low <- p < t
  npos <- sum(a == 1L)
  data.frame(
    max_recur_pct  = 100 * max_recur,
    threshold      = t,
    n              = length(p),
    baseline_pct   = 100 * mean(a == 1L),
    discharged_pct = 100 * sum(low) / length(p),
    recur_pct      = 100 * mean(a[low] == 1L),
    sens_achieved  = 100 * sum(p >= t & a == 1L) / npos,
    n_discharged   = sum(low),
    n_missed       = sum(a[low] == 1L))
}

# Restricted by default to the starting events where discharge is a live decision (1st, 2nd).
discharge_policy <- function(preds, cohort = "UKB (MA PRS)",
                             labels = c("all_portable", "clinical"),
                             max_recur = c(0.05, 0.10, 0.15, 0.20),
                             decision_events = 1:2) {
  d <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels, kind == "binary",
                  is.finite(pred), !is.na(y))
  if ("from_event" %in% names(d))
    d <- d |> dplyr::filter(is.na(from_event) | from_event %in% decision_events)
  d <- d |> dplyr::filter(!grepl("^from_event[0-9]+_", outcome) |
                          as.integer(sub("^from_event([0-9]+)_.*", "\\1", outcome)) %in%
                            decision_events)
  if (!nrow(d)) { vlog("discharge policy: nothing in the decision-relevant strata",
                       level = "warn"); return(NULL) }
  out <- d |>
    dplyr::group_by(model, label, outcome) |>
    dplyr::group_modify(function(g, k) {
      res <- lapply(max_recur, function(x) .discharge_at_npv(g$pred, g$y, x))
      nul <- vapply(res, is.null, logical(1))
      got <- if (all(nul)) tibble::tibble() else dplyr::bind_rows(res[!nul])
      # record the tolerances for which no safe group exists
      if (any(nul))
        got <- dplyr::bind_rows(got, tibble::tibble(
          max_recur_pct = 100 * max_recur[nul], discharged_pct = 0,
          recur_pct = NA_real_, n_discharged = 0L, no_safe_group = TRUE))
      got
    }) |> dplyr::ungroup()
  if (!nrow(out)) return(NULL)
  if (!"no_safe_group" %in% names(out)) out$no_safe_group <- FALSE
  out$no_safe_group <- dplyr::coalesce(out$no_safe_group, FALSE)
  # trivial = baseline rate already within tolerance, so discharging everyone passes
  out <- out |>
    dplyr::mutate(
      trivial    = !no_safe_group & is.finite(baseline_pct) &
                   baseline_pct <= max_recur_pct,
      risk_ratio = recur_pct / baseline_pct,
      informative = !no_safe_group & !trivial & is.finite(risk_ratio) &
                    risk_ratio < 0.75)
  n_triv <- sum(out$trivial, na.rm = TRUE)
  if (n_triv)
    vlog("discharge policy: ", n_triv, " row(s) satisfied only because the ",
         "baseline rate is already below the acceptable rate -- discharging ",
         "everyone would pass, so the model adds nothing there", level = "warn")
  utils::write.csv(out, file.path(cfg$OUT_DIR, "discharge_policy.csv"), row.names = FALSE)
  vlog("discharge policy: ", sum(out$informative, na.rm = TRUE),
       " informative of ", nrow(out), " (model x acceptable-risk) combinations; ",
       sum(out$no_safe_group), " had no safe group, ", n_triv, " were trivial",
       level = "ok")
  out
}

## ---- yield/safety table across models, outcomes and sensitivity targets ------
discharge_yield <- function(preds, cohort = "UKB (MA PRS)",
                            labels = c("all_portable", "clinical"),
                            sens_targets = .DISCHARGE_SENS) {
  d <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels, kind == "binary",
                  is.finite(pred), !is.na(y))
  if (!nrow(d)) { vlog("discharge: no eligible predictions", level = "warn"); return(NULL) }

  out <- d |>
    dplyr::group_by(model, label, outcome) |>
    dplyr::group_modify(function(g, k) {
      res <- lapply(sens_targets, function(s) .discharge_at(g$pred, g$y, s))
      res <- res[!vapply(res, is.null, logical(1))]
      if (!length(res)) return(tibble::tibble())
      dplyr::bind_rows(res)
    }) |>
    dplyr::ungroup()
  if (!nrow(out)) return(NULL)

  # recurrence among the discharged relative to the baseline rate (>= 1: no gain)
  out <- out |>
    dplyr::mutate(risk_ratio = recur_pct / baseline_pct,
                  useful = risk_ratio < 0.75)
  utils::write.csv(out, file.path(cfg$OUT_DIR, "discharge_yield.csv"), row.names = FALSE)
  vlog("discharge yield: ", nrow(out), " rows; ",
       sum(out$useful, na.rm = TRUE), " reach a risk ratio < 0.75", level = "ok")
  out
}

## ---- the yield/safety frontier ----------------------------------------------
# Share discharged against recurrence among the discharged, with the baseline rate marked.
discharge_plot <- function(dy, sens_target = 0.90) {
  if (is.null(dy) || !nrow(dy)) return(invisible(NULL))
  suppressMessages(library(ggplot2))
  d <- dy |> dplyr::filter(abs(min_sens - sens_target) < 1e-9)
  if (!nrow(d)) return(invisible(NULL))
  d$k <- paste0(">=", sub(".*rec_def", "", d$outcome), " subsequent event(s)")
  p <- ggplot(d, aes(discharged_pct, recur_pct, colour = k)) +
    geom_abline(slope = 0, intercept = 0, linewidth = 0) +
    geom_segment(aes(x = discharged_pct, xend = discharged_pct,
                     y = baseline_pct, yend = recur_pct),
                 colour = "grey75", linewidth = 0.4) +
    geom_point(aes(y = baseline_pct), shape = 4, size = 2, colour = "grey55") +
    geom_point(size = 3) +
    ggrepel::geom_text_repel(aes(label = sub("_rec_def[0-9]+$", "", outcome)),
                             size = 2.7, max.overlaps = 20, show.legend = FALSE) +
    labs(x = "% of stone formers discharged (low risk)",
         y = "% of those discharged who recur anyway",
         colour = "Endpoint",
         title = "Early discharge: yield against safety",
         subtitle = paste0("Sensitivity constrained to >=", round(100 * sens_target),
                           "%, so at most ", round(100 * (1 - sens_target)),
                           "% of future recurrers are sent home.\n",
                           "Grey cross = baseline recurrence rate for that endpoint; ",
                           "the drop to the coloured point is what the model buys.")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top", plot.title = element_text(face = "bold"))
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "discharge_frontier.pdf"), p,
                  width = 10, height = 6.5)
  p
}

## ---- sensitivity-constraint sweep -------------------------------------------
# How much extra discharge yield is bought by tolerating more missed recurrences.
discharge_tradeoff_plot <- function(dy, outcomes = NULL) {
  if (is.null(dy) || !nrow(dy)) return(invisible(NULL))
  suppressMessages(library(ggplot2))
  d <- if (is.null(outcomes)) dy else dplyr::filter(dy, outcome %in% outcomes)
  d <- d |> dplyr::group_by(outcome, min_sens) |>
    dplyr::slice_max(discharged_pct, n = 1, with_ties = FALSE) |> dplyr::ungroup()
  p <- ggplot(d, aes(discharged_pct, risk_ratio, colour = factor(100 * min_sens))) +
    geom_hline(yintercept = 1, linetype = 2, colour = "grey40") +
    geom_hline(yintercept = 0.75, linetype = 3, colour = "#006d2c") +
    geom_point(size = 2.6) +
    facet_wrap(~ outcome, ncol = 4) +
    labs(x = "% discharged", y = "Recurrence among discharged / baseline",
         colour = "Required sensitivity (%)",
         title = "What extra discharge yield costs in missed recurrences",
         subtitle = paste0("Dashed line = no better than discharging at random; ",
                           "dotted green = a 25% relative reduction.")) +
    theme_bw(base_size = 10) + theme(legend.position = "top")
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "discharge_tradeoff.pdf"), p,
                  width = 12, height = 7)
  p
}

## ---- three-tier stratification: discharge / intermediate / investigate ------
## LOW = largest group with recurrence rate <= max_low; HIGH = largest group with rate >= min_high;
## INTERMEDIATE = everyone else. Each cut is set by its clinical tolerance, not optimised jointly.
## Flags: crossed (low cut above high cut), monotonic (rates ordered low < intermediate < high).
.three_tier <- function(pred, y, max_low, min_high, min_group = 30L, frozen = NULL) {
  ok <- is.finite(pred) & !is.na(y); p <- pred[ok]; a <- as.integer(y[ok])
  if (length(unique(a)) < 2L || length(p) < 3L * min_group) return(NULL)
  thr <- sort(unique(p))

  # LOW: largest low-risk group meeting the discharge tolerance
  lo_rate <- vapply(thr, function(t) { s <- p < t
    if (sum(s) < min_group) NA_real_ else mean(a[s] == 1L) }, numeric(1))
  lo_ok <- which(is.finite(lo_rate) & lo_rate <= max_low)
  t_low <- if (length(lo_ok)) thr[lo_ok[which.max(vapply(lo_ok,
             function(i) sum(p < thr[i]), numeric(1)))]] else NA_real_

  # HIGH: largest high-risk group still meeting the investigation yield
  hi_rate <- vapply(thr, function(t) { s <- p >= t
    if (sum(s) < min_group) NA_real_ else mean(a[s] == 1L) }, numeric(1))
  hi_ok <- which(is.finite(hi_rate) & hi_rate >= min_high)
  t_high <- if (length(hi_ok)) thr[hi_ok[which.max(vapply(hi_ok,
              function(i) sum(p >= thr[i]), numeric(1)))]] else NA_real_

  # frozen cuts, when supplied, replace the derived ones
  if (!is.null(frozen)) {
    if (!is.null(frozen$low)  && is.finite(frozen$low))  t_low  <- frozen$low
    if (!is.null(frozen$high) && is.finite(frozen$high)) t_high <- frozen$high
  }
  if (is.na(t_low) && is.na(t_high)) return(NULL)
  # crossed: both constraints hold over a shared band, which is assigned to intermediate below
  crossed <- !is.na(t_low) && !is.na(t_high) && t_low > t_high

  # a patient qualifying as both low and high risk is placed in the intermediate tier
  is_low  <- !is.na(t_low)  & p <  t_low
  is_high <- !is.na(t_high) & p >= t_high
  tier <- rep("intermediate", length(p))
  tier[is_low  & !is_high] <- "low"
  tier[is_high & !is_low]  <- "high"
  n <- length(p)
  rate <- function(lv) if (!sum(tier == lv)) NA_real_ else 100 * mean(a[tier == lv] == 1L)
  pct  <- function(lv) 100 * sum(tier == lv) / n
  r_lo <- rate("low"); r_md <- rate("intermediate"); r_hi <- rate("high")
  data.frame(
    max_low_pct = 100 * max_low, min_high_pct = 100 * min_high,
    thr_low = t_low, thr_high = t_high, n = n, baseline_pct = 100 * mean(a == 1L),
    low_pct = pct("low"), low_rate = r_lo, low_n = sum(tier == "low"),
    inter_pct = pct("intermediate"), inter_rate = r_md, inter_n = sum(tier == "intermediate"),
    high_pct = pct("high"), high_rate = r_hi, high_n = sum(tier == "high"),
    decided_pct = pct("low") + pct("high"),
    cuts_frozen = !is.null(frozen),
    crossed = crossed,
    # an empty tier does not count against monotonicity
    monotonic = {
      v <- c(r_lo, r_md, r_hi); v <- v[!is.na(v)]
      length(v) >= 2L && !is.unsorted(v)
    },
    separation = if (is.na(r_lo) || is.na(r_hi) || r_lo == 0) NA_real_ else r_hi / r_lo)
}

# `frozen`: data.frame of (model, label, outcome, tier_low, tier_high); when supplied the cuts
# are applied rather than re-derived.
three_tier_policy <- function(preds, cohort = "UKB (MA PRS)",
                              labels = c("all_portable", "clinical"),
                              max_low = 0.10, min_high = 0.60,
                              decision_events = 1:2, frozen = NULL) {
  d <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels, kind == "binary",
                  is.finite(pred), !is.na(y))
  if ("from_event" %in% names(d))
    d <- d |> dplyr::filter(is.na(from_event) | from_event %in% decision_events)
  d <- d |> dplyr::filter(!grepl("^from_event[0-9]+_", outcome) |
                          as.integer(sub("^from_event([0-9]+)_.*", "\\1", outcome)) %in%
                            decision_events)
  if (!nrow(d)) return(NULL)
  out <- d |>
    dplyr::group_by(model, label, outcome) |>
    dplyr::group_modify(function(g, k) {
      fr <- NULL
      if (!is.null(frozen)) {
        hit <- frozen[frozen$model == k$model & frozen$label == k$label &
                      frozen$outcome == k$outcome, , drop = FALSE]
        if (nrow(hit)) fr <- list(low = hit$tier_low[1], high = hit$tier_high[1])
      }
      r <- .three_tier(g$pred, g$y, max_low, min_high, frozen = fr)
      if (is.null(r)) tibble::tibble() else tibble::as_tibble(r)
    }) |>
    dplyr::ungroup()
  if (!nrow(out)) { vlog("three-tier: no workable scheme", level = "warn"); return(NULL) }
  out <- out |>
    # usable: rates correctly ordered and at least 20% of patients given a low or high call
    dplyr::mutate(usable = monotonic & is.finite(decided_pct) & decided_pct >= 20)
  utils::write.csv(out, file.path(cfg$OUT_DIR, "three_tier_policy.csv"), row.names = FALSE)
  vlog("three-tier: ", sum(out$usable, na.rm = TRUE), " usable of ", nrow(out),
       " (", sum(!out$monotonic, na.rm = TRUE), " non-monotonic, ",
       sum(out$crossed, na.rm = TRUE), " with overlapping tolerances)", level = "ok")
  out
}

## ---- Nelson-Aalen MCF by three-tier group ----------------------------------
## Mean cumulative function (all episodes) per tier, using frozen cuts when supplied.
# basis = "sens_spec": low = rule_out (sensitivity >= 0.90), high = rule_in (specificity >= 0.90),
#   which always gives three disjoint groups;
# basis = "rate": cuts from the observed-rate tolerances (max_low / min_high), as in .three_tier().
mcf_by_tier <- function(preds, ag_df, cohort = "UKB (MA PRS)",
                        labels = c("all_portable", "clinical"),
                        max_low = 0.10, min_high = 0.60,
                        decision_events = 1:2, frozen = NULL,
                        outcomes = NULL, horizon = 10,
                        basis = c("rate", "sens_spec"),
                        operating_points = NULL) {
  basis <- match.arg(basis)
  if (basis == "sens_spec" && is.null(operating_points)) {
    f <- file.path(cfg$OUT_DIR, "models_slim", "operating_points.csv")
    if (!file.exists(f)) f <- file.path(cfg$OUT_DIR, "operating_points.csv")
    if (!file.exists(f))
      stop("basis = 'sens_spec' needs operating_points.csv (rule_out / rule_in)")
    operating_points <- utils::read.csv(f)
  }
  suppressMessages({ library(survival); library(ggplot2) })
  d <- preds |>
    dplyr::filter(cohort == !!cohort, label %in% labels, kind == "binary",
                  is.finite(pred), !is.na(y))
  if ("from_event" %in% names(d))
    d <- d |> dplyr::filter(is.na(from_event) | from_event %in% decision_events)
  if (!is.null(outcomes)) d <- d |> dplyr::filter(outcome %in% outcomes)
  if (!nrow(d)) return(invisible(NULL))

  ag <- ag_df |>
    dplyr::mutate(participant_id = as.character(participant_id)) |>
    dplyr::filter(is.finite(tstart), is.finite(tstop), tstop > tstart)

  # the MCF needs a trailing censored interval per participant; warn if these appear missing
  last <- ag |> dplyr::group_by(participant_id) |>
    dplyr::filter(tstop == max(tstop)) |> dplyr::slice(1) |> dplyr::ungroup()
  pct_cens <- 100 * mean(last$event == 0, na.rm = TRUE)
  if (pct_cens < 20)
    vlog("mcf_by_tier: only ", round(pct_cens, 1), "% of participants end on a ",
         "CENSORED interval -- the AG frame may lack trailing censored rows and ",
         "the curves below will be INFLATED", level = "warn")

  mcf_of <- function(x) {
    sf <- survival::survfit(survival::Surv(tstart, tstop, event) ~ tier, data = x)
    st <- if (is.null(sf$strata)) stats::setNames(length(sf$time), "tier=all") else sf$strata
    data.frame(time = sf$time, mcf = sf$cumhaz,
               tier = rep(sub("^tier=", "", names(st)), st))
  }

  # one cell identifier, used for both grouping and filtering
  d$.cell <- if (!is.null(d$key)) as.character(d$key) else paste(d$model, d$label)

  acc <- list(); made <- character(0)
  for (oc in unique(d$outcome)) for (kk in unique(d$.cell)) {
    g <- d[d$outcome == oc & d$.cell == kk, , drop = FALSE]
    if (nrow(g) < 100L) next
    fr <- NULL
    if (!is.null(frozen) && nrow(g)) {
      # tier_cuts.csv is keyed on (key, outcome); fall back to model + label if no key column
      hit <- if (!is.null(frozen$key))
               frozen[frozen$key == kk & frozen$outcome == oc, , drop = FALSE]
             else
               frozen[frozen$outcome == oc & frozen$model == g$model[1] &
                      frozen$label == g$label[1], , drop = FALSE]
      if (nrow(hit)) {
        lo <- suppressWarnings(as.numeric(hit$tier_low[1]))
        hi <- suppressWarnings(as.numeric(hit$tier_high[1]))
        if (is.finite(lo) || is.finite(hi)) fr <- list(low = lo, high = hi)
      }
    }
    if (basis == "sens_spec") {
      op <- operating_points[operating_points$key == kk, , drop = FALSE]
      if (!nrow(op)) next
      t_low  <- suppressWarnings(as.numeric(op$rule_out[1]))
      t_high <- suppressWarnings(as.numeric(op$rule_in[1]))
      if (!is.finite(t_low) || !is.finite(t_high) || t_low >= t_high) next
    } else {
      tt <- .three_tier(g$pred, g$y, max_low, min_high, frozen = fr)
      if (is.null(tt)) next
      t_low <- tt$thr_low; t_high <- tt$thr_high
    }
    is_low  <- !is.na(t_low)  & g$pred <  t_low
    is_high <- !is.na(t_high) & g$pred >= t_high
    tier <- rep("Intermediate", nrow(g))
    tier[is_low  & !is_high] <- "Low (discharge)"
    tier[is_high & !is_low]  <- "High (investigate)"
    flag <- data.frame(participant_id = as.character(g$participant_id), tier = tier)
    x <- dplyr::inner_join(ag, flag, by = "participant_id",
                                 # every interval inherits the participant's tier
                                 relationship = "many-to-many")
    if (!nrow(x) || dplyr::n_distinct(x$tier) < 2L) next
    # participant count per tier
    nt <- tapply(flag$participant_id, flag$tier, dplyr::n_distinct)
    cur <- mcf_of(x)
    cur$n_tier <- as.integer(nt[as.character(cur$tier)])
    acc[[length(acc) + 1L]] <- cbind(cur, outcome = oc, key = kk,
                                     basis = basis, cuts_frozen = !is.null(fr))
    made <- c(made, paste(oc, kk))
  }
  if (!length(acc)) { vlog("mcf_by_tier: no tiering produced 2+ groups", level = "warn")
                      return(invisible(NULL)) }
  md <- dplyr::bind_rows(acc)
  md$tier <- factor(md$tier, levels = c("Low (discharge)", "Intermediate",
                                        "High (investigate)"))
  # basis-specific file names
  sfx <- if (basis == "sens_spec") "_sens_spec" else ""
  utils::write.csv(md, file.path(cfg$OUT_DIR, paste0("mcf_by_tier", sfx, ".csv")),
                   row.names = FALSE)

  p <- ggplot(md, aes(time, mcf, colour = tier)) +
    geom_step(linewidth = 0.85) +
    facet_wrap(~ paste(outcome, key, sep = "\n"), scales = "free_y") +
    scale_colour_manual(values = c(`Low (discharge)` = "#1b9e77",
                                   Intermediate = "#7570b3",
                                   `High (investigate)` = "#d95f02")) +
    coord_cartesian(xlim = c(0, horizon)) +
    labs(x = "Years from the index event", y = "Mean cumulative events",
         colour = NULL,
         title = "Recurrent-event burden by risk tier",
         subtitle = paste0("Nelson-Aalen mean cumulative function -- counts every ",
                           "episode, not just the first.\nCut points frozen on the ",
                           "validation split; the gap between Low and Intermediate ",
                           "is what a discharge decision rests on.")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top", plot.title = element_text(face = "bold"))
  ggplot2::ggsave(file.path(cfg$OUT_DIR, paste0("mcf_by_tier", sfx, ".pdf")), p,
                  width = 11, height = 7)
  vlog("mcf_by_tier: ", length(made), " panel(s)", level = "ok")
  p
}
