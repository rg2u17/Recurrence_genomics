## =============================================================================
## ml_25_primary.R — primary analysis (delta-C of each recurrent-event model over
## an EAU-only PWP gap-time reference; gap-time Harrell's C at 5 years, paired
## participant-clustered bootstrap, Holm) and two-threshold risk groups (rule-out
## and rule-in cuts frozen on validation) against a single Youden cut on test.
## Inputs: registry, clean_df, ag_df. Outputs: 25_*.csv in cfg$CACHE_DIR, figures in cfg$OUT_DIR.
## =============================================================================

.p_boot <- function(d) {                       # two-sided bootstrap p for H0: delta = 0
  d <- d[is.finite(d)]; if (length(d) < 50L) return(NA_real_)
  min(1, 2 * min(mean(d <= 0), mean(d >= 0)) + 1 / length(d))
}

## Scores for one recurrent-event cell on a split, aligned to interval rows.
.ag_scores <- function(entry, clean_df, ag_df, split = c("test", "validation")) {
  split <- match.arg(split)
  cell <- load_cell(entry, clean_df, ag_df)
  idx  <- if (split == "test") cell$splits$test_idx else cell$splits$val_idx
  pp   <- cell$recipe$transform(cell$res$recipe_state, cell$df[idx, , drop = FALSE],
                                in_training = FALSE)
  pr   <- tryCatch(as.numeric(cell$res$final_fit$predict_risk(pp)),
                   error = function(e) rep(NA_real_, nrow(pp)))
  list(df = pp[, intersect(c("participant_id", "from_event_num", "tstart", "tstop", "event"),
                           names(pp)), drop = FALSE],
       pred = pr, train_pids = cell$splits$train_pids)
}

## EAU high risk as at each stone (grid, events 1-4; the 4th carried on), joined onto any
## frame with participant_id + from_event_num; falls back to the index-event flag. The
## same rule as .eau_reference_lp(), exposed for the decision curves.
.eau_at_stone <- function(d, clean_df) {
  g <- .grid_outcomes()
  eau <- if (!is.null(g) && all(c("participant_id", "from_event", "eau_high") %in% names(g)))
    dplyr::distinct(dplyr::transmute(g, participant_id = as.character(participant_id),
                                     .k = as.integer(from_event), eau_high = as.integer(eau_high)),
                    participant_id, .k, .keep_all = TRUE) else NULL
  d <- dplyr::mutate(dplyr::select(d, -dplyr::any_of("eau_high")),
                     participant_id = as.character(participant_id),
                     .k = pmin(pmax(as.integer(from_event_num), 1L), 4L))
  if (!is.null(eau)) d <- dplyr::left_join(d, eau, by = c("participant_id", ".k"))
  if (is.null(eau) || all(is.na(d$eau_high)))
    d <- dplyr::left_join(dplyr::select(d, -dplyr::any_of("eau_high")),
                          dplyr::distinct(dplyr::transmute(clean_df,
                            participant_id = as.character(participant_id),
                            eau_high = as.integer(eau_high)), participant_id, .keep_all = TRUE),
                          by = "participant_id")
  dplyr::select(d, -".k")
}

## EAU-only PWP gap-time reference: fitted on train_pids, linear predictor for `rows`.
## EAU high risk is taken as at each stone (grid, events 1-4; the 4th carried on).
.eau_reference_lp <- function(train_pids, rows, clean_df, ag_df) {
  g <- .grid_outcomes()
  eau <- if (!is.null(g) && all(c("participant_id", "from_event", "eau_high") %in% names(g)))
    dplyr::distinct(dplyr::transmute(g, participant_id = as.character(participant_id),
                                     .k = as.integer(from_event), eau_high = as.integer(eau_high)),
                    participant_id, .k, .keep_all = TRUE) else NULL
  add <- function(d) {
    d <- dplyr::mutate(d, participant_id = as.character(participant_id),
                       .k = pmin(pmax(as.integer(from_event_num), 1L), 4L))
    if (!is.null(eau)) d <- dplyr::left_join(d, eau, by = c("participant_id", ".k"))
    if (is.null(eau) || all(is.na(d$eau_high)))     # fall back to the index-event flag
      d <- dplyr::left_join(dplyr::select(d, -dplyr::any_of("eau_high")),
                            dplyr::distinct(dplyr::transmute(clean_df,
                              participant_id = as.character(participant_id),
                              eau_high = as.integer(eau_high)), participant_id, .keep_all = TRUE),
                            by = "participant_id")
    d$.gap <- pmax(d$tstop - d$tstart, 1e-6); d
  }
  tr <- add(dplyr::filter(dplyr::mutate(ag_df, participant_id = as.character(participant_id)),
                          participant_id %in% as.character(train_pids)))
  fit <- survival::coxph(survival::Surv(.gap, event) ~ eau_high + strata(from_event_num) +
                           cluster(participant_id), data = tr, ties = "breslow", robust = TRUE)
  nd <- add(rows)
  as.numeric(stats::predict(fit, newdata = nd, type = "lp"))
}

## ---- PRIMARY: delta-C of each recurrent-event model vs EAU-only PWP-GT ------------
primary_delta_cindex <- function(registry, clean_df, ag_df, keys = NULL,
                                 primary_key = "pwp_gt_all_portable_prs_ag", B = cfg$B_BOOT) {
  ag_keys <- names(registry)[vapply(registry, function(e) !identical(e$kind, "binary") &&
                                      identical(e$outcome, "ag"), logical(1))]
  if (!is.null(keys)) ag_keys <- intersect(ag_keys, keys)
  rows <- list()
  for (k in ag_keys) {
    vlog("primary dC: ", k)
    s <- tryCatch(.ag_scores(registry[[k]], clean_df, ag_df, "test"), error = function(e) NULL)
    if (is.null(s) || !any(is.finite(s$pred))) next
    ok <- is.finite(s$pred); d <- s$df[ok, , drop = FALSE]; pm <- s$pred[ok]
    pr <- tryCatch(.eau_reference_lp(s$train_pids, d, clean_df, ag_df), error = function(e) NULL)
    if (is.null(pr)) next
    keep <- is.finite(pr); d <- d[keep, , drop = FALSE]; pm <- pm[keep]; pr <- pr[keep]
    cm <- cindex_5y(d, pm); cr <- cindex_5y(d, pr)
    idx <- split(seq_len(nrow(d)), as.character(d$participant_id)); n <- length(idx)
    set.seed(cfg$SEED)
    bt <- t(vapply(seq_len(B), function(b) {
      r <- unlist(idx[sample.int(n, n, replace = TRUE)], use.names = FALSE)
      dd <- d[r, , drop = FALSE]; c(cindex_5y(dd, pm[r]), cindex_5y(dd, pr[r]))
    }, numeric(2)))
    dl <- bt[, 1] - bt[, 2]
    q  <- function(x) unname(stats::quantile(x, c(.025, .975), na.rm = TRUE))
    rows[[k]] <- tibble::tibble(
      key = k, model = registry[[k]]$model, label = registry[[k]]$label,
      primary = identical(k, primary_key),
      n_participants = n, n_intervals = nrow(d), n_events = sum(d$event == 1L, na.rm = TRUE),
      C_model = cm, C_model_lo = q(bt[, 1])[1], C_model_hi = q(bt[, 1])[2],
      C_eau = cr, C_eau_lo = q(bt[, 2])[1], C_eau_hi = q(bt[, 2])[2],
      delta_C = cm - cr, delta_lo = q(dl)[1], delta_hi = q(dl)[2], p = .p_boot(dl))
  }
  out <- dplyr::bind_rows(rows)
  if (!nrow(out)) return(out)
  # the pre-specified primary model is tested on its own; Holm across the others
  out$p_holm <- out$p
  sec <- !out$primary
  if (any(sec)) out$p_holm[sec] <- stats::p.adjust(out$p[sec], "holm")
  out <- dplyr::arrange(out, dplyr::desc(primary), dplyr::desc(delta_C))
  data.table::fwrite(out, file.path(cfg$CACHE_DIR, "25_primary_delta_cindex.csv"))
  out
}

primary_delta_plot <- function(pdc) {
  if (is.null(pdc) || !nrow(pdc)) return(invisible(NULL))
  d <- pdc |> dplyr::mutate(
    lab = sprintf("%s%s (%s)", ifelse(primary, "PRIMARY: ", ""), model, label),
    lab = factor(lab, levels = rev(lab)),
    txt = sprintf("C %.3f vs %.3f | p%s %s", C_model, C_eau,
                  ifelse(primary, "", " (Holm)"),
                  ifelse(p_holm < 0.001, "<0.001", sprintf("%.3f", p_holm))))
  p <- ggplot2::ggplot(d, ggplot2::aes(delta_C, lab, colour = primary)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = delta_lo, xmax = delta_hi), height = 0.25) +
    ggplot2::geom_point(size = 2.4) +
    ggplot2::geom_text(ggplot2::aes(x = max(delta_hi, na.rm = TRUE), label = txt),
                       hjust = 0, nudge_x = 0.005, size = 3, colour = "grey20") +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "#2166ac"), guide = "none") +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = "Improvement in C-index over EAU-only PWP-GT (5-year, stratified by event number)",
                  y = NULL, title = "Primary outcome: recurrent-event discrimination vs EAU",
                  subtitle = "Test split; paired participant-clustered bootstrap 95% CI") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(plot.margin = ggplot2::margin(5, 170, 5, 5))
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "primary_delta_cindex.pdf"), p, width = 11,
                  height = 1.2 + 0.32 * nrow(d))
  p
}

## ---- RISK GROUPS: two cut-offs vs Youden on the primary recurrent-event model -------
## >= 1 further event within H years of each interval's start, with IPCW weights
## (reverse KM of censoring per event-number stratum, events beyond the 4th pooled).
.interval_labels <- function(d, H = cfg$FOLLOW_UP_YRS) {
  gap <- d$tstop - d$tstart
  tk  <- ifelse(d$event == 1L, gap, NA_real_)
  adm <- ifelse(d$event == 1L, Inf, gap)          # an event interval is not censored
  st  <- pmin(as.integer(d$from_event_num), 4L)
  y <- rep(NA_integer_, nrow(d)); w <- rep(0, nrow(d))
  for (s in unique(st)) {
    i <- which(st == s)
    r <- .label_ipcw(tk[i], adm[i], rep(NA_real_, length(i)), H = H, handling = "censor")
    y[i] <- r$label; w[i] <- r$w
  }
  list(y = y, w = w)
}

two_threshold_groups <- function(registry, clean_df, ag_df, holdout_all,
                                 key = NULL, B = cfg$B_BOOT,
                                 pts = seq(0.02, 0.60, by = 0.01)) {
  if (is.null(key)) {                            # winning PORTABLE recurrent-event cell
    hv <- holdout_all |>
      dplyr::filter(split == "validation", test_cohort == "UKB (MA PRS)", metric == "Cindex_5y",
                    outcome == "ag", label %in% c("all_portable", "all_portable_prs"), is.finite(value)) |>
      dplyr::slice_max(value, n = 1, with_ties = FALSE)
    key <- paste(hv$model, hv$label, "ag", sep = "_")
    if (!key %in% names(registry)) key <- names(registry)[grepl(paste0("^", hv$model, "_", hv$label, "_ag$"), names(registry))][1]
  }
  vlog("risk groups: primary recurrent-event model = ", key, level = "ok")
  ent <- registry[[key]]
  va <- .ag_scores(ent, clean_df, ag_df, "validation")
  te <- .ag_scores(ent, clean_df, ag_df, "test")
  lv <- .interval_labels(va$df); lt <- .interval_labels(te$df)
  op <- derive_operating_points(va$pred, lv$y, lv$w)       # frozen on VALIDATION
  if (is.null(op)) stop("could not derive cut-offs on the validation split")
  t_low <- op$rule_out; t_high <- op$rule_in; t_you <- op$balanced
  if (t_low >= t_high) vlog("risk groups: rule-out cut >= rule-in cut -- no intermediate tier", level = "warn")
  ok <- is.finite(te$pred) & !is.na(lt$y) & lt$w > 0
  d  <- te$df[ok, , drop = FALSE]; p <- te$pred[ok]; y <- lt$y[ok]; w <- lt$w[ok]
  pid <- as.character(d$participant_id)

  stats_of <- function(r) {                      # r = row indices of a (re)sample
    pr <- p[r]; yy <- y[r]; ww <- w[r]
    rate <- function(s) if (sum(ww[s]) > 0) sum(ww[s] * yy[s]) / sum(ww[s]) else NA_real_
    low <- pr < t_low; high <- pr >= t_high; ylo <- pr < t_you; yhi <- !ylo
    c(npv_two = 1 - rate(low), npv_you = 1 - rate(ylo),
      ppv_two = rate(high),    ppv_you = rate(yhi),
      rd_two = rate(high) - rate(low), rd_you = rate(yhi) - rate(ylo),
      pct_low = 100 * sum(ww[low]) / sum(ww), pct_int = 100 * sum(ww[!low & !high]) / sum(ww),
      pct_high = 100 * sum(ww[high]) / sum(ww), pct_you_low = 100 * sum(ww[ylo]) / sum(ww))
  }
  est <- stats_of(seq_along(p))
  idx <- split(seq_along(pid), pid); n <- length(idx)
  set.seed(cfg$SEED)
  bt <- t(vapply(seq_len(B), function(b)
    stats_of(unlist(idx[sample.int(n, n, replace = TRUE)], use.names = FALSE)), numeric(length(est))))
  q <- function(x) unname(stats::quantile(x, c(.025, .975), na.rm = TRUE))
  cmp <- function(a, b, what) {
    dd <- bt[, a] - bt[, b]
    tibble::tibble(comparison = what, two_threshold = est[[a]], youden = est[[b]],
                   two_lo = q(bt[, a])[1], two_hi = q(bt[, a])[2],
                   you_lo = q(bt[, b])[1], you_hi = q(bt[, b])[2],
                   difference = est[[a]] - est[[b]], diff_lo = q(dd)[1], diff_hi = q(dd)[2],
                   p = .p_boot(dd))
  }
  res <- dplyr::bind_rows(
    cmp("npv_two", "npv_you", "NPV of the low-risk group (1 - 5-year recurrence)"),
    cmp("ppv_two", "ppv_you", "PPV of the high-risk group (5-year recurrence)"),
    cmp("rd_two",  "rd_you",  "5-year recurrence, high minus low (separation)"))
  res$model <- key

  # hazard ratios, high vs low, PWP-GT style (stratified by event number, clustered)
  hr <- function(grp) {
    dd <- data.frame(gap = pmax(d$tstop - d$tstart, 1e-6), event = d$event,
                     st = pmin(as.integer(d$from_event_num), 4L), pid = pid, g = grp)
    dd <- dd[!is.na(dd$g), ]
    f <- tryCatch(survival::coxph(survival::Surv(gap, event) ~ g + strata(st) + cluster(pid),
                                  data = dd, robust = TRUE), error = function(e) NULL)
    if (is.null(f)) return(c(NA, NA, NA))
    s <- summary(f)$conf.int; unname(s[1, c(1, 3, 4)])
  }
  g_two <- ifelse(p < t_low, 0L, ifelse(p >= t_high, 1L, NA_integer_))
  g_you <- as.integer(p >= t_you)
  hrs <- rbind(two_threshold = hr(g_two), youden = hr(g_you))

  # decision curves: follow up everyone NOT in the low group (two-threshold = cut at
  # t_low; Youden = cut at t_you), vs follow-up all / none; IPCW-weighted
  prev <- sum(w * y) / sum(w)
  dca <- dplyr::bind_rows(
    tibble::tibble(pt = pts, nb = .net_benefit(as.numeric(p >= t_low), y, pts, w),
                   strategy = "Discharge low tier (rule-out cut)"),
    tibble::tibble(pt = pts, nb = .net_benefit(as.numeric(p >= t_you), y, pts, w),
                   strategy = "Discharge below Youden cut"),
    tibble::tibble(pt = pts, nb = prev - (1 - prev) * pts / (1 - pts), strategy = "Follow up all"),
    tibble::tibble(pt = pts, nb = 0, strategy = "Follow up none"),
    .eau_dca_rows(d, y, w, pts, clean_df))

  cuts <- tibble::tibble(model = key, rule_out_cut = t_low, rule_in_cut = t_high, youden_cut = t_you,
                         sens_target = cfg$RULEOUT_MIN_SENS %||% 0.90,
                         spec_target = cfg$RULEIN_MIN_SPEC %||% 0.90,
                         pct_low = est[["pct_low"]], pct_intermediate = est[["pct_int"]],
                         pct_high = est[["pct_high"]], pct_youden_low = est[["pct_you_low"]],
                         hr_two = hrs["two_threshold", 1], hr_two_lo = hrs["two_threshold", 2],
                         hr_two_hi = hrs["two_threshold", 3], hr_youden = hrs["youden", 1],
                         hr_youden_lo = hrs["youden", 2], hr_youden_hi = hrs["youden", 3],
                         n_participants = n, n_intervals = length(p))
  data.table::fwrite(res,  file.path(cfg$CACHE_DIR, "25_two_vs_one_cut.csv"))
  data.table::fwrite(cuts, file.path(cfg$CACHE_DIR, "25_two_threshold_cuts.csv"))
  data.table::fwrite(dca,  file.path(cfg$CACHE_DIR, "25_two_vs_one_cut_dca.csv"))
  list(comparison = res, cuts = cuts, dca = dca)
}

## EAU comparators for a decision curve on interval rows `d` (participant_id,
## from_event_num) with labels y and weights w: EAU high risk at that stone, and EAU
## high risk or >= 2 stones.
.eau_dca_rows <- function(d, y, w, pts, clean_df) {
  e <- .eau_at_stone(d, clean_df)
  if (all(is.na(e$eau_high))) { vlog("DCA: no EAU flag for these rows", level = "warn"); return(NULL) }
  dplyr::bind_rows(
    tibble::tibble(pt = pts, nb = .net_benefit(as.numeric(e$eau_high), y, pts, w),
                   strategy = "EAU high risk"),
    tibble::tibble(pt = pts, nb = .net_benefit(as.numeric(pmax(e$eau_high,
                     as.integer(as.integer(e$from_event_num) >= 2L), na.rm = TRUE)), y, pts, w),
                   strategy = "EAU high risk or >= 2 stones"))
}

two_cut_dca_plot <- function(dca, model_key) {
  ymax <- max(dca$nb, na.rm = TRUE)
  p2 <- ggplot2::ggplot(dca, ggplot2::aes(pt, nb, colour = strategy, linetype = strategy)) +
    ggplot2::geom_line(linewidth = 0.8, na.rm = TRUE) +
    ggplot2::scale_linetype_manual(values = c(`Follow up all` = "dashed", `Follow up none` = "dotted",
                                              `EAU high risk` = "solid",
                                              `EAU high risk or >= 2 stones` = "longdash",
                                              `Discharge low tier (rule-out cut)` = "solid",
                                              `Discharge below Youden cut` = "solid")) +
    ggplot2::scale_colour_manual(values = c(`Follow up all` = "grey45", `Follow up none` = "grey20",
                                            `EAU high risk` = "#d95f02",
                                            `EAU high risk or >= 2 stones` = "#e6ab02",
                                            `Discharge low tier (rule-out cut)` = "#1b9e77",
                                            `Discharge below Youden cut` = "#7570b3")) +
    ggplot2::coord_cartesian(ylim = c(-0.05, ymax * 1.05)) +
    ggplot2::labs(x = "Threshold probability of recurrence (5 years)", y = "Net benefit (IPCW)",
                  colour = NULL, linetype = NULL,
                  title = "Decision curves: discharging the low tier vs the Youden-low group",
                  subtitle = sprintf("%s, held-out test intervals; EAU comparators on the same rows", model_key)) +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(legend.position = "bottom")
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "two_vs_one_cut_dca.pdf"), p2, width = 9, height = 5.5)
  p2
}

two_threshold_plots <- function(tt) {
  if (is.null(tt)) return(invisible(NULL))
  r <- tt$comparison |>
    tidyr::pivot_longer(c(two_threshold, youden), names_to = "scheme", values_to = "value") |>
    dplyr::mutate(lo = ifelse(scheme == "two_threshold", two_lo, you_lo),
                  hi = ifelse(scheme == "two_threshold", two_hi, you_hi),
                  scheme = dplyr::recode(scheme, two_threshold = "Two cut-offs (rule-out / rule-in)",
                                         youden = "Single Youden cut-off"),
                  comparison = factor(comparison, levels = unique(tt$comparison$comparison)))
  p1 <- ggplot2::ggplot(r, ggplot2::aes(scheme, value, colour = scheme)) +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = lo, ymax = hi)) +
    ggplot2::facet_wrap(~ comparison, scales = "free_y") +
    ggplot2::scale_colour_manual(values = c("#b2182b", "#2166ac"), guide = "none") +
    ggplot2::labs(x = NULL, y = "Estimate (95% CI)",
                  title = sprintf("Two cut-offs vs Youden: %s", tt$cuts$model),
                  subtitle = sprintf("Low %.0f%% | intermediate %.0f%% | high %.0f%% of intervals (Youden low: %.0f%%). HR high vs low: %.2f vs %.2f",
                                     tt$cuts$pct_low, tt$cuts$pct_intermediate, tt$cuts$pct_high,
                                     tt$cuts$pct_youden_low, tt$cuts$hr_two, tt$cuts$hr_youden)) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 15, hjust = 1))
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "two_vs_one_cut.pdf"), p1, width = 11, height = 4.5)
  p2 <- two_cut_dca_plot(tt$dca, tt$cuts$model)
  list(p1, p2)
}
