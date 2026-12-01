# prs_recurrence_summary(): clinically readable recurrence metrics for ONE polygenic
# score in ONE target sample.
#
# The same function is used in aou/notebooks/10_prs_recurrence_by_ancestry.ipynb and
# 13_spare_split_prs.ipynb, and by 04_prognostic_accuracy_with_prs.Rmd (Section H), so
# the biobanks are analysed identically.
#
#   iv    one row per inter-event interval: IID, tstart, tstop (years since the index
#         stone), event (0/1), stratum (event number), anc (ancestry label; a single
#         value for a one-ancestry sample), prs (the raw score) and the null-model
#         covariates
#   covs  null-model terms
#
# The score is standardised WITHIN ancestry, and every cut-off (top 25%, top 10%,
# bottom / top 20%) is a within-ancestry percentile, so a pooled sample is split by
# score rather than by ancestry.
#   any-event  gap-time Cox over all transitions, no event-number strata, robust SE
#              clustered on participant: HR per SD, top 25% vs the rest, top 10% vs
#              the rest
#   PWP-GT     the same model stratified by event number: HR per SD, and the change
#              in Harrell's C (pairs within event number) over the null model, with a
#              participant bootstrap CI (models held fixed)
#   MCF        Nelson-Aalen mean cumulative number of recurrences for the bottom 20%,
#              middle 60% and top 20%, to mcf_h years. A curve stops where fewer than
#              min_n remain at risk, and a group under min_n is dropped (All of Us
#              small-cell rule); the curve column is `prs_group`
# Returns list(row = one-row data frame, mcf = curve points), or NULL if too few events.
prs_recurrence_summary <- function(iv, covs, B = 200L, seed = 1L, mcf_h = 10, min_n = 20L) {
  need <- c("IID", "tstart", "tstop", "event", "stratum", "anc", "prs", covs)
  iv <- as.data.frame(iv)[, need]
  iv <- iv[stats::complete.cases(iv) & iv$tstop > iv$tstart, , drop = FALSE]
  iv$IID <- as.character(iv$IID); iv$anc <- as.character(iv$anc)
  if (sum(iv$event) < min_n) return(NULL)

  # ---- within-ancestry z-score and percentiles (one row per participant) ----
  per <- iv[!duplicated(iv$IID), c("IID", "anc", "prs")]
  per <- do.call(rbind, lapply(split(per, per$anc), function(p) {
    s <- stats::sd(p$prs)
    p$z <- if (is.finite(s) && s > 0) (p$prs - mean(p$prs)) / s else 0
    p$q <- (rank(p$prs, ties.method = "average") - 0.5) / nrow(p)
    p }))
  if (length(unique(per$z)) < 2) return(NULL)
  per$top25 <- as.integer(per$q >= 0.75)
  per$top10 <- as.integer(per$q >= 0.90)
  per$grp   <- factor(ifelse(per$q < 0.2, "Bottom 20%", ifelse(per$q >= 0.8, "Top 20%", "Middle 60%")),
                      levels = c("Bottom 20%", "Middle 60%", "Top 20%"))
  iv <- merge(iv, per[, c("IID", "z", "top25", "top10", "grp")], by = "IID")
  iv <- iv[order(iv$IID, iv$tstart), , drop = FALSE]
  iv$gap <- iv$tstop - iv$tstart
  covs <- covs[vapply(covs, function(v) length(unique(iv[[v]])) > 1, logical(1))]

  # ---- Cox models ----
  .f   <- function(rhs) stats::as.formula(paste("survival::Surv(gap, event) ~",
                                               paste(c(covs, rhs), collapse = " + ")))
  .cox <- function(f) tryCatch(survival::coxph(f, data = iv, ties = "breslow"), error = function(e) NULL)
  .hr  <- function(m, term) {
    if (is.null(m)) return(rep(NA_real_, 4)); s <- summary(m)
    c(s$conf.int[term, "exp(coef)"], s$conf.int[term, "lower .95"], s$conf.int[term, "upper .95"],
      s$coefficients[term, ncol(s$coefficients)])                     # robust p
  }
  a_sd <- .hr(.cox(.f(c("z", "cluster(IID)"))), "z")
  a_25 <- .hr(.cox(.f(c("top25", "cluster(IID)"))), "top25")
  a_10 <- .hr(.cox(.f(c("top10", "cluster(IID)"))), "top10")
  m0 <- .cox(.f("strata(stratum)"))
  m1 <- .cox(.f(c("z", "strata(stratum)", "cluster(IID)")))
  p_sd <- .hr(m1, "z")

  # ---- change in Harrell's C (within event number), participant bootstrap ----
  .cs <- function(g, e, s, lp) {
    if (length(unique(lp)) < 2) return(0.5)
    tryCatch(unname(survival::concordance(survival::Surv(g, e) ~ lp + strata(s), reverse = TRUE)$concordance),
             error = function(err) NA_real_)
  }
  C0 <- C1 <- NA_real_; dci <- c(NA_real_, NA_real_)
  if (!is.null(m0) && !is.null(m1)) {
    lp0 <- if (length(m0$linear.predictors) == nrow(iv)) m0$linear.predictors else rep(0, nrow(iv))
    lp1 <- m1$linear.predictors
    C0 <- .cs(iv$gap, iv$event, iv$stratum, lp0); C1 <- .cs(iv$gap, iv$event, iv$stratum, lp1)
    idx <- split(seq_len(nrow(iv)), iv$IID); set.seed(seed)
    bs <- vapply(seq_len(B), function(b) {
      i <- unlist(idx[sample.int(length(idx), length(idx), replace = TRUE)], use.names = FALSE)
      .cs(iv$gap[i], iv$event[i], iv$stratum[i], lp1[i]) - .cs(iv$gap[i], iv$event[i], iv$stratum[i], lp0[i])
    }, numeric(1))
    bs <- bs[is.finite(bs)]
    if (length(bs) >= 50) dci <- unname(stats::quantile(bs, c(0.025, 0.975)))
  }

  # ---- Nelson-Aalen mean cumulative function by bottom 20% / middle 60% / top 20% ----
  n_grp <- table(per$grp)
  mcf <- NULL
  fit <- tryCatch(survival::survfit(survival::Surv(tstart, tstop, event) ~ grp, data = iv, id = IID),
                  error = function(e) NULL)
  if (!is.null(fit) && !is.null(fit$strata)) {
    g  <- rep(sub("^grp=", "", names(fit$strata)), fit$strata)
    ch <- if (!is.null(fit$cumhaz)) fit$cumhaz else -log(pmax(fit$surv, 1e-12))
    se <- if (!is.null(fit$std.chaz)) fit$std.chaz else rep(NA_real_, length(ch))
    raw <- data.frame(group = g, time = fit$time, n_risk = fit$n.risk, est = ch,
                      lo = pmax(0, ch - 1.96 * se), hi = ch + 1.96 * se)
    # step curve read off a fixed 0.05-year grid: no individual event times leave
    grid <- seq(0, mcf_h, by = 0.05)
    mcf <- do.call(rbind, lapply(names(n_grp)[n_grp >= min_n], function(k) {
      r <- raw[raw$group == k & raw$n_risk >= min_n, , drop = FALSE]
      if (!nrow(r)) return(NULL)
      gk <- grid[grid <= max(r$time)]
      j  <- findInterval(gk, r$time)                     # 0 = before the first event
      data.frame(prs_group = k, time = gk, est = ifelse(j == 0, 0, r$est[pmax(j, 1)]),
                 lo = ifelse(j == 0, 0, r$lo[pmax(j, 1)]), hi = ifelse(j == 0, 0, r$hi[pmax(j, 1)]),
                 n_group = as.integer(n_grp[[k]]))
    }))
    if (!is.null(mcf)) mcf$prs_group <- factor(mcf$prs_group, levels = levels(per$grp))
  }

  row <- data.frame(
    N = nrow(per), intervals = nrow(iv), events = sum(iv$event),
    n_top25 = sum(per$top25), n_top10 = sum(per$top10),
    HR_any_sd = a_sd[1], HR_any_sd_lo = a_sd[2], HR_any_sd_hi = a_sd[3], P_any_sd = a_sd[4],
    HR_top25 = a_25[1], HR_top25_lo = a_25[2], HR_top25_hi = a_25[3], P_top25 = a_25[4],
    HR_top10 = a_10[1], HR_top10_lo = a_10[2], HR_top10_hi = a_10[3], P_top10 = a_10[4],
    HR_pwp_sd = p_sd[1], HR_pwp_sd_lo = p_sd[2], HR_pwp_sd_hi = p_sd[3], P_pwp_sd = p_sd[4],
    C_null = C0, C_prs = C1, dC = C1 - C0, dC_lo = dci[1], dC_hi = dci[2], B = B, row.names = NULL)
  list(row = row, mcf = mcf)
}

# ---- figures, shared by the same three places ---------------------------------------
# d: rows of prs_recurrence_summary() plus `role` (weights source: facet rows), `target`
# (colour; a factor whose first level is drawn at the bottom) and `method` (C+T or
# LDpred2: shape). Every point is labelled with its estimate and 95% CI.
PRS_SUM_METRICS <- list(
  HR_any_sd = list(lab = "Any-event HR per SD",                 log = TRUE),
  HR_top25  = list(lab = "Any-event HR, top 25% vs the rest",   log = TRUE),
  HR_top10  = list(lab = "Any-event HR, top 10% vs the rest",   log = TRUE),
  HR_pwp_sd = list(lab = "PWP-GT HR per SD",                    log = TRUE),
  dC        = list(lab = "Change in Harrell's C (PWP-GT)",      log = FALSE))
prs_summary_forest <- function(d, tgt_col, metrics = names(PRS_SUM_METRICS)) {
  d$method <- factor(d$method, levels = intersect(c("C+T", "LDpred2"), unique(d$method)))
  pd <- ggplot2::position_dodge(width = 0.65)
  pl <- lapply(seq_along(metrics), function(i) {
    m <- metrics[i]; mt <- PRS_SUM_METRICS[[m]]; lo <- paste0(m, "_lo"); hi <- paste0(m, "_hi")
    dd <- d[is.finite(d[[m]]), , drop = FALSE]
    dd$lab <- if (mt$log) sprintf("%.2f (%.2f-%.2f)", dd[[m]], dd[[lo]], dd[[hi]]) else
                          sprintf("%+.3f (%.3f to %.3f)", dd[[m]], dd[[lo]], dd[[hi]])
    p <- ggplot2::ggplot(dd, ggplot2::aes(.data[[m]], target, colour = target, shape = method, group = method)) +
      ggplot2::geom_vline(xintercept = if (mt$log) 1 else 0, linetype = "dashed", colour = "grey40") +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = .data[[lo]], xmax = .data[[hi]]), width = 0.3,
                             orientation = "y", position = pd, na.rm = TRUE) +
      ggplot2::geom_point(ggplot2::aes(fill = target), size = 2.4, colour = "grey15", position = pd) +
      ggplot2::geom_text(ggplot2::aes(x = .data[[hi]], label = lab), hjust = -0.08, size = 2.2, colour = "grey20",
                         position = pd, show.legend = FALSE, na.rm = TRUE) +
      ggplot2::facet_grid(role ~ ., scales = "free_y", space = "free_y",
                          labeller = ggplot2::labeller(role = ggplot2::label_wrap_gen(14))) +
      ggplot2::scale_colour_manual(values = tgt_col, aesthetics = c("colour", "fill"), breaks = names(tgt_col),
                                   name = "Target", drop = TRUE) +
      ggplot2::scale_shape_manual(values = c(`C+T` = 21, LDpred2 = 23), name = NULL, drop = TRUE) +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(shape = 21, colour = "grey15", size = 2.6)),
                      shape = ggplot2::guide_legend(override.aes = list(fill = "grey60"))) +
      ggplot2::labs(x = mt$lab, y = NULL) +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                     strip.background = ggplot2::element_rect(fill = "grey95"),
                     strip.text.y = ggplot2::element_text(angle = 0, face = "bold"))
    p <- p + if (mt$log) ggplot2::scale_x_log10(expand = ggplot2::expansion(mult = c(0.05, 0.9))) else
                         ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.9)))
    if (i > 1) p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
    if (i < length(metrics)) p <- p + ggplot2::theme(strip.text.y = ggplot2::element_blank(),
                                                     strip.background = ggplot2::element_blank())
    p
  })
  patchwork::wrap_plots(pl, nrow = 1) + patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}
# m: curve points of prs_recurrence_summary() plus `panel_row` (facet rows) and `target`
# (facet columns).
prs_summary_mcf <- function(m, mcf_h = 10) {
  ggplot2::ggplot(m, ggplot2::aes(time, est, colour = prs_group, fill = prs_group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
    ggplot2::geom_step(linewidth = 0.7) +
    ggplot2::facet_grid(panel_row ~ target, labeller = ggplot2::labeller(panel_row = ggplot2::label_wrap_gen(18))) +
    ggplot2::scale_colour_manual(values = c(`Bottom 20%` = "#4575b4", `Middle 60%` = "grey45", `Top 20%` = "#d73027"),
                                 aesthetics = c("colour", "fill"), name = "PRS") +
    ggplot2::coord_cartesian(xlim = c(0, mcf_h)) +
    ggplot2::scale_x_continuous(breaks = seq(0, mcf_h, 2)) +
    ggplot2::labs(x = "Years since the index stone", y = "Mean cumulative number of recurrences") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "grey95"),
                   strip.text.y = ggplot2::element_text(angle = 0, face = "bold"))
}
