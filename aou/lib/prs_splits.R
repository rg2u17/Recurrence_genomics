# =============================================================================
# prs_splits.R -- PRS splits: effect sizes, operating characteristics and (recurrence)
# Nelson-Aalen curves for each split.
# -----------------------------------------------------------------------------
# Defines occ_splits(), rec_splits(), prs_splits_forest(), prs_splits_mcf() and helpers
# (.ps_*). Needs four_model_tables.R loaded first (.fm_z, .fm_folds, .fm_design, .fm_ci).
# Sourced from ~/ by 13_spare_split_prs and by the UK Biobank analysis; pasted into
# 09_prs_case_control (section 10a).
#
# Splits (the score is standardised and ranked WITHIN ancestry; q = within-ancestry
# percentile, 0-1):
#   Per SD        continuous z
#   Quintiles     Q1, Q2, Q4, Q5 each vs Q3 (reference, as Cao et al. 2025); fixed
#   Top 5% vs Q3  q >= 0.95 vs Q3 (40-60%), everyone else left out, as Cao et al. 2025's
#                 95-100% group; fixed
#   Top 25%       q >= 0.75 vs the rest            fixed
#   Top 5%        q >= 0.95 vs the rest            fixed
#   -- supplementary --
#   Top 10%       q >= 0.90 vs the rest            fixed
#   Youden        q >= c, c maximises sensitivity + specificity - 1
#   Rule-out      q >= c, c the highest cut keeping sensitivity >= 90%  ("low" rules out)
#   Rule-in       q >= c, c the lowest cut reaching specificity >= 90%  ("high" rules in)
# The three outcome-chosen cuts are CROSS-VALIDATED: for each of K folds the cut is
# chosen (on the percentile scale, grid 0.01-0.99) in the other K-1 folds and
# applied to the held-out fold, so nobody is classified by a cut chosen with their
# own outcome. Fold cuts are reported (median, range).
# The binary outcome used to choose cuts and for sensitivity / specificity / PPV /
# NPV: occurrence = stone former; recurrence = the next stone within H years of each
# TRANSITION's start, known status only (event by H = case, event-free beyond H =
# control, censored earlier = excluded). Cuts are chosen on the pooled transitions (any
# event); sensitivity / specificity / PPV / NPV are reported for any event (every
# transition pooled; the effects table) and per event (1st to 2nd ... 4th to 5th; the
# diag table), with participant-clustered bootstrap CIs.
#
# Effect sizes:
#   occurrence  OR (logistic) vs the null model (age, sex, PCs; + ancestry pooled):
#               high vs low, quintile vs Q3, or per SD
#   recurrence  HR vs the null model + EAU (EAU high risk at the start of each
#               interval, iv$eau): PWP gap-time, stratified by event number, robust
#               SE clustered on participant
# Nelson-Aalen mean cumulative function of recurrences by group for every split
# (per SD: bottom 20% / middle 60% / top 20%), to mcf_h years, on a 0.05-year
# grid; a curve stops where fewer than min_n remain at risk and a group under
# min_n is dropped (small-cell rule). The same curves are also returned for EAU
# low / high risk at the index stone (split "EAU (index stone)", needs iv$eau);
# prs_splits_mcf() draws them as dashed reference lines on every split.
# =============================================================================

PS_QUINT <- c("Q1 vs Q3", "Q2 vs Q3", "Q4 vs Q3", "Q5 vs Q3")
PS_TOP5 <- "Top 5% vs Q3"                                      # as Cao et al. 2025
PS_SPLITS <- c("Per SD", PS_QUINT, PS_TOP5, "Top 25%", "Top 5%", "Top 10%", "Youden", "Rule-out (sens 90%)", "Rule-in (spec 90%)")
PS_BINARY_MAIN <- c("Top 25%", "Top 5%")                                       # binary splits in the paper
PS_SUPP <- c("Top 10%", "Youden", "Rule-out (sens 90%)", "Rule-in (spec 90%)") # supplementary
PS_PAPER <- setdiff(PS_SPLITS, PS_SUPP)                       # main figures: per SD, quintiles, top 5% vs Q3, top 25%, top 5%
PS_EAU <- "EAU (index stone)"                                  # MCF reference groups
PS_PANEL_COL <- c(`All ancestries` = "#000000", AFR = "#56B4E9", AMR = "#E69F00", EAS = "#009E73",
                  EUR = "#0072B2", MID = "#CC79A7", SAS = "#D55E00")
.PS_GRID <- seq(0.01, 0.99, by = 0.01)

.ps_q <- function(x, anc) {
  q <- rep(NA_real_, length(x))
  for (a in unique(anc)) { i <- anc == a; q[i] <- (rank(x[i], ties.method = "average") - 0.5) / sum(i) }
  q
}
# cuts on the percentile scale from a (weighted) binary outcome
.ps_cuts <- function(q, case, ctrl, w) {
  wc <- w * case; wn <- w * ctrl
  if (sum(wc) <= 0 || sum(wn) <= 0) return(c(youden = NA, ruleout = NA, rulein = NA))
  o <- order(q); qs <- q[o]; cwc <- cumsum(wc[o]); cwn <- cumsum(wn[o])
  k <- findInterval(.PS_GRID, qs, left.open = TRUE)          # number of people with q < cut
  below_c <- ifelse(k == 0, 0, cwc[pmax(k, 1)]); below_n <- ifelse(k == 0, 0, cwn[pmax(k, 1)])
  sens <- 1 - below_c / sum(wc); spec <- below_n / sum(wn)
  c(youden  = .PS_GRID[which.max(sens + spec - 1)],
    ruleout = if (any(sens >= 0.9)) max(.PS_GRID[sens >= 0.9]) else NA,
    rulein  = if (any(spec >= 0.9)) min(.PS_GRID[spec >= 0.9]) else NA)
}
# cross-validated high/low for the three outcome-chosen splits; wfun(i) gives
# list(case, ctrl, w) for the training people i
.ps_cv_split <- function(q, fold, wfun) {
  K <- max(fold); hi <- matrix(NA, length(q), 3, dimnames = list(NULL, c("youden", "ruleout", "rulein")))
  cuts <- matrix(NA_real_, K, 3, dimnames = list(NULL, colnames(hi)))
  for (k in seq_len(K)) {
    tr <- which(fold != k); te <- which(fold == k); cw <- wfun(tr)
    cuts[k, ] <- .ps_cuts(q[tr], cw$case, cw$ctrl, cw$w)
    for (r in colnames(hi)) hi[te, r] <- if (is.na(cuts[k, r])) NA else q[te] >= cuts[k, r]
  }
  list(high = hi, cuts = cuts)
}
.ps_diag <- function(high, case, ctrl, w) {
  wc <- w * case; wn <- w * ctrl; h <- high %in% TRUE
  c(sens = sum(wc * h) / sum(wc), spec = sum(wn * !h) / sum(wn),
    ppv = sum(wc * h) / sum((wc + wn) * h), npv = sum(wn * !h) / sum((wc + wn) * !h))
}
.ps_split_cols <- function(q, cv) {
  list(`Top 25%` = q >= 0.75, `Top 5%` = q >= 0.95, `Top 10%` = q >= 0.90, Youden = cv$high[, "youden"],
       `Rule-out (sens 90%)` = cv$high[, "ruleout"], `Rule-in (spec 90%)` = cv$high[, "rulein"])
}
.ps_cut_txt <- function(cv, s) {
  key <- c(Youden = "youden", `Rule-out (sens 90%)` = "ruleout", `Rule-in (spec 90%)` = "rulein")[s]
  if (is.na(key)) return(c(NA_real_, NA_real_, NA_real_))
  x <- cv$cuts[, key]; if (all(is.na(x))) return(c(NA_real_, NA_real_, NA_real_))
  c(stats::median(x, na.rm = TRUE), min(x, na.rm = TRUE), max(x, na.rm = TRUE))
}
# within-ancestry quintile, Q3 the reference level
.ps_quint <- function(q) stats::relevel(cut(q, c(0, 0.2, 0.4, 0.6, 0.8, 1), labels = paste0("Q", 1:5),
                                            include.lowest = TRUE), ref = "Q3")
# rows of a fitted coefficient table for the quintile terms: estimate, lo, hi, p (exp scale)
.ps_qrows <- function(cf, se, p, nm) {
  t(vapply(paste0(nm, c("Q1", "Q2", "Q4", "Q5")), function(r)
    if (r %in% names(cf)) c(exp(cf[[r]] + c(0, -1.96, 1.96) * se[[r]]), p[[r]]) else rep(NA_real_, 4), numeric(4)))
}
.ps_boot_diag <- function(high, case, ctrl, w, B, seed) {
  est <- .ps_diag(high, case, ctrl, w); set.seed(seed)
  bs <- replicate(B, { i <- sample.int(length(high), replace = TRUE); .ps_diag(high[i], case[i], ctrl[i], w[i]) })
  out <- c(); for (j in names(est)) { q <- .fm_ci(bs[j, ]); out[c(j, paste0(j, "_lo"), paste0(j, "_hi"))] <- c(est[[j]], q) }
  out
}

# RECURRENCE: the unit is the TRANSITION (one row per inter-event interval), the outcome the next stone
# within H years of its start; known status only (event by H = case; event-free beyond H = control;
# censored before H without an event = excluded). Cuts are chosen on the
# pooled (any-event) transitions of the training folds' participants and applied to the held-out fold's
# participants; a participant's PRS group is the same at every transition.
.ps_cv_split_iv <- function(q, fold, pidx, case, ctrl) {
  K <- max(fold); hi <- matrix(NA, length(q), 3, dimnames = list(NULL, c("youden", "ruleout", "rulein")))
  cuts <- matrix(NA_real_, K, 3, dimnames = list(NULL, colnames(hi)))
  known <- case | ctrl; qi <- q[pidx]
  for (k in seq_len(K)) {
    tr <- which(known & fold[pidx] != k); te <- which(fold == k)
    cuts[k, ] <- .ps_cuts(qi[tr], case[tr], ctrl[tr], rep(1, length(tr)))
    for (r in colnames(hi)) hi[te, r] <- if (is.na(cuts[k, r])) NA else q[te] >= cuts[k, r]
  }
  list(high = hi, cuts = cuts)
}
# sensitivity / specificity / PPV / NPV of a transition-level high/low flag, with a participant-clustered
# bootstrap; NA (and counts blanked) when any 2x2 cell is under min_n (All of Us small-cell rule)
.ps_diag_rows <- function(high, case, ctrl, id, B, seed, min_n) {
  tp <- sum(high & case); fp <- sum(high & ctrl); fn <- sum(!high & case); tn <- sum(!high & ctrl)
  nm <- c("sens", "spec", "ppv", "npv"); out <- setNames(rep(NA_real_, 12), c(rbind(nm, paste0(nm, "_lo"), paste0(nm, "_hi"))))
  if (min(tp, fp, fn, tn) < min_n) return(out)
  .d <- function(i) { h <- high[i]; ca <- case[i]; co <- ctrl[i]
    c(sens = sum(h & ca) / sum(ca), spec = sum(!h & co) / sum(co), ppv = sum(h & ca) / sum(h), npv = sum(!h & co) / sum(!h)) }
  est <- .d(seq_along(high)); rows <- split(seq_along(high), id); set.seed(seed)
  bs <- replicate(B, .d(unlist(rows[sample.int(length(rows), replace = TRUE)], use.names = FALSE)))
  for (j in nm) { q <- .fm_ci(bs[j, ]); out[c(j, paste0(j, "_lo"), paste0(j, "_hi"))] <- c(est[[j]], q) }
  out
}
PS_EVENTS <- c(`Any event` = 0L, `1st to 2nd` = 1L, `2nd to 3rd` = 2L, `3rd to 4th` = 3L, `4th to 5th` = 4L)

# =============================================================================
# Occurrence: d has Y (0/1), anc, the covariates and prs (raw)
# =============================================================================
occ_splits <- function(d, covs, anc_adjust = FALSE, K = 5L, B = 200L, seed = 1L, min_n = 20L) {
  d <- as.data.frame(d)
  d <- d[stats::complete.cases(d[, c("Y", "anc", "prs", covs)]), , drop = FALSE]
  if (sum(d$Y == 1) < 50 || sum(d$Y == 0) < 50) return(NULL)
  d$anc <- as.character(d$anc); d$z <- .fm_z(d$prs, d$anc); q <- .ps_q(d$prs, d$anc)
  covs <- covs[vapply(covs, function(v) length(unique(d[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(d$anc)) > 1) { d$anc_f <- factor(d$anc); covs <- c(covs, "anc_f") }
  X0 <- .fm_design(d, covs)
  .or <- function(x) { f <- stats::glm(d$Y ~ X0 + x, family = stats::binomial); cf <- summary(f)$coefficients
    j <- nrow(cf); c(exp(cf[j, 1] + c(0, -1.96, 1.96) * cf[j, 2]), cf[j, 4]) }
  case <- d$Y == 1; ctrl <- d$Y == 0; w <- rep(1, nrow(d))
  fold <- .fm_folds(paste(d$Y, d$anc), K, seed)
  cv <- .ps_cv_split(q, fold, function(i) list(case = case[i], ctrl = ctrl[i], w = w[i]))
  sp <- .ps_split_cols(q, cv)
  rows <- list(data.frame(split = "Per SD", N = nrow(d), cases = sum(case), n_high = NA,
                          t(setNames(.or(d$z), c("OR", "OR_lo", "OR_hi", "P")))))
  qf <- .ps_quint(q); nq <- table(qf)
  fq <- stats::glm(d$Y ~ X0 + qf, family = stats::binomial); cq <- summary(fq)$coefficients
  qr <- .ps_qrows(cq[, 1], cq[, 2], cq[, 4], "qf")
  rows[[2]] <- data.frame(split = PS_QUINT, N = nrow(d), cases = sum(case),
                          n_high = as.integer(nq[c("Q1", "Q2", "Q4", "Q5")]),
                          OR = qr[, 1], OR_lo = qr[, 2], OR_hi = qr[, 3], P = qr[, 4], row.names = NULL)
  # top 5% vs Q3, everyone else left out (as Cao et al. 2025)
  t5 <- ifelse(q >= 0.95, 1L, ifelse(qf == "Q3", 0L, NA_integer_)); s5 <- !is.na(t5)
  if (sum(t5 == 1L, na.rm = TRUE) >= min_n && sum(t5 == 0L, na.rm = TRUE) >= min_n) {
    f5 <- stats::glm(d$Y[s5] ~ X0[s5, , drop = FALSE] + t5[s5], family = stats::binomial); c5 <- summary(f5)$coefficients
    j <- nrow(c5)
    rows[[3]] <- data.frame(split = PS_TOP5, N = sum(s5), cases = sum(case[s5]), n_high = sum(t5 == 1L, na.rm = TRUE),
                            t(setNames(c(exp(c5[j, 1] + c(0, -1.96, 1.96) * c5[j, 2]), c5[j, 4]), c("OR", "OR_lo", "OR_hi", "P"))))
  }
  for (s in names(sp)) {
    h <- sp[[s]]; ok <- !is.na(h); nh <- sum(h[ok])
    if (nh < min_n || sum(ok) - nh < min_n) next
    ct <- .ps_cut_txt(cv, s)
    rows[[length(rows) + 1]] <- cbind(
      data.frame(split = s, N = sum(ok), cases = sum(case[ok]), n_high = nh,
                 t(setNames(.or(as.integer(h)), c("OR", "OR_lo", "OR_hi", "P"))),
                 cut_pct_median = ct[1], cut_pct_min = ct[2], cut_pct_max = ct[3]),
      t(.ps_boot_diag(h[ok], case[ok], ctrl[ok], w[ok], B, seed)))
  }
  out <- do.call(dplyr::bind_rows, rows)
  out$split <- factor(out$split, levels = PS_SPLITS)
  list(effects = out[order(out$split), , drop = FALSE])
}

# =============================================================================
# Recurrence: per as for rec_four_model (IID, anc, time, status, the covariates,
# prs); iv one row per interval with IID, tstart, tstop (years from the index
# stone), event, stratum and eau (EAU high risk at the start of the interval)
# =============================================================================
rec_splits <- function(per, iv, covs, H = 5, anc_adjust = FALSE, K = 5L, B = 200L, seed = 1L,
                       min_n = 20L, mcf_h = 10, adjust_eau = TRUE) {
  per <- as.data.frame(per); iv <- as.data.frame(iv)
  per <- per[stats::complete.cases(per[, c("IID", "anc", "time", "status", "prs", covs)]) & per$time > 0, , drop = FALSE]
  per$IID <- as.character(per$IID); per$anc <- as.character(per$anc)
  per$z <- .fm_z(per$prs, per$anc); q <- .ps_q(per$prs, per$anc)
  per$t5 <- pmin(per$time, H); per$d5 <- as.integer(per$status == 1 & per$time <= H)
  if (sum(per$d5) < 50 || sum(per$time > H) < 50) return(NULL)
  covs <- covs[vapply(covs, function(v) length(unique(per[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(per$anc)) > 1) {
    big <- names(which(table(per$anc) >= 10 * K))
    per$anc_f <- factor(ifelse(per$anc %in% big, per$anc, "other")); covs <- c(covs, "anc_f")
  }
  if (adjust_eau && !"eau" %in% names(iv)) stop("rec_splits: adjust_eau = TRUE needs iv$eau (EAU high risk per interval)")
  iv <- iv[iv$IID %in% per$IID & iv$tstop > iv$tstart, intersect(c("IID", "tstart", "tstop", "event", "stratum", "eau"), names(iv))]
  # EAU high risk at the index stone (each person's first interval), for the MCF reference groups
  eau0 <- if ("eau" %in% names(iv)) { o <- order(iv$IID, iv$tstart); f <- o[!duplicated(iv$IID[o])]
    iv$eau[f][match(per$IID, iv$IID[f])] } else NULL
  if (adjust_eau) iv <- iv[!is.na(iv$eau), ]
  iv$gap <- iv$tstop - iv$tstart
  pidx <- match(iv$IID, per$IID)
  X0p <- .fm_design(per, covs); X0i <- X0p[pidx, , drop = FALSE]
  if (adjust_eau) X0i <- cbind(X0i, eau = as.numeric(iv$eau))      # HRs are vs the null model + EAU
  yi <- survival::Surv(iv$gap, iv$event)
  .hr <- function(fit) { if (is.null(fit)) return(rep(NA_real_, 4)); cf <- summary(fit)$coefficients
    j <- nrow(cf); se <- cf[j, if ("robust se" %in% colnames(cf)) "robust se" else "se(coef)"]
    c(exp(cf[j, "coef"] + c(0, -1.96, 1.96) * se), cf[j, ncol(cf)]) }
  .fits <- function(xp) { xi <- xp[pidx]
    .hr(tryCatch(survival::coxph(yi ~ X0i + xi + survival::strata(iv$stratum), cluster = iv$IID, ties = "breslow"),
                 error = function(e) NULL)) }
  HRN <- c(paste0("HR_pwp", c("", "_lo", "_hi")), "P_pwp")

  # the 5-year outcome per TRANSITION (any-event / per-event): known status only
  iv_case <- iv$event == 1 & iv$gap <= H; iv_ctrl <- iv$gap > H
  fold <- .fm_folds(paste(per$d5, per$anc), K, seed)
  cv <- .ps_cv_split_iv(q, fold, pidx, iv_case, iv_ctrl)
  sp <- .ps_split_cols(q, cv)
  # sensitivity / specificity / PPV / NPV: any event (all transitions pooled) and per event (1st to 2nd ... 4th to 5th)
  .diag <- function(h, s) do.call(rbind, lapply(names(PS_EVENTS), function(a) {
    r <- (iv_case | iv_ctrl) & (PS_EVENTS[[a]] == 0L | iv$stratum == PS_EVENTS[[a]])
    hr <- h[pidx][r]; ca <- iv_case[r]; nn <- c(sum(r), sum(ca), sum(hr))
    nn[nn < min_n | c(sum(!ca), sum(!ca), sum(!hr)) < min_n] <- NA
    np <- length(unique(iv$IID[r])); if (np < min_n) np <- NA
    cbind(data.frame(split = s, analysis = a, transitions = nn[1], participants = np,
                     cases = nn[2], n_high = nn[3]),
          t(.ps_diag_rows(hr, ca, iv_ctrl[r], iv$IID[r], B, seed, min_n)))
  }))
  diag <- list()

  rows <- list(cbind(data.frame(split = "Per SD", N = nrow(per), events_5y = sum(per$d5), events_all = sum(iv$event),
                                n_high = NA), t(setNames(.fits(per$z), HRN))))
  qf <- .ps_quint(q); nq <- table(qf); qi <- qf[pidx]
  fq <- tryCatch(survival::coxph(yi ~ X0i + qi + survival::strata(iv$stratum), cluster = iv$IID, ties = "breslow"),
                 error = function(e) NULL)
  qr <- if (is.null(fq)) matrix(NA_real_, 4, 4) else { cq <- summary(fq)$coefficients
    .ps_qrows(cq[, "coef"], cq[, if ("robust se" %in% colnames(cq)) "robust se" else "se(coef)"], cq[, ncol(cq)], "qi") }
  rows[[2]] <- cbind(data.frame(split = PS_QUINT, N = nrow(per), events_5y = sum(per$d5), events_all = sum(iv$event),
                                n_high = as.integer(nq[c("Q1", "Q2", "Q4", "Q5")])),
                     setNames(as.data.frame(qr), HRN), row.names = NULL)
  # top 5% vs Q3, everyone else left out (as Cao et al. 2025): the same PWP model on those people's intervals
  t5 <- ifelse(q >= 0.95, 1L, ifelse(qf == "Q3", 0L, NA_integer_)); r5 <- !is.na(t5[pidx])
  if (sum(t5 == 1L, na.rm = TRUE) >= min_n && sum(t5 == 0L, na.rm = TRUE) >= min_n) {
    x5 <- t5[pidx][r5]
    f5 <- tryCatch(survival::coxph(yi[r5] ~ X0i[r5, , drop = FALSE] + x5 + survival::strata(iv$stratum[r5]),
                                   cluster = iv$IID[r5], ties = "breslow"), error = function(e) NULL)
    rows[[3]] <- cbind(data.frame(split = PS_TOP5, N = sum(!is.na(t5)), events_5y = sum(per$d5[!is.na(t5)]),
                                  events_all = sum(iv$event[r5]), n_high = sum(t5 == 1L, na.rm = TRUE)),
                       t(setNames(.hr(f5), HRN)))
  }
  for (s in names(sp)) {
    h <- sp[[s]]; if (any(is.na(h))) next             # a fold without a cut: not estimable
    nh <- sum(h); if (nh < min_n || nrow(per) - nh < min_n) next
    ct <- .ps_cut_txt(cv, s)
    dg <- .diag(h, s); diag[[length(diag) + 1]] <- dg       # any-event row goes into the effects table too
    rows[[length(rows) + 1]] <- cbind(
      data.frame(split = s, N = nrow(per), events_5y = sum(per$d5), events_all = sum(iv$event), n_high = nh),
      t(setNames(.fits(as.integer(h)), HRN)),
      data.frame(cut_pct_median = ct[1], cut_pct_min = ct[2], cut_pct_max = ct[3]),
      dg[dg$analysis == "Any event", c("sens", "sens_lo", "sens_hi", "spec", "spec_lo", "spec_hi", "ppv", "ppv_lo", "ppv_hi", "npv", "npv_lo", "npv_hi")],
      row.names = NULL)
  }
  eff <- do.call(dplyr::bind_rows, rows)
  eff$split <- factor(eff$split, levels = PS_SPLITS); eff <- eff[order(eff$split), , drop = FALSE]

  # ---- Nelson-Aalen mean cumulative function for each split ----
  grps <- c(list(`Per SD` = factor(ifelse(q < 0.2, "Bottom 20%", ifelse(q >= 0.8, "Top 20%", "Middle 60%")),
                                   levels = c("Bottom 20%", "Middle 60%", "Top 20%"))),
            lapply(sp, function(h) factor(ifelse(h, "High", "Low"), levels = c("Low", "High"))))
  if (!is.null(eau0)) grps[["EAU (index stone)"]] <- factor(ifelse(eau0 == 1, "EAU high", "EAU low"), levels = c("EAU low", "EAU high"))
  grid <- seq(0, mcf_h, by = 0.05)
  mcf <- do.call(rbind, lapply(names(grps), function(s) {
    g <- grps[[s]]; if (s != "EAU (index stone)" && any(is.na(g))) return(NULL)
    gi <- g[pidx]; n_grp <- table(g); ok <- !is.na(gi)      # EAU unknown at the index stone: left out of the EAU curves only
    fit <- tryCatch(survival::survfit(survival::Surv(iv$tstart[ok], iv$tstop[ok], iv$event[ok]) ~ gi[ok], id = iv$IID[ok]),
                    error = function(e) NULL)
    if (is.null(fit) || is.null(fit$strata)) return(NULL)
    lab <- rep(sub("^[^=]*=", "", names(fit$strata)), fit$strata)
    ch <- if (!is.null(fit$cumhaz)) fit$cumhaz else -log(pmax(fit$surv, 1e-12))
    se <- if (!is.null(fit$std.chaz)) fit$std.chaz else rep(NA_real_, length(ch))
    raw <- data.frame(group = lab, time = fit$time, n_risk = fit$n.risk, est = ch,
                      lo = pmax(0, ch - 1.96 * se), hi = ch + 1.96 * se)
    do.call(rbind, lapply(names(n_grp)[n_grp >= min_n], function(k) {
      r <- raw[raw$group == k & raw$n_risk >= min_n, , drop = FALSE]; if (!nrow(r)) return(NULL)
      gk <- grid[grid <= max(r$time)]; j <- findInterval(gk, r$time)
      data.frame(split = s, group = k, time = gk, est = ifelse(j == 0, 0, r$est[pmax(j, 1)]),
                 lo = ifelse(j == 0, 0, r$lo[pmax(j, 1)]), hi = ifelse(j == 0, 0, r$hi[pmax(j, 1)]),
                 n_group = as.integer(n_grp[[k]]))
    }))
  }))
  diag <- if (length(diag)) do.call(rbind, diag) else NULL
  if (!is.null(diag)) { diag$split <- factor(diag$split, levels = PS_SPLITS); diag <- diag[order(diag$split), , drop = FALSE] }
  list(effects = eff, mcf = mcf, diag = diag)
}

# =============================================================================
# Figures
# =============================================================================
# d: effects rows with panel, score, split and est / lo / hi columns named by `est`
prs_splits_forest <- function(d, est, xlab, title = NULL) {
  lo <- paste0(est, "_lo"); hi <- paste0(est, "_hi")
  d <- d[is.finite(d[[est]]), , drop = FALSE]
  d$split <- factor(d$split, levels = rev(intersect(PS_SPLITS, unique(as.character(d$split)))))
  d$panel <- factor(d$panel, levels = c("All ancestries", "AFR", "AMR", "EAS", "EUR", "MID", "SAS"))
  d$lab <- sprintf("%.2f (%.2f-%.2f)", d[[est]], d[[lo]], d[[hi]])
  pd <- ggplot2::position_dodge(width = 0.7)
  ggplot2::ggplot(d, ggplot2::aes(.data[[est]], split, colour = panel)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data[[lo]], xmax = .data[[hi]]), width = 0.3,
                           orientation = "y", position = pd, na.rm = TRUE) +
    ggplot2::geom_point(position = pd, size = 1.6) +
    # estimates printed only on a one-panel plot; the by-ancestry plot would be unreadable
    (if (length(unique(d$panel)) == 1)
       ggplot2::geom_text(ggplot2::aes(x = .data[[hi]], label = lab), hjust = -0.1, size = 2.4, colour = "grey20",
                          show.legend = FALSE) else NULL) +
    ggplot2::facet_grid(score ~ ., labeller = ggplot2::labeller(score = ggplot2::label_wrap_gen(22))) +
    ggplot2::scale_x_log10(expand = ggplot2::expansion(mult = c(0.05, 0.6))) +
    ggplot2::scale_colour_manual(values = PS_PANEL_COL, drop = TRUE, name = NULL) +
    ggplot2::labs(x = xlab, y = NULL, title = title) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.text.y = ggplot2::element_text(angle = 0), strip.background = ggplot2::element_rect(fill = "grey95"))
}
# m: mcf rows with panel; one page per score
# EAU low / high at the index stone (split PS_EAU) are drawn on every split as dashed reference lines
prs_splits_mcf <- function(m, title = NULL, mcf_h = 10) {
  e <- m[m$split == PS_EAU, , drop = FALSE]; m <- m[m$split != PS_EAU, , drop = FALSE]
  m$split <- factor(m$split, levels = PS_SPLITS)
  m$group <- factor(m$group, levels = c("Bottom 20%", "Middle 60%", "Top 20%", "Low", "High"))
  if (nrow(e)) {
    keep <- setdiff(names(e), "split")
    e <- do.call(rbind, lapply(unique(as.character(m$split)), function(s) cbind(e[, keep, drop = FALSE], split = s)))
    e$split <- factor(e$split, levels = PS_SPLITS); e$group <- factor(e$group, levels = c("EAU low", "EAU high"))
  }
  ggplot2::ggplot(m, ggplot2::aes(time, est, colour = group, fill = group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
    ggplot2::geom_step(linewidth = 0.6) +
    (if (nrow(e)) ggplot2::geom_step(data = e, ggplot2::aes(time, est, linetype = group), inherit.aes = FALSE,
                                     colour = "grey15", linewidth = 0.45) else NULL) +
    ggplot2::scale_linetype_manual(values = c(`EAU low` = "dotted", `EAU high` = "dashed"), name = "EAU (index stone)") +
    ggplot2::facet_grid(split ~ panel) +
    ggplot2::scale_colour_manual(values = c(`Bottom 20%` = "#4575b4", `Middle 60%` = "grey45", `Top 20%` = "#d73027",
                                            Low = "#4575b4", High = "#d73027"), aesthetics = c("colour", "fill"), name = "PRS") +
    ggplot2::coord_cartesian(xlim = c(0, mcf_h)) + ggplot2::scale_x_continuous(breaks = seq(0, mcf_h, 2)) +
    ggplot2::labs(x = "Years since the index stone", y = "Mean cumulative number of recurrences", title = title) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.text.y = ggplot2::element_text(angle = 0), strip.background = ggplot2::element_rect(fill = "grey95"))
}
