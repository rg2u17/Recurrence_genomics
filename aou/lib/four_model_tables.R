# =============================================================================
# four_model_tables.R -- model-comparison tables for PRS occurrence and recurrence models.
# -----------------------------------------------------------------------------
# Defines occ_two_model() and rec_four_model() and their helpers (.fm_*). Sourced from ~/ by
# 13_spare_split_prs, 15_umod and 16_slc30a10 and by the UK Biobank analysis; pasted into
# 09_prs_case_control (section 9a). No side effects.
#
# Occurrence (stone former vs not, logistic, OR):   Null | Null + PRS
# Recurrence (stone formers, PWP gap-time HR):      Null | Null + EAU | Null + PRS | Null + EAU + PRS
#   Null = age (current age for occurrence, age at the first stone for recurrence),
#          sex, PCs 1-10 [+ ancestry group in the trans-ancestry sample]
#   EAU  = EAU high risk: at the start of each interval (time-varying) for the PWP
#          model; at the index stone for the 5-year risk model behind calibration etc.
#   PRS  = the score standardised WITHIN ancestry
#
# Effect sizes come from the models fitted on everyone: OR (occurrence) and the
# PWP gap-time HR (recurrence; stratified by event number, robust SE clustered on
# participant). Every discrimination, calibration, reclassification and net-benefit
# metric is computed on K-fold CROSS-VALIDATED predictions (folds by participant,
# stratified by outcome and ancestry), because a model fitted and scored on the same
# people is calibrated by construction.
#
# Recurrence metrics are at H years unless marked PWP. They are any-event: one row per
# transition (every inter-event interval), the outcome the next stone within H years of
# that interval's start, EAU and the other terms as at that start; the 5-year risk comes
# from a Cox model of those intervals, censoring from the uncapped gaps, CIs from the
# participant bootstrap.
#   td-AUC   IPCW cumulative/dynamic AUC at H
#   C (PWP)  Harrell's C for the PWP gap-time model, pairs within event number,
#            on the cross-validated linear predictors of every interval
#   Brier    IPCW Brier score at H
#   O/E      Kaplan-Meier risk at H (of the intervals) / mean predicted risk; slope = Cox coefficient
#            of the outcome on cloglog(predicted risk) (ideal 1)
#   NRI/IDI  IPCW (cases: recurrence by H, weight 1/G(t-); controls: event-free at
#            H, weight 1/G(H); censored before H: weight 0). Categorical NRI uses
#            fixed risk cut-points (default: tertiles of the null model's risk);
#            recurrence also reports it on the clinical 5-year risk bands
#            (< 20%, 20-50%, > 50%; nri_clin, NRIclin_* columns). Continuous NRI
#            is category-free.
#   DCA      IPCW net benefit at H
# Occurrence uses the same metrics on the binary outcome (no censoring).
# CIs: participant bootstrap of the fixed cross-validated predictions (B
# replicates); DeLong for the occurrence AUCs.
#
# Small-cell rule: counts below min_n are blanked by the caller; calibration groups
# with fewer than min_n events or non-events are dropped, and no group counts other
# than n are returned.
# =============================================================================

.fm_z <- function(x, anc) {
  z <- rep(NA_real_, length(x))
  for (a in unique(anc)) {
    i <- anc == a; s <- stats::sd(x[i])
    z[i] <- if (is.finite(s) && s > 0) (x[i] - mean(x[i])) / s else 0
  }
  z
}
# folds by participant, stratified by outcome x ancestry so every fold sees every group
.fm_folds <- function(strat, K, seed) {
  set.seed(seed); f <- integer(length(strat))
  for (s in unique(strat)) { i <- which(strat == s); f[i] <- sample(rep_len(seq_len(K), length(i))) }
  f
}
# numeric design matrix (no intercept) with fixed factor levels, so train and test agree
.fm_design <- function(d, terms) {
  if (!length(terms)) return(matrix(numeric(0), nrow(d), 0))
  mm <- stats::model.matrix(stats::reformulate(terms), data = d)
  mm[, colnames(mm) != "(Intercept)", drop = FALSE]
}
.fm_lp <- function(X, b) { b[!is.finite(b)] <- 0; if (!length(b)) rep(0, nrow(X)) else drop(X %*% b) }
.fm_ci <- function(bs) { bs <- bs[is.finite(bs)]
  if (length(bs) >= 50) unname(stats::quantile(bs, c(0.025, 0.975))) else c(NA_real_, NA_real_) }

# ---- reclassification: weighted, so the same code serves both outcomes ------------
# case / ctrl: logical; w: IPCW weight (1 for occurrence); r0, r1: old and new risk
.fm_reclass <- function(case, ctrl, w, r0, r1, cuts) {
  wc <- w * case; wn <- w * ctrl
  if (sum(wc) <= 0 || sum(wn) <= 0) return(rep(NA_real_, 7))
  c0 <- findInterval(r0, cuts); c1 <- findInterval(r1, cuts)
  up <- c1 > c0; dn <- c1 < c0
  nri_e <- (sum(wc * up) - sum(wc * dn)) / sum(wc)
  nri_n <- (sum(wn * dn) - sum(wn * up)) / sum(wn)
  cu <- r1 > r0; cd <- r1 < r0
  cnri_e <- (sum(wc * cu) - sum(wc * cd)) / sum(wc)
  cnri_n <- (sum(wn * cd) - sum(wn * cu)) / sum(wn)
  idi <- (sum(wc * r1) / sum(wc) - sum(wc * r0) / sum(wc)) - (sum(wn * r1) / sum(wn) - sum(wn * r0) / sum(wn))
  c(nri_e, nri_n, nri_e + nri_n, cnri_e, cnri_n, cnri_e + cnri_n, idi)
}
.FM_RECLASS_NAMES <- c("NRI_events", "NRI_nonevents", "NRI", "cNRI_events", "cNRI_nonevents", "cNRI", "IDI")

# calibration groups: mean predicted vs observed, groups with < min_n events or
# non-events dropped (they would expose a small count)
.fm_calib_groups <- function(r, obs_fun, n_grp, min_n) {
  g <- cut(r, unique(stats::quantile(r, seq(0, 1, length.out = n_grp + 1))), include.lowest = TRUE, labels = FALSE)
  do.call(rbind, lapply(sort(unique(g)), function(k) {
    i <- which(g == k); o <- obs_fun(i)
    if (length(i) < min_n || !is.finite(o) || o * length(i) < min_n || (1 - o) * length(i) < min_n) return(NULL)
    data.frame(group = k, n = length(i), predicted = mean(r[i]), observed = o)
  }))
}

# =============================================================================
# Occurrence: Null vs Null + PRS (logistic)
#   d: one row per person with Y (0/1), anc, the covariates and prs (raw score)
# Returns list(models, reclass, calib, dca)
# =============================================================================
occ_two_model <- function(d, covs, anc_adjust = FALSE, K = 5L, B = 200L, seed = 1L,
                          nri_cuts = NULL, min_n = 20L, n_grp = 10L) {
  d <- as.data.frame(d)
  d <- d[stats::complete.cases(d[, c("Y", "anc", "prs", covs)]), , drop = FALSE]
  if (sum(d$Y == 1) < 50 || sum(d$Y == 0) < 50) return(NULL)
  d$anc <- as.character(d$anc); d$z <- .fm_z(d$prs, d$anc)
  covs <- covs[vapply(covs, function(v) length(unique(d[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(d$anc)) > 1) { d$anc_f <- factor(d$anc); covs <- c(covs, "anc_f") }
  MODELS <- list(Null = covs, `Null + PRS` = c(covs, "z"))
  X <- lapply(MODELS, function(t) .fm_design(d, t))

  # effect sizes on everyone
  X1 <- X[["Null + PRS"]]
  m1 <- stats::glm(d$Y ~ X1, family = stats::binomial)
  cf <- summary(m1)$coefficients
  or <- if ("X1z" %in% rownames(cf)) c(exp(cf["X1z", 1] + c(0, -1.96, 1.96) * cf["X1z", 2]), cf["X1z", 4]) else rep(NA_real_, 4)

  # cross-validated risks
  fold <- .fm_folds(paste(d$Y, d$anc), K, seed)
  R <- sapply(names(MODELS), function(m) {
    r <- numeric(nrow(d))
    for (k in seq_len(K)) {
      tr <- fold != k; te <- !tr
      fit <- stats::glm.fit(cbind(1, X[[m]][tr, , drop = FALSE]), d$Y[tr], family = stats::binomial())
      b <- fit$coefficients; b[!is.finite(b)] <- 0
      r[te] <- stats::plogis(drop(cbind(1, X[[m]][te, , drop = FALSE]) %*% b))
    }
    r
  })
  ro <- lapply(names(MODELS), function(m) pROC::roc(d$Y, R[, m], quiet = TRUE, direction = "<"))
  names(ro) <- names(MODELS)
  rt <- pROC::roc.test(ro[[2]], ro[[1]], method = "delong", paired = TRUE)
  dA <- as.numeric(ro[[2]]$auc) - as.numeric(ro[[1]]$auc)
  seA <- if (is.finite(rt$statistic) && rt$statistic != 0) abs(dA / as.numeric(rt$statistic)) else NA_real_

  models <- do.call(rbind, lapply(names(MODELS), function(m) {
    r <- R[, m]; ci <- as.numeric(pROC::ci.auc(ro[[m]], method = "delong"))
    lg <- stats::qlogis(pmin(pmax(r, 1e-8), 1 - 1e-8))
    citl  <- unname(stats::coef(stats::glm(d$Y ~ 1, offset = lg, family = stats::binomial))[1])
    slope <- unname(stats::coef(stats::glm(d$Y ~ lg, family = stats::binomial))[2])
    data.frame(model = m, N = nrow(d), cases = sum(d$Y == 1), controls = sum(d$Y == 0),
               OR_PRS = if (m == "Null + PRS") or[1] else NA, OR_PRS_lo = if (m == "Null + PRS") or[2] else NA,
               OR_PRS_hi = if (m == "Null + PRS") or[3] else NA, P_PRS = if (m == "Null + PRS") or[4] else NA,
               AUC = ci[2], AUC_lo = ci[1], AUC_hi = ci[3],
               dAUC = if (m == "Null + PRS") dA else NA, dAUC_lo = if (m == "Null + PRS") dA - 1.96 * seA else NA,
               dAUC_hi = if (m == "Null + PRS") dA + 1.96 * seA else NA,
               p_delong = if (m == "Null + PRS") rt$p.value else NA,
               Brier = mean((d$Y - r)^2), E_O = mean(r) / mean(d$Y), CITL = citl, cal_slope = slope,
               row.names = NULL)
  }))

  cuts <- if (is.null(nri_cuts)) unname(stats::quantile(R[, "Null"], c(1, 2) / 3)) else nri_cuts
  case <- d$Y == 1; ctrl <- d$Y == 0; w <- rep(1, nrow(d))
  est <- .fm_reclass(case, ctrl, w, R[, 1], R[, 2], cuts)
  set.seed(seed)
  bs <- replicate(B, { i <- sample.int(nrow(d), replace = TRUE)
    .fm_reclass(case[i], ctrl[i], w[i], R[i, 1], R[i, 2], cuts) })
  reclass <- data.frame(comparison = "Null + PRS vs Null", cuts = paste(signif(cuts, 3), collapse = ";"))
  for (j in seq_along(.FM_RECLASS_NAMES)) {
    q <- .fm_ci(bs[j, ]); nm <- .FM_RECLASS_NAMES[j]
    reclass[[nm]] <- est[j]; reclass[[paste0(nm, "_lo")]] <- q[1]; reclass[[paste0(nm, "_hi")]] <- q[2]
  }

  calib <- do.call(rbind, lapply(names(MODELS), function(m) {
    g <- .fm_calib_groups(R[, m], function(i) mean(d$Y[i]), n_grp, min_n)
    if (is.null(g)) NULL else cbind(model = m, g)
  }))
  pr <- mean(d$Y); pts <- seq(0.01, min(0.6, max(R) * 0.95), by = 0.01)
  dca <- do.call(rbind, lapply(pts, function(pt) {
    od <- pt / (1 - pt)
    nb <- sapply(names(MODELS), function(m) { f <- R[, m] >= pt
      sum(case & f) / nrow(d) - sum(ctrl & f) / nrow(d) * od })
    data.frame(threshold = pt, model = c("Treat all", "Treat none", names(MODELS)),
               net_benefit = c(pr - (1 - pr) * od, 0, nb))
  }))
  list(models = models, reclass = reclass, calib = calib, dca = dca)
}

# =============================================================================
# Recurrence: Null | Null + EAU | Null + PRS | Null + EAU + PRS (Cox)
#   per: one row per stone former: IID, anc, time (years from the index stone to
#        the first recurrence or censoring, uncapped), status (0/1), eau (EAU high
#        risk at the index stone), the covariates and prs (raw score)
#   iv:  one row per inter-event interval: IID, gap, event, stratum (event number),
#        eau (EAU high risk at the start of the interval)
# Returns list(models, reclass, calib, dca)
# =============================================================================
rec_four_model <- function(per, iv, covs, H = 5, anc_adjust = FALSE, K = 5L, B = 200L, seed = 1L,
                           nri_cuts = NULL, nri_clin = c(0.20, 0.50), min_n = 20L, n_grp = 10L) {
  per <- as.data.frame(per); iv <- as.data.frame(iv)
  per <- per[stats::complete.cases(per[, c("IID", "anc", "time", "status", "eau", "prs", covs)]) & per$time > 0, , drop = FALSE]
  per$IID <- as.character(per$IID); per$anc <- as.character(per$anc)
  per$z <- .fm_z(per$prs, per$anc)
  per$t5 <- pmin(per$time, H); per$d5 <- as.integer(per$status == 1 & per$time <= H)
  if (sum(per$d5) < 50 || sum(per$time >= H) < 50) return(NULL)
  covs <- covs[vapply(covs, function(v) length(unique(per[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(per$anc)) > 1) {
    # ancestry groups too small to appear in every training fold join one "other" level
    big <- names(which(table(per$anc) >= 10 * K))
    per$anc_f <- factor(ifelse(per$anc %in% big, per$anc, "other")); covs <- c(covs, "anc_f")
  }
  # the intervals carry the person-level terms; eau stays the interval's own (time-varying)
  ivd <- merge(iv[, c("IID", "gap", "event", "stratum", "eau")],
               per[, c("IID", setdiff(covs, "eau"), "z")], by = "IID")
  ivd <- ivd[stats::complete.cases(ivd) & ivd$gap > 0, , drop = FALSE]
  # 5-year outcome per TRANSITION (any-event): the next stone within H years of each
  # interval's start, every transition counted; EAU and the other terms as at that start
  ivd$t5 <- pmin(ivd$gap, H); ivd$d5 <- as.integer(ivd$event == 1 & ivd$gap <= H)
  if (sum(ivd$d5) < 50 || sum(ivd$gap > H) < 50) return(NULL)
  if (!length(unique(per$eau)) > 1) return(NULL)
  MODELS <- list(Null = covs, `Null + EAU` = c(covs, "eau"), `Null + PRS` = c(covs, "z"),
                 `Null + EAU + PRS` = c(covs, "eau", "z"))
  Xi <- lapply(MODELS, function(t) .fm_design(ivd, t))
  .cox <- function(y, X, sv = NULL, cl = NULL) tryCatch({
    f <- if (is.null(sv)) y ~ X else y ~ X + survival::strata(sv)
    if (is.null(cl)) survival::coxph(f, ties = "breslow") else survival::coxph(f, ties = "breslow", cluster = cl)
  }, error = function(e) NULL)
  .term <- function(fit, term, robust = FALSE) {
    if (is.null(fit)) return(rep(NA_real_, 4))
    cf <- summary(fit)$coefficients; j <- paste0("X", term)
    if (!j %in% rownames(cf)) return(rep(NA_real_, 4))
    se <- cf[j, if (robust && "robust se" %in% colnames(cf)) "robust se" else "se(coef)"]
    c(exp(cf[j, "coef"] + c(0, -1.96, 1.96) * se), cf[j, ncol(cf)])
  }

  # ---- effect sizes on everyone: PWP gap-time HR (robust SE) ----
  yi <- survival::Surv(ivd$gap, ivd$event)
  hr <- lapply(names(MODELS), function(m) {
    fp <- .cox(yi, Xi[[m]], sv = ivd$stratum, cl = ivd$IID)
    list(HR_EAU_pwp = .term(fp, "eau", TRUE), HR_PRS_pwp = .term(fp, "z", TRUE))
  })
  names(hr) <- names(MODELS)

  # ---- cross-validated 5-year risk and PWP linear predictors ----
  fold <- .fm_folds(paste(per$d5, per$anc), K, seed)
  ifold <- fold[match(ivd$IID, per$IID)]
  R <- LPi <- list()
  for (m in names(MODELS)) {
    r <- numeric(nrow(ivd)); lpi <- numeric(nrow(ivd))
    for (k in seq_len(K)) {
      itr <- ifold != k; ite <- !itr
      f5 <- .cox(survival::Surv(ivd$t5[itr], ivd$d5[itr]), Xi[[m]][itr, , drop = FALSE])
      if (is.null(f5)) stop("5-year Cox fit failed in fold ", k, " (", m, ")")
      b <- stats::coef(f5)
      bh <- survival::basehaz(f5, centered = FALSE)
      H0 <- if (any(bh$time <= H)) max(bh$hazard[bh$time <= H]) else 0
      r[ite] <- 1 - exp(-H0 * exp(.fm_lp(Xi[[m]][ite, , drop = FALSE], b)))
      fp <- .cox(survival::Surv(ivd$gap[itr], ivd$event[itr]), Xi[[m]][itr, , drop = FALSE], sv = ivd$stratum[itr])
      lpi[ite] <- .fm_lp(Xi[[m]][ite, , drop = FALSE], if (is.null(fp)) rep(NA, ncol(Xi[[m]])) else stats::coef(fp))
    }
    R[[m]] <- r; LPi[[m]] <- lpi
  }
  R <- do.call(cbind, R); LPi <- do.call(cbind, LPi)

  # ---- estimators on fixed predictions ----
  .G <- function(t, d) { cf <- survival::survfit(survival::Surv(t, 1 - d) ~ 1)
    stats::stepfun(cf$time, c(1, cf$surv)) }
  # t, d UNCAPPED: everyone event-free at H is censored there in the capped data, which
  # would drive G(H) to 0
  .w <- function(t, d, G) { case <- d == 1 & t <= H; ctrl <- t > H
    w <- numeric(length(t)); w[case] <- 1 / pmax(G(pmax(t[case] - 1e-8, 0)), 1e-8)
    w[ctrl] <- 1 / pmax(G(H), 1e-8); list(case = case, ctrl = ctrl, w = w) }
  .tdauc <- function(cw, mk) { ca <- which(cw$case); co <- which(cw$ctrl)
    if (length(ca) < 10 || length(co) < 10) return(NA_real_)
    sj <- sort(mk[co]); mi <- mk[ca]
    n_lt <- findInterval(mi, sj, left.open = TRUE); n_le <- findInterval(mi, sj)
    sum(cw$w[ca] * (n_lt + 0.5 * (n_le - n_lt))) / (sum(cw$w[ca]) * length(sj)) }
  .brier <- function(cw, r) sum(cw$w * ifelse(cw$case, (1 - r)^2, r^2)) / length(r)
  .cpwp <- function(i, lp) { if (length(unique(lp[i])) < 2) return(0.5)
    tryCatch(unname(survival::concordance(survival::Surv(ivd$gap[i], ivd$event[i]) ~ lp[i] + strata(ivd$stratum[i]),
                                          reverse = TRUE)$concordance), error = function(e) NA_real_) }
  .km_risk <- function(i) { s <- survival::survfit(survival::Surv(ivd$t5[i], ivd$d5[i]) ~ 1)
    1 - (if (any(s$time <= H)) min(s$surv[s$time <= H]) else 1) }

  # censoring from the uncapped gaps (capped data would leave no one event-free beyond H)
  G <- .G(ivd$gap, ivd$event); cw <- .w(ivd$gap, ivd$event, G)
  all_i <- seq_len(nrow(per)); all_iv <- seq_len(nrow(ivd))
  obs_risk <- .km_risk(all_iv)
  base <- sapply(colnames(R), function(m) c(tdAUC = .tdauc(cw, R[, m]), Cpwp = .cpwp(all_iv, LPi[, m]),
                                            Brier = .brier(cw, R[, m])))
  # comparisons: each model vs Null, and the two "what does X add to Y" pairs
  PAIRS <- list(c("Null + EAU", "Null"), c("Null + PRS", "Null"), c("Null + EAU + PRS", "Null"),
                c("Null + EAU + PRS", "Null + EAU"), c("Null + EAU + PRS", "Null + PRS"))
  cuts <- if (is.null(nri_cuts)) unname(stats::quantile(R[, "Null"], c(1, 2) / 3)) else nri_cuts
  # reclassification on the null-model tertiles, plus the categorical NRI on the clinical bands
  .rc <- function(case, ctrl, w, r0, r1) c(.fm_reclass(case, ctrl, w, r0, r1, cuts),
                                           .fm_reclass(case, ctrl, w, r0, r1, nri_clin)[1:3])
  RC_NAMES <- c(.FM_RECLASS_NAMES, "NRIclin_events", "NRIclin_nonevents", "NRIclin")
  idx_iv <- split(all_iv, ivd$IID)[per$IID]
  set.seed(seed)
  bs <- replicate(B, {
    i <- sample.int(nrow(per), replace = TRUE); ii <- unlist(idx_iv[i], use.names = FALSE)
    Gb <- .G(ivd$gap[ii], ivd$event[ii]); cwb <- .w(ivd$gap[ii], ivd$event[ii], Gb)
    a <- sapply(colnames(R), function(m) .tdauc(cwb, R[ii, m])); cc <- sapply(colnames(LPi), function(m) .cpwp(ii, LPi[, m]))
    c(unlist(lapply(PAIRS, function(p) c(a[p[1]] - a[p[2]], cc[p[1]] - cc[p[2]],
                                         .rc(cwb$case, cwb$ctrl, cwb$w, R[ii, p[2]], R[ii, p[1]])))),
      a, cc)
  })
  npair <- 2 + length(RC_NAMES)
  ci_of <- function(row) .fm_ci(bs[row, ])

  models <- do.call(rbind, lapply(seq_along(MODELS), function(j) {
    m <- names(MODELS)[j]; r <- R[, m]
    cll <- log(-log(pmax(1 - r, 1e-12))); fs <- tryCatch(survival::coxph(survival::Surv(ivd$t5, ivd$d5) ~ cll), error = function(e) NULL)
    row <- data.frame(model = m, N = nrow(per), events_5y = sum(ivd$d5), followed_5y = sum(ivd$gap > H),
                      intervals = nrow(ivd), events_all = sum(ivd$event))
    for (nm in names(hr[[m]])) { v <- hr[[m]][[nm]]
      row[[nm]] <- v[1]; row[[paste0(nm, "_lo")]] <- v[2]; row[[paste0(nm, "_hi")]] <- v[3]; row[[sub("^HR", "P", nm)]] <- v[4] }
    pa <- length(PAIRS) * npair
    row$tdAUC_5y <- base["tdAUC", m]; q <- ci_of(pa + j); row$tdAUC_5y_lo <- q[1]; row$tdAUC_5y_hi <- q[2]
    row$C_pwp <- base["Cpwp", m]; q <- ci_of(pa + length(MODELS) + j); row$C_pwp_lo <- q[1]; row$C_pwp_hi <- q[2]
    row$Brier_5y <- base["Brier", m]; row$E_O_5y <- mean(r) / obs_risk
    row$cal_slope_5y <- if (is.null(fs)) NA else unname(stats::coef(fs))
    row
  }))
  reclass <- do.call(rbind, lapply(seq_along(PAIRS), function(k) {
    p <- PAIRS[[k]]; off <- (k - 1) * npair
    est <- c(base["tdAUC", p[1]] - base["tdAUC", p[2]], base["Cpwp", p[1]] - base["Cpwp", p[2]],
             .rc(cw$case, cw$ctrl, cw$w, R[, p[2]], R[, p[1]]))
    row <- data.frame(comparison = sprintf("%s vs %s", p[1], p[2]), cuts = paste(signif(cuts, 3), collapse = ";"),
                      cuts_clin = paste(nri_clin, collapse = ";"))
    for (j in seq_len(npair)) {
      nm <- c("dtdAUC_5y", "dC_pwp", RC_NAMES)[j]; q <- ci_of(off + j)
      row[[nm]] <- est[j]; row[[paste0(nm, "_lo")]] <- q[1]; row[[paste0(nm, "_hi")]] <- q[2]
    }
    row
  }))

  calib <- do.call(rbind, lapply(colnames(R), function(m) {
    g <- .fm_calib_groups(R[, m], .km_risk, n_grp, min_n)
    if (is.null(g)) NULL else cbind(model = m, g)
  }))
  pts <- seq(0.01, min(0.8, max(R) * 0.95), by = 0.01)
  dca <- do.call(rbind, lapply(pts, function(pt) {
    od <- pt / (1 - pt)
    nb <- sapply(colnames(R), function(m) { f <- R[, m] >= pt
      sum(cw$w * (cw$case & f)) / nrow(ivd) - sum(cw$w * (cw$ctrl & f)) / nrow(ivd) * od })
    data.frame(threshold = pt, model = c("Treat all", "Treat none", colnames(R)),
               net_benefit = c(obs_risk - (1 - obs_risk) * od, 0, nb))
  }))
  list(models = models, reclass = reclass, calib = calib, dca = dca)
}
