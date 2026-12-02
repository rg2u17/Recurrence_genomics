# =============================================================================
# score_pair_compare.R -- paired comparison of two polygenic scores on the four-model
# tables' own cross-validated predictions.
# -----------------------------------------------------------------------------
# Defines occ_pair_compare() and rec_pair_compare(). Needs four_model_tables.R loaded first
# (.fm_z, .fm_folds, .fm_design, .fm_lp). Sourced from ~/ by 09_prs_case_control (section 9c).
# Same participants, folds (seed), within-ancestry standardisation and null models as
# occ_two_model / rec_four_model, so each score's AUC / C here equals its value in the
# four-model tables. The two scores are compared in the people who have both.
#   occurrence  Null + A vs Null + B: AUC of each (DeLong CI), difference B - A with the
#               paired DeLong CI and p
#   recurrence  Null + A vs Null + B, and Null + EAU + A vs Null + EAU + B: Harrell's C
#               (PWP gap-time, pairs within event number) and the IPCW 5-year time-dependent
#               AUC (any-event: every transition, as rec_four_model) of each, difference B - A
#               with a participant-bootstrap CI (B replicates) and a normal-approximation p
#               from the bootstrap SE
# Small cells: counts under min_n are blanked by the caller, as for the four-model tables.
# =============================================================================

occ_pair_compare <- function(d, covs, anc_adjust = FALSE, K = 5L, seed = 1L) {
  d <- as.data.frame(d)
  d <- d[stats::complete.cases(d[, c("Y", "anc", "prsA", "prsB", covs)]), , drop = FALSE]
  if (sum(d$Y == 1) < 50 || sum(d$Y == 0) < 50) return(NULL)
  d$anc <- as.character(d$anc); d$zA <- .fm_z(d$prsA, d$anc); d$zB <- .fm_z(d$prsB, d$anc)
  covs <- covs[vapply(covs, function(v) length(unique(d[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(d$anc)) > 1) { d$anc_f <- factor(d$anc); covs <- c(covs, "anc_f") }
  MODELS <- list(A = c(covs, "zA"), B = c(covs, "zB"))
  fold <- .fm_folds(paste(d$Y, d$anc), K, seed)
  R <- sapply(MODELS, function(t) {
    X <- .fm_design(d, t); r <- numeric(nrow(d))
    for (k in seq_len(K)) {
      tr <- fold != k; te <- !tr
      fit <- stats::glm.fit(cbind(1, X[tr, , drop = FALSE]), d$Y[tr], family = stats::binomial())
      b <- fit$coefficients; b[!is.finite(b)] <- 0
      r[te] <- stats::plogis(drop(cbind(1, X[te, , drop = FALSE]) %*% b))
    }
    r
  })
  ra <- pROC::roc(d$Y, R[, "A"], quiet = TRUE, direction = "<")
  rb <- pROC::roc(d$Y, R[, "B"], quiet = TRUE, direction = "<")
  rt <- pROC::roc.test(rb, ra, method = "delong", paired = TRUE)
  dA <- as.numeric(rb$auc) - as.numeric(ra$auc)
  se <- if (is.finite(rt$statistic) && rt$statistic != 0) abs(dA / as.numeric(rt$statistic)) else NA_real_
  ca <- as.numeric(pROC::ci.auc(ra, method = "delong")); cb <- as.numeric(pROC::ci.auc(rb, method = "delong"))
  data.frame(comparison = "vs null", N = nrow(d), cases = sum(d$Y == 1), events_all = NA_integer_,
             metric = "AUC", A = ca[2], A_lo = ca[1], A_hi = ca[3], B = cb[2], B_lo = cb[1], B_hi = cb[3],
             diff = dA, diff_lo = dA - 1.96 * se, diff_hi = dA + 1.96 * se, p = rt$p.value)
}

rec_pair_compare <- function(per, iv, covs, H = 5, anc_adjust = FALSE, K = 5L, B = 200L, seed = 1L) {
  per <- as.data.frame(per); iv <- as.data.frame(iv)
  per <- per[stats::complete.cases(per[, c("IID", "anc", "time", "status", "eau", "prsA", "prsB", covs)]) & per$time > 0, , drop = FALSE]
  per$IID <- as.character(per$IID); per$anc <- as.character(per$anc)
  per$zA <- .fm_z(per$prsA, per$anc); per$zB <- .fm_z(per$prsB, per$anc)
  per$t5 <- pmin(per$time, H); per$d5 <- as.integer(per$status == 1 & per$time <= H)
  if (sum(per$d5) < 50 || sum(per$time >= H) < 50) return(NULL)
  covs <- covs[vapply(covs, function(v) length(unique(per[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(per$anc)) > 1) {
    big <- names(which(table(per$anc) >= 10 * K))
    per$anc_f <- factor(ifelse(per$anc %in% big, per$anc, "other")); covs <- c(covs, "anc_f")
  }
  ivd <- merge(iv[, c("IID", "gap", "event", "stratum", "eau")],
               per[, c("IID", setdiff(covs, "eau"), "zA", "zB")], by = "IID")
  ivd <- ivd[stats::complete.cases(ivd) & ivd$gap > 0, , drop = FALSE]
  # 5-year outcome per transition (any-event, as rec_four_model)
  ivd$t5 <- pmin(ivd$gap, H); ivd$d5 <- as.integer(ivd$event == 1 & ivd$gap <= H)
  if (sum(ivd$d5) < 50 || sum(ivd$gap > H) < 50) return(NULL)
  if (!length(unique(per$eau)) > 1) return(NULL)
  MODELS <- list(`Null + A` = c(covs, "zA"), `Null + B` = c(covs, "zB"),
                 `Null + EAU + A` = c(covs, "eau", "zA"), `Null + EAU + B` = c(covs, "eau", "zB"))
  Xi <- lapply(MODELS, function(t) .fm_design(ivd, t))
  .cox <- function(y, X, sv = NULL) tryCatch(
    if (is.null(sv)) survival::coxph(y ~ X, ties = "breslow") else survival::coxph(y ~ X + survival::strata(sv), ties = "breslow"),
    error = function(e) NULL)
  # cross-validated 5-year risk and PWP linear predictors, exactly as rec_four_model
  fold <- .fm_folds(paste(per$d5, per$anc), K, seed)
  ifold <- fold[match(ivd$IID, per$IID)]
  R <- LPi <- list()
  for (m in names(MODELS)) {
    r <- numeric(nrow(ivd)); lpi <- numeric(nrow(ivd))
    for (k in seq_len(K)) {
      itr <- ifold != k; ite <- !itr
      f5 <- .cox(survival::Surv(ivd$t5[itr], ivd$d5[itr]), Xi[[m]][itr, , drop = FALSE])
      if (is.null(f5)) stop("5-year Cox fit failed in fold ", k, " (", m, ")")
      bh <- survival::basehaz(f5, centered = FALSE)
      H0 <- if (any(bh$time <= H)) max(bh$hazard[bh$time <= H]) else 0
      r[ite] <- 1 - exp(-H0 * exp(.fm_lp(Xi[[m]][ite, , drop = FALSE], stats::coef(f5))))
      fp <- .cox(survival::Surv(ivd$gap[itr], ivd$event[itr]), Xi[[m]][itr, , drop = FALSE], ivd$stratum[itr])
      lpi[ite] <- .fm_lp(Xi[[m]][ite, , drop = FALSE], if (is.null(fp)) rep(NA, ncol(Xi[[m]])) else stats::coef(fp))
    }
    R[[m]] <- r; LPi[[m]] <- lpi
  }
  R <- do.call(cbind, R); LPi <- do.call(cbind, LPi)
  .G <- function(t, d) { cf <- survival::survfit(survival::Surv(t, 1 - d) ~ 1)
    stats::stepfun(cf$time, c(1, cf$surv)) }
  .w <- function(t, d, G) { case <- d == 1 & t <= H; ctrl <- t > H
    w <- numeric(length(t)); w[case] <- 1 / pmax(G(pmax(t[case] - 1e-8, 0)), 1e-8)
    w[ctrl] <- 1 / pmax(G(H), 1e-8); list(case = case, ctrl = ctrl, w = w) }
  .tdauc <- function(cw, mk) { ca <- which(cw$case); co <- which(cw$ctrl)
    if (length(ca) < 10 || length(co) < 10) return(NA_real_)
    sj <- sort(mk[co]); mi <- mk[ca]
    n_lt <- findInterval(mi, sj, left.open = TRUE); n_le <- findInterval(mi, sj)
    sum(cw$w[ca] * (n_lt + 0.5 * (n_le - n_lt))) / (sum(cw$w[ca]) * length(sj)) }
  .cpwp <- function(i, lp) { if (length(unique(lp[i])) < 2) return(0.5)
    tryCatch(unname(survival::concordance(survival::Surv(ivd$gap[i], ivd$event[i]) ~ lp[i] + strata(ivd$stratum[i]),
                                          reverse = TRUE)$concordance), error = function(e) NA_real_) }
  cw <- .w(ivd$gap, ivd$event, .G(ivd$gap, ivd$event))
  all_iv <- seq_len(nrow(ivd))
  est <- c(sapply(colnames(R), function(m) .tdauc(cw, R[, m])), sapply(colnames(LPi), function(m) .cpwp(all_iv, LPi[, m])))
  names(est) <- c(paste("td", colnames(R)), paste("C", colnames(LPi)))
  idx_iv <- split(all_iv, ivd$IID)[per$IID]
  set.seed(seed)
  bs <- replicate(B, {
    i <- sample.int(nrow(per), replace = TRUE); ii <- unlist(idx_iv[i], use.names = FALSE)
    cwb <- .w(ivd$gap[ii], ivd$event[ii], .G(ivd$gap[ii], ivd$event[ii]))
    c(sapply(colnames(R), function(m) .tdauc(cwb, R[ii, m])), sapply(colnames(LPi), function(m) .cpwp(ii, LPi[, m])))
  })
  rownames(bs) <- names(est)
  .row <- function(cmp, metric, key, a, b) {
    a <- paste(key, a); b <- paste(key, b)
    d <- bs[b, ] - bs[a, ]; d <- d[is.finite(d)]; ok <- length(d) >= 50
    q <- if (ok) unname(stats::quantile(d, c(0.025, 0.975))) else c(NA_real_, NA_real_)
    qa <- unname(stats::quantile(bs[a, ], c(0.025, 0.975), na.rm = TRUE))
    qb <- unname(stats::quantile(bs[b, ], c(0.025, 0.975), na.rm = TRUE))
    se <- if (ok) stats::sd(d) else NA_real_; dd <- est[[b]] - est[[a]]
    data.frame(comparison = cmp, N = nrow(per), cases = sum(ivd$d5), events_all = sum(ivd$event),
               metric = metric, A = est[[a]], A_lo = qa[1], A_hi = qa[2], B = est[[b]], B_lo = qb[1], B_hi = qb[2],
               diff = dd, diff_lo = q[1], diff_hi = q[2],
               p = if (is.finite(se) && se > 0) 2 * stats::pnorm(-abs(dd / se)) else NA_real_)
  }
  rbind(.row("vs null", "Harrell's C (PWP)", "C", "Null + A", "Null + B"),
        .row("vs null + EAU", "Harrell's C (PWP)", "C", "Null + EAU + A", "Null + EAU + B"),
        .row("vs null", "5-year td-AUC", "td", "Null + A", "Null + B"),
        .row("vs null + EAU", "5-year td-AUC", "td", "Null + EAU + A", "Null + EAU + B"))
}
