# =============================================================================
# score_ratio_compare.R -- paired test of the difference between two polygenic scores' odds ratios
# (occurrence) or hazard ratios (recurrence), coding by coding.
# -----------------------------------------------------------------------------
# Defines occ_ratio_compare() and rec_ratio_compare(). Needs four_model_tables.R (.fm_z,
# .fm_design) and prs_splits.R (.ps_q, .ps_quint) loaded first. Sourced from ~/ by
# 09_prs_case_control (section 10e).
#
# The two estimates are correlated (same participants, correlated scores), so their CIs
# cannot simply be compared and a test that treats them as independent is conservative.
#
# Method: the models are exactly prs_splits.R's (occ_splits: logistic vs the null model; rec_splits: PWP
# gap-time vs the null model + EAU, robust SE clustered on participant), fitted once per score. Each fit's
# per-participant influence function for the score coefficient(s) is kept (logistic: score contribution x
# inverse information; Cox: dfbeta residuals summed within participant). The covariance of the two
# coefficients is the cross-product of the two influence functions over participants (zero for a participant
# outside one model, e.g. top 5% vs Q3, where each score selects its own people) -- the stacked / joint
# sandwich estimator (as Stata's suest), the analytic counterpart of a paired participant bootstrap. Then
#   log ratio = b_B - b_A, Var = V_A + V_B - 2 Cov_AB, Wald z, p, 95% CI; ratio = OR_B / OR_A (or HR).
# B = the score of interest, A = comparator, so ratio > 1: B's OR / HR is larger. For codings below the
# reference (Q1, Q2 vs Q3) a STRONGER score has a ratio < 1.
# Codings: per SD; Q1, Q2, Q4, Q5 vs Q3; top 5% vs Q3 (Cao et al. 2025); top 25% and top 5% vs the rest.
# Every OR / HR reported for each score equals its value in prs_splits_*_aou.csv (same people and model).
# =============================================================================

RC_SPLITS <- c("Per SD", "Q1 vs Q3", "Q2 vs Q3", "Q4 vs Q3", "Q5 vs Q3", "Top 5% vs Q3", "Top 25%", "Top 5%")

# influence of a logistic fit's coefficients, one row per participant of the full data (zero outside `rows`)
.rc_if_glm <- function(fit, n, rows) {
  X <- stats::model.matrix(fit); IF <- (X * (fit$y - stats::fitted(fit))) %*% stats::vcov(fit)
  out <- matrix(0, n, ncol(IF), dimnames = list(NULL, colnames(X))); out[rows, ] <- IF; out
}
# influence of a Cox fit's coefficients: dfbeta residuals summed within participant, aligned to `ids`
.rc_if_cox <- function(fit, cl, ids) {
  D <- stats::residuals(fit, type = "dfbeta"); if (is.null(dim(D))) D <- matrix(D, ncol = 1)
  colnames(D) <- names(stats::coef(fit)); S <- rowsum(D, as.character(cl))
  out <- matrix(0, length(ids), ncol(D), dimnames = list(NULL, colnames(D)))
  m <- match(rownames(S), ids); out[m, ] <- S; out
}
# one coding: estimates of both scores (with each fit's own reported CI), and the paired ratio
.rc_row <- function(split, bA, seA, pA, bB, seB, pB, ifA, ifB) {
  vA <- sum(ifA^2); vB <- sum(ifB^2); cAB <- sum(ifA * ifB)
  d <- bB - bA; se <- sqrt(max(vA + vB - 2 * cAB, 0))
  data.frame(split = split,
             est_A = exp(bA), lo_A = exp(bA - 1.96 * seA), hi_A = exp(bA + 1.96 * seA), p_A = pA,
             est_B = exp(bB), lo_B = exp(bB - 1.96 * seB), hi_B = exp(bB + 1.96 * seB), p_B = pB,
             ratio = exp(d), ratio_lo = exp(d - 1.96 * se), ratio_hi = exp(d + 1.96 * se),
             p = 2 * stats::pnorm(-abs(d / se)), corr = cAB / sqrt(vA * vB),
             p_if_independent = 2 * stats::pnorm(-abs(d / sqrt(seA^2 + seB^2))))
}
# the coding variables of a score, as prs_splits.R builds them (q within ancestry)
.rc_codes <- function(prs, anc) {
  q <- .ps_q(prs, anc); qf <- .ps_quint(q)
  list(z = .fm_z(prs, anc), qf = qf, t5 = ifelse(q >= 0.95, 1L, ifelse(qf == "Q3", 0L, NA_integer_)),
       top25 = as.integer(q >= 0.75), top5 = as.integer(q >= 0.95))
}

# =============================================================================
# Occurrence: d has Y (0/1), anc, the covariates, prsA (comparator) and prsB (Updated MA)
# =============================================================================
occ_ratio_compare <- function(d, covs, anc_adjust = FALSE, min_n = 20L) {
  d <- as.data.frame(d)
  d <- d[stats::complete.cases(d[, c("Y", "anc", "prsA", "prsB", covs)]), , drop = FALSE]
  if (sum(d$Y == 1) < 50 || sum(d$Y == 0) < 50) return(NULL)
  d$anc <- as.character(d$anc)
  covs <- covs[vapply(covs, function(v) length(unique(d[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(d$anc)) > 1) { d$anc_f <- factor(d$anc); covs <- c(covs, "anc_f") }
  X0 <- .fm_design(d, covs); n <- nrow(d); Y <- d$Y
  cA <- .rc_codes(d$prsA, d$anc); cB <- .rc_codes(d$prsB, d$anc)
  .fit <- function(x, rows = seq_len(n)) {
    f <- if (length(rows) == n) stats::glm(Y ~ X0 + x, family = stats::binomial) else
      stats::glm(Y[rows] ~ X0[rows, , drop = FALSE] + x[rows], family = stats::binomial)
    list(cf = summary(f)$coefficients, IF = .rc_if_glm(f, n, rows))
  }
  .one <- function(split, fA, fB, tA, tB) {
    if (is.null(fA) || is.null(fB) || !tA %in% rownames(fA$cf) || !tB %in% rownames(fB$cf)) return(NULL)
    .rc_row(split, fA$cf[tA, 1], fA$cf[tA, 2], fA$cf[tA, 4], fB$cf[tB, 1], fB$cf[tB, 2], fB$cf[tB, 4],
            fA$IF[, tA], fB$IF[, tB])
  }
  last <- function(f) rownames(f$cf)[nrow(f$cf)]
  out <- list(); nh <- list()
  fA <- .fit(cA$z); fB <- .fit(cB$z); out[[1]] <- .one("Per SD", fA, fB, last(fA), last(fB))
  fA <- .fit(cA$qf); fB <- .fit(cB$qf)
  for (k in c("Q1", "Q2", "Q4", "Q5")) {
    out[[length(out) + 1]] <- .one(paste(k, "vs Q3"), fA, fB, paste0("x", k), paste0("x", k))
    nh[[paste(k, "vs Q3")]] <- c(sum(cA$qf == k), sum(cB$qf == k))
  }
  s5A <- which(!is.na(cA$t5)); s5B <- which(!is.na(cB$t5))
  if (min(sum(cA$t5 == 1L, na.rm = TRUE), sum(cA$t5 == 0L, na.rm = TRUE),
          sum(cB$t5 == 1L, na.rm = TRUE), sum(cB$t5 == 0L, na.rm = TRUE)) >= min_n) {
    fA <- .fit(cA$t5, s5A); fB <- .fit(cB$t5, s5B)
    out[[length(out) + 1]] <- .one("Top 5% vs Q3", fA, fB, last(fA), last(fB))
    nh[["Top 5% vs Q3"]] <- c(sum(cA$t5 == 1L, na.rm = TRUE), sum(cB$t5 == 1L, na.rm = TRUE))
  }
  for (s in c("Top 25%", "Top 5%")) {
    hA <- if (s == "Top 25%") cA$top25 else cA$top5; hB <- if (s == "Top 25%") cB$top25 else cB$top5
    if (min(sum(hA), n - sum(hA), sum(hB), n - sum(hB)) < min_n) next
    fA <- .fit(hA); fB <- .fit(hB); out[[length(out) + 1]] <- .one(s, fA, fB, last(fA), last(fB))
    nh[[s]] <- c(sum(hA), sum(hB))
  }
  r <- do.call(rbind, out); if (is.null(r)) return(NULL)
  r$n_high_A <- vapply(r$split, function(s) if (is.null(nh[[s]])) NA_real_ else nh[[s]][1], numeric(1))
  r$n_high_B <- vapply(r$split, function(s) if (is.null(nh[[s]])) NA_real_ else nh[[s]][2], numeric(1))
  cbind(N = n, cases = sum(Y == 1), r)
}

# =============================================================================
# Recurrence: per (IID, anc, time, status, the covariates, prsA, prsB) and iv (IID, tstart, tstop, event,
# stratum, eau), as rec_splits(); PWP gap time vs the null model + EAU
# =============================================================================
rec_ratio_compare <- function(per, iv, covs, H = 5, anc_adjust = FALSE, K = 5L, min_n = 20L) {
  per <- as.data.frame(per); iv <- as.data.frame(iv)
  per <- per[stats::complete.cases(per[, c("IID", "anc", "time", "status", "prsA", "prsB", covs)]) & per$time > 0, , drop = FALSE]
  per$IID <- as.character(per$IID); per$anc <- as.character(per$anc)
  d5 <- as.integer(per$status == 1 & per$time <= H)
  if (sum(d5) < 50 || sum(per$time > H) < 50) return(NULL)
  covs <- covs[vapply(covs, function(v) length(unique(per[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(per$anc)) > 1) {
    big <- names(which(table(per$anc) >= 10 * K))
    per$anc_f <- factor(ifelse(per$anc %in% big, per$anc, "other")); covs <- c(covs, "anc_f")
  }
  iv <- iv[iv$IID %in% per$IID & iv$tstop > iv$tstart & !is.na(iv$eau), ]
  iv$gap <- iv$tstop - iv$tstart; pidx <- match(iv$IID, per$IID)
  X0i <- cbind(.fm_design(per, covs)[pidx, , drop = FALSE], eau = as.numeric(iv$eau))
  yi <- survival::Surv(iv$gap, iv$event); ids <- per$IID
  cA <- .rc_codes(per$prsA, per$anc); cB <- .rc_codes(per$prsB, per$anc)
  .fit <- function(xp) {
    xi <- xp[pidx]; r <- which(!is.na(xi))
    f <- tryCatch(survival::coxph(yi[r] ~ X0i[r, , drop = FALSE] + xi[r] + survival::strata(iv$stratum[r]),
                                  cluster = iv$IID[r], ties = "breslow"), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    cf <- summary(f)$coefficients; rownames(cf) <- names(stats::coef(f))
    list(cf = cf, IF = .rc_if_cox(f, iv$IID[r], ids))
  }
  .one <- function(split, fA, fB, tA, tB) {
    if (is.null(fA) || is.null(fB) || !tA %in% rownames(fA$cf) || !tB %in% rownames(fB$cf)) return(NULL)
    se <- if ("robust se" %in% colnames(fA$cf)) "robust se" else "se(coef)"; pc <- ncol(fA$cf)
    .rc_row(split, fA$cf[tA, "coef"], fA$cf[tA, se], fA$cf[tA, pc], fB$cf[tB, "coef"], fB$cf[tB, se], fB$cf[tB, pc],
            fA$IF[, tA], fB$IF[, tB])
  }
  last <- function(f) rownames(f$cf)[nrow(f$cf)]
  out <- list(); nh <- list()
  fA <- .fit(cA$z); fB <- .fit(cB$z)
  if (!is.null(fA) && !is.null(fB)) out[[1]] <- .one("Per SD", fA, fB, last(fA), last(fB))
  fA <- .fit(cA$qf); fB <- .fit(cB$qf)
  for (k in c("Q1", "Q2", "Q4", "Q5")) {
    out[[length(out) + 1]] <- .one(paste(k, "vs Q3"), fA, fB, paste0("xi[r]", k), paste0("xi[r]", k))
    nh[[paste(k, "vs Q3")]] <- c(sum(cA$qf == k), sum(cB$qf == k))
  }
  if (min(sum(cA$t5 == 1L, na.rm = TRUE), sum(cA$t5 == 0L, na.rm = TRUE),
          sum(cB$t5 == 1L, na.rm = TRUE), sum(cB$t5 == 0L, na.rm = TRUE)) >= min_n) {
    fA <- .fit(cA$t5); fB <- .fit(cB$t5)
    out[[length(out) + 1]] <- .one("Top 5% vs Q3", fA, fB, last(fA), last(fB))
    nh[["Top 5% vs Q3"]] <- c(sum(cA$t5 == 1L, na.rm = TRUE), sum(cB$t5 == 1L, na.rm = TRUE))
  }
  for (s in c("Top 25%", "Top 5%")) {
    hA <- if (s == "Top 25%") cA$top25 else cA$top5; hB <- if (s == "Top 25%") cB$top25 else cB$top5
    if (min(sum(hA), nrow(per) - sum(hA), sum(hB), nrow(per) - sum(hB)) < min_n) next
    fA <- .fit(hA); fB <- .fit(hB); out[[length(out) + 1]] <- .one(s, fA, fB, last(fA), last(fB))
    nh[[s]] <- c(sum(hA), sum(hB))
  }
  r <- do.call(rbind, out); if (is.null(r)) return(NULL)
  r$n_high_A <- vapply(r$split, function(s) if (is.null(nh[[s]])) NA_real_ else nh[[s]][1], numeric(1))
  r$n_high_B <- vapply(r$split, function(s) if (is.null(nh[[s]])) NA_real_ else nh[[s]][2], numeric(1))
  cbind(N = nrow(per), events_all = sum(iv$event), r)
}
