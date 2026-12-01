# pwp_prs_delta_c(): how much a polygenic score adds to a PWP gap-time model's
# C-index, with Harrell's bootstrap optimism correction that REPEATS THE SCORE
# SELECTION inside every replicate.
#
# The same function is used in aou/notebooks/09_prs_case_control.ipynb, so the two
# biobanks are analysed identically.
#
#   D      data frame: one row per interval, with participant_id, gap (> 0), event
#          (0/1), stratum (event number), the null-model covariates and every
#          candidate score column (already standardised)
#   cands  candidate score columns, e.g. the 16 C+T clump x threshold scores of one
#          weights source, or a single LDpred2 score (no selection then)
#   covs   null-model terms, e.g. c("age", "sex", paste0("PC", 1:10)) [+ "eau_high"]
#
# Model: Surv(gap, event) ~ covs [+ score] + strata(stratum). C is Harrell's C of
# the linear predictor, pairs compared within stratum only (as the coxph fit
# reports it). Delta C = C(null + score) - C(null), on the same rows.
#
# Selection: the apparent best score is the candidate with the largest Delta C.
# Optimism: in each of B participant-level bootstrap replicates, refit the null
# and every candidate, choose the replicate's own best, and record
#   (its Delta C in the replicate) - (its Delta C on the original data, using the
#   replicate's coefficients).
# Corrected Delta C = apparent Delta C - mean optimism. 95% CI = corrected +/- 1.96
# x the bootstrap SD of the apparent best score's Delta C (refitted per replicate),
# the same construction as pwp_optimism() in pwp_reporting.R.
pwp_prs_delta_c <- function(D, cands, covs, B = 200L, seed = 42L, ncores = 1L) {
  stopifnot(requireNamespace("survival", quietly = TRUE))
  D <- as.data.frame(D)
  D <- D[stats::complete.cases(D[, c("participant_id", "gap", "event", "stratum", covs, cands)]) &
           D$gap > 0, , drop = FALSE]
  cands <- cands[vapply(cands, function(s) stats::sd(D[[s]]) > 0, logical(1))]
  if (!length(cands) || sum(D$event) < 1) return(NULL)
  covs <- covs[vapply(covs, function(v) length(unique(D[[v]])) > 1, logical(1))]
  stopifnot(all(vapply(D[, c(covs, cands), drop = FALSE], is.numeric, logical(1))))  # numeric terms only
  # backticks: score names such as "..._p1e-4" are not syntactic (unquoted, "p1e-4" parses as p1e - 4)
  .bt  <- function(x) if (length(x)) paste0("`", x, "`") else NULL
  f_of <- function(extra) stats::as.formula(paste("survival::Surv(gap, event) ~",
                                                  paste(c(.bt(covs), .bt(extra), "strata(stratum)"), collapse = " + ")))
  .fit <- function(f, d) tryCatch(survival::coxph(f, data = d, ties = "breslow"), error = function(e) NULL)
  # Harrell's C of a linear predictor on data d, within strata
  .c <- function(lp, d) {
    if (length(unique(lp)) < 2) return(0.5)
    tryCatch(unname(survival::concordance(survival::Surv(d$gap, d$event) ~ lp + strata(d$stratum),
                                          reverse = TRUE)$concordance), error = function(e) NA_real_)
  }
  # linear predictor = covariates x coefficients. Every term is a numeric column here
  # (predict.coxph would re-evaluate the fitting data by name, which fails inside
  # this function); a coefficient dropped for collinearity counts as 0.
  .lp <- function(m, d) { b <- stats::coef(m); b[!is.finite(b)] <- 0
    as.numeric(as.matrix(d[, gsub("`", "", names(b)), drop = FALSE]) %*% b) }

  # ---- apparent ----
  m0 <- .fit(f_of(NULL), D); if (is.null(m0)) return(NULL)
  C0 <- .c(.lp(m0, D), D)
  fits <- lapply(cands, function(s) .fit(f_of(s), D))
  C1 <- vapply(fits, function(m) if (is.null(m)) NA_real_ else .c(.lp(m, D), D), numeric(1))
  dC <- C1 - C0
  k  <- which.max(dC); best <- cands[k]
  # HR per SD of the chosen score, robust SE clustered on participant
  mh <- tryCatch(survival::coxph(stats::update(f_of(best), . ~ . + cluster(participant_id)), data = D,
                                 ties = "breslow"), error = function(e) NULL)
  hr <- if (is.null(mh)) rep(NA_real_, 4) else {
    sm <- summary(mh); i <- match(best, gsub("`", "", rownames(sm$conf.int)))
    c(sm$conf.int[i, 1], sm$conf.int[i, 3], sm$conf.int[i, 4], sm$coefficients[i, ncol(sm$coefficients)]) }

  # ---- bootstrap: refit, re-select, evaluate on the original data ----
  ids <- unique(D$participant_id); idx <- split(seq_len(nrow(D)), D$participant_id)
  one <- function(b) {
    set.seed(seed + b)
    rows <- unlist(idx[as.character(sample(ids, length(ids), replace = TRUE))], use.names = FALSE)
    Db <- D[rows, , drop = FALSE]
    m0b <- .fit(f_of(NULL), Db); if (is.null(m0b)) return(c(NA, NA))
    C0b <- .c(.lp(m0b, Db), Db); C0o <- .c(.lp(m0b, D), D)
    fb  <- lapply(cands, function(s) .fit(f_of(s), Db))
    dCb <- vapply(fb, function(m) if (is.null(m)) NA_real_ else .c(.lp(m, Db), Db) - C0b, numeric(1))
    if (all(is.na(dCb))) return(c(NA, NA))
    kb  <- which.max(dCb)
    dCo <- .c(.lp(fb[[kb]], D), D) - C0o
    c(optimism = dCb[kb] - dCo, dC_star = dCb[k])
  }
  res <- if (ncores > 1 && .Platform$OS.type == "unix") parallel::mclapply(seq_len(B), one, mc.cores = ncores)
         else lapply(seq_len(B), one)
  res <- do.call(rbind, lapply(res, function(x) if (is.numeric(x) && length(x) == 2) x else c(NA, NA)))
  ok  <- stats::complete.cases(res)
  opt <- mean(res[ok, 1]); se <- stats::sd(res[ok, 2])
  data.frame(best = best, n_candidates = length(cands),
             N = length(ids), intervals = nrow(D), events = sum(D$event),
             C_null = C0, C_prs = C1[k], dC_apparent = dC[k],
             optimism = opt, dC_corrected = dC[k] - opt,
             dC_lo = dC[k] - opt - 1.96 * se, dC_hi = dC[k] - opt + 1.96 * se,
             C_prs_corrected = C1[k] - opt,
             HR_per_SD = hr[1], HR_lo = hr[2], HR_hi = hr[3], HR_p = hr[4],
             B = B, B_ok = sum(ok), row.names = NULL)
}
