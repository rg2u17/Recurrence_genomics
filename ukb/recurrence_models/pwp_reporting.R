# Reporting helpers for PWP event-stratified recurrent-event models: stratum table, per-stratum
# C-index, stratum truncation sensitivity, PH check, absolute risk + decision curve, bootstrap
# optimism correction. Sourced by 01_prognostic_accuracy_grid_search.Rmd,
# 04_prognostic_accuracy_with_prs.Rmd, 02_pwp_uncapped_sensitivity.R and 03_pwp_presentation_effect.R.
# PWP is a conditional model (hazard of event k given k-1 events and still at risk), so everything
# here describes conditional next-event risk, not the expected number of events.

# ---- 1. stratum structure ---------------------------------------------------
# Strata thin out as event number rises; this table shows which strata carry the analysis.
pwp_stratum_table <- function(data, stratum = "from_event_num", event = "event",
                              id = "participant_id", time = "gap") {
  s <- as.integer(data[[stratum]])
  out <- do.call(rbind, lapply(sort(unique(s)), function(k) {
    ix <- s == k
    data.frame(stratum = k,
               participants = length(unique(data[[id]][ix])),
               at_risk_intervals = sum(ix),
               events = sum(data[[event]][ix] == 1, na.rm = TRUE),
               median_gap_yrs = round(stats::median(data[[time]][ix], na.rm = TRUE), 2))
  }))
  out$pct_events <- round(100 * out$events / sum(out$events), 1)
  out$estimable  <- ifelse(out$events >= 10 & out$at_risk_intervals >= 20, "yes", "NO")
  out
}

# ---- 2. per-stratum discrimination -----------------------------------------
# survival::concordance() on a stratified fit pools pairs within strata into one number; this
# reports the C-index of each stratum as well.
.pwp_lp <- function(fit, data) {                      # uncentred linear predictor
  cf <- stats::coef(fit); cf <- cf[is.finite(cf)]
  if (!length(cf)) return(rep(0, nrow(data)))
  # Design matrix from the model's own terms, so factor covariates (coefficients such as
  # cc_group1/cc_group2) are handled; matching names to columns works only for numeric ones.
  tm <- tryCatch(stats::delete.response(stats::terms(fit)), error = function(e) NULL)
  X  <- if (is.null(tm)) NULL else
    tryCatch(stats::model.matrix(tm, data = data), error = function(e) NULL)
  if (!is.null(X) && all(names(cf) %in% colnames(X))) {
    # model.matrix drops incomplete rows; map back so lp stays nrow(data) long
    rows <- if (nrow(X) == nrow(data)) seq_len(nrow(data))
            else match(rownames(X), rownames(as.data.frame(data)))
    if (!anyNA(rows)) {
      lp <- rep(NA_real_, nrow(data))
      lp[rows] <- as.numeric(X[, names(cf), drop = FALSE] %*% cf)
      if (all(is.na(lp))) return(rep(0, nrow(data)))
      if (anyNA(lp)) lp[is.na(lp)] <- mean(lp, na.rm = TRUE)  # dropped -> cohort mean
      return(lp)
    }
  }
  keep <- intersect(names(cf), names(data))           # fallback: numeric covariates
  if (!length(keep)) return(rep(0, nrow(data)))
  X <- data.matrix(data[, keep, drop = FALSE])
  if (anyNA(X)) { mu <- colMeans(X, na.rm = TRUE)
                  ix <- which(is.na(X), arr.ind = TRUE); X[ix] <- mu[ix[, 2]] }
  as.numeric(X %*% cf[keep])
}
pwp_stratum_cindex <- function(fit, data, stratum = "from_event_num",
                               time = "gap", status = "event", min_events = 10L) {
  lp <- .pwp_lp(fit, data)
  s  <- as.integer(data[[stratum]])
  rows <- lapply(sort(unique(s)), function(k) {
    ix <- s == k & is.finite(lp) & is.finite(data[[time]]) & data[[time]] > 0
    ev <- sum(data[[status]][ix] == 1, na.rm = TRUE)
    if (ev < min_events || length(unique(lp[ix])) < 2L)
      return(data.frame(stratum = k, n = sum(ix), events = ev,
                        c_index = NA_real_, lo = NA_real_, hi = NA_real_))
    d <- data.frame(.t = data[[time]][ix], .d = data[[status]][ix], .lp = lp[ix])
    cc <- tryCatch(survival::concordance(survival::Surv(.t, .d) ~ .lp, data = d,
                                         reverse = TRUE), error = function(e) NULL)
    if (is.null(cc)) return(data.frame(stratum = k, n = sum(ix), events = ev,
                                       c_index = NA_real_, lo = NA_real_, hi = NA_real_))
    se <- sqrt(cc$var)
    data.frame(stratum = k, n = sum(ix), events = ev,
               c_index = unname(cc$concordance),
               lo = unname(cc$concordance - 1.96 * se),
               hi = unname(cc$concordance + 1.96 * se))
  })
  out <- do.call(rbind, rows)
  out[, c("c_index", "lo", "hi")] <- lapply(out[, c("c_index", "lo", "hi")], round, 4)
  out
}

# ---- 3. stratum truncation + sensitivity ------------------------------------
# Collapse the unestimable tail into one stratum; the cut is chosen from the stratum table so
# that the bulk of events keep their own stratum.
pwp_collapse_strata <- function(data, max_stratum, stratum = "from_event_num") {
  data[[paste0(stratum, "_c")]] <- pmin(as.integer(data[[stratum]]), max_stratum)
  data
}
pwp_truncation_sensitivity <- function(data, covars, cuts,
                                       stratum = "from_event_num", time = "gap",
                                       status = "event", id = "participant_id") {
  do.call(rbind, lapply(cuts, function(k) {
    d <- pwp_collapse_strata(data, k, stratum)
    f <- stats::as.formula(sprintf(
      "survival::Surv(%s, %s) ~ %s + strata(%s_c) + cluster(%s)",
      time, status, paste(covars, collapse = " + "), stratum, id))
    fit <- tryCatch(survival::coxph(f, data = d, ties = "breslow", robust = TRUE),
                    error = function(e) NULL)
    if (is.null(fit)) return(data.frame(max_stratum = k, term = NA, HR = NA,
                                        CI_low = NA, CI_high = NA, c_index = NA))
    ci <- summary(fit)$conf.int
    cc <- tryCatch(survival::concordance(fit)$concordance, error = function(e) NA_real_)
    data.frame(max_stratum = k, term = rownames(ci),
               HR = round(ci[, "exp(coef)"], 3),
               CI_low = round(ci[, "lower .95"], 3),
               CI_high = round(ci[, "upper .95"], 3),
               c_index = round(cc, 4), row.names = NULL)
  }))
}

# ---- 4. proportional-hazards check ------------------------------------------
# Schoenfeld residual test, within stratum by construction (the strata have their
# own baselines, so this tests PH of the COVARIATE effect across time).
# cox.zph must invert the Schoenfeld covariance, which is singular for large collinear feature
# sets; on failure the test is re-run on `fallback_covars` and labelled as a reduced model.
pwp_ph_check <- function(fit, data = NULL, fallback_covars = NULL,
                         stratum = "from_event_num", time = "gap",
                         status = "event", id = "participant_id") {
  z <- tryCatch(survival::cox.zph(fit),
                error = function(e) structure(conditionMessage(e), class = "zph_err"))
  scope <- "full model"
  if (inherits(z, "zph_err")) {
    msg <- as.character(z)
    if (is.null(data) || is.null(fallback_covars) || !length(fallback_covars)) {
      message("PH check unavailable: ", msg)
      return(list(table = NULL, zph = NULL, scope = "failed", error = msg))
    }
    fc <- intersect(fallback_covars, names(data))
    fc <- fc[vapply(fc, function(cn) { v <- data[[cn]]
      is.numeric(v) && sum(is.finite(v)) > 0 && length(unique(v[is.finite(v)])) > 1 },
      logical(1))]
    if (!length(fc)) return(list(table = NULL, zph = NULL, scope = "failed", error = msg))
    message("PH check on the full model failed (", msg,
            "); re-running on: ", paste(fc, collapse = ", "))
    f2 <- stats::as.formula(sprintf(
      "survival::Surv(%s, %s) ~ %s + strata(%s) + cluster(%s)",
      time, status, paste(fc, collapse = " + "), stratum, id))
    fit2 <- tryCatch(survival::coxph(f2, data = data, ties = "breslow", robust = TRUE),
                     error = function(e) NULL)
    if (is.null(fit2)) return(list(table = NULL, zph = NULL, scope = "failed", error = msg))
    z <- tryCatch(survival::cox.zph(fit2), error = function(e) NULL)
    if (is.null(z)) return(list(table = NULL, zph = NULL, scope = "failed", error = msg))
    scope <- paste0("reduced model (", paste(fc, collapse = " + "), ")")
  }
  out <- as.data.frame(z$table)
  out$term <- rownames(out); rownames(out) <- NULL
  out <- out[, c("term", setdiff(names(out), "term"))]
  out$violates_PH <- ifelse(out$p < 0.05, "yes", "no")
  out$scope <- scope
  list(table = out, zph = z, scope = scope)
}

# ---- 5. absolute risk + decision curve --------------------------------------
# DCA needs a probability. PWP has an estimable baseline, so the absolute conditional risk is
#     P(next event within t | stratum s, covariates x) = 1 - exp(-H0_s(t) e^{x'b})
# basehaz(centered = FALSE) gives H0_s for x = 0, so the uncentred linear predictor (.pwp_lp())
# is used rather than predict(type = "lp").
pwp_absolute_risk <- function(fit, data, horizon, stratum = "from_event_num") {
  bh <- survival::basehaz(fit, centered = FALSE)
  if (!"strata" %in% names(bh)) bh$strata <- factor("all")
  key <- sub("^[^=]*=", "", as.character(bh$strata))       # "from_event_num=3" -> "3"
  H0 <- vapply(as.character(data[[stratum]]), function(k) {
    ix <- key == k & bh$time <= horizon
    if (!any(ix)) 0 else max(bh$hazard[ix])
  }, numeric(1))
  risk <- 1 - exp(-H0 * exp(.pwp_lp(fit, data)))
  pmin(pmax(risk, 0), 1)
}

# Decision curve for the conditional next-event probability at a horizon, with
# any binary comparators (EAU high-risk, component-count thresholds) alongside.
pwp_dca <- function(fit, data, horizon, comparators = NULL,
                    stratum = "from_event_num", time = "gap", status = "event",
                    thresholds = seq(0, 0.6, by = 0.01), label_model = "PWP model") {
  if (!requireNamespace("dcurves", quietly = TRUE)) return(NULL)
  d <- data
  d$.risk <- pwp_absolute_risk(fit, d, horizon, stratum)
  d$.t <- d[[time]]; d$.d <- as.integer(d[[status]])
  keep <- is.finite(d$.risk) & is.finite(d$.t) & d$.t > 0 & !is.na(d$.d)
  d <- d[keep, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  vars <- ".risk"; labs <- stats::setNames(list(label_model), ".risk")
  for (nm in names(comparators)) {
    v <- paste0(".cmp_", make.names(nm))
    d[[v]] <- as.numeric(comparators[[nm]][keep]); vars <- c(vars, v)
    labs[[v]] <- nm
  }
  f <- stats::as.formula(paste0("survival::Surv(.t, .d) ~ ", paste(vars, collapse = " + ")))
  obj <- tryCatch(dcurves::dca(f, data = d, time = horizon,
                               thresholds = thresholds, label = labs),
                  error = function(e) NULL)
  if (is.null(obj)) return(NULL)
  df <- as.data.frame(obj$dca)
  df$horizon <- horizon
  df
}

# ---- 6. bootstrap optimism correction ---------------------------------------
# Harrell's procedure. For recurrent-event data participants (not interval rows) are resampled,
# and each redrawn participant gets a new id so a participant drawn twice is two clusters.
# The model is refitted inside every replicate.
pwp_optimism <- function(data, covars, B = 200L, stratum = "from_event_num",
                         time = "gap", status = "event", id = "participant_id",
                         seed = 42L, verbose = TRUE) {
  covars <- intersect(covars, names(data))
  covars <- covars[vapply(covars, function(cn) { v <- data[[cn]]
    is.numeric(v) && sum(is.finite(v)) > 0 && length(unique(v[is.finite(v)])) > 1 },
    logical(1))]
  if (!length(covars)) return(NULL)
  f_of <- function(idcol) stats::as.formula(sprintf(
    "survival::Surv(%s, %s) ~ %s + strata(%s) + cluster(%s)",
    time, status, paste(covars, collapse = " + "), stratum, idcol))

  fit_app <- tryCatch(survival::coxph(f_of(id), data = data, ties = "breslow",
                                      robust = TRUE), error = function(e) NULL)
  if (is.null(fit_app)) return(NULL)
  # within-stratum concordance, matching how the apparent value is reported
  .cidx <- function(cf, d) {
    keep <- intersect(names(cf)[is.finite(cf)], names(d))
    if (!length(keep)) return(NA_real_)
    X <- data.matrix(d[, keep, drop = FALSE])
    if (anyNA(X)) { mu <- colMeans(X, na.rm = TRUE)
                    ix <- which(is.na(X), arr.ind = TRUE); X[ix] <- mu[ix[, 2]] }
    lp <- as.numeric(X %*% cf[keep])
    dd <- data.frame(.t = d[[time]], .d = d[[status]], .lp = lp, .s = d[[stratum]])
    dd <- dd[stats::complete.cases(dd) & dd$.t > 0, ]
    if (!nrow(dd) || length(unique(dd$.lp)) < 2L) return(NA_real_)
    cc <- tryCatch(survival::concordance(survival::Surv(.t, .d) ~ .lp + strata(.s),
                                         data = dd, reverse = TRUE),
                   error = function(e) NULL)
    if (is.null(cc)) NA_real_ else unname(cc$concordance)
  }
  # calibration slope: regress the outcome on the model's own linear predictor
  .slope <- function(cf, d) {
    keep <- intersect(names(cf)[is.finite(cf)], names(d))
    if (!length(keep)) return(NA_real_)
    X <- data.matrix(d[, keep, drop = FALSE])
    if (anyNA(X)) { mu <- colMeans(X, na.rm = TRUE)
                    ix <- which(is.na(X), arr.ind = TRUE); X[ix] <- mu[ix[, 2]] }
    d2 <- d; d2$.lp <- as.numeric(X %*% cf[keep])
    if (length(unique(d2$.lp)) < 2L) return(NA_real_)
    fs <- tryCatch(survival::coxph(stats::as.formula(sprintf(
      "survival::Surv(%s, %s) ~ .lp + strata(%s)", time, status, stratum)),
      data = d2, ties = "breslow"), error = function(e) NULL)
    if (is.null(fs)) NA_real_ else unname(stats::coef(fs)[1])
  }

  cf_app  <- stats::coef(fit_app)
  c_app   <- .cidx(cf_app, data)
  # SE of the apparent C, clustered on participant (intervals from one person are
  # not independent). The corrected C's 95% CI is corrected +/- 1.96 x this SE:
  # the optimism shifts the estimate, not its sampling variability.
  se_app <- tryCatch({
    keep <- intersect(names(cf_app)[is.finite(cf_app)], names(data))
    X <- data.matrix(data[, keep, drop = FALSE])
    if (anyNA(X)) { mu <- colMeans(X, na.rm = TRUE)
                    ix <- which(is.na(X), arr.ind = TRUE); X[ix] <- mu[ix[, 2]] }
    dd <- data.frame(.t = data[[time]], .d = data[[status]], .s = data[[stratum]],
                     .lp = as.numeric(X %*% cf_app[keep]), .id = data[[id]])
    dd <- dd[stats::complete.cases(dd) & dd$.t > 0, ]
    cc <- survival::concordance(survival::Surv(.t, .d) ~ .lp + strata(.s), data = dd,
                                reverse = TRUE, cluster = dd$.id)
    sqrt(cc$var)
  }, error = function(e) NA_real_)
  ids     <- unique(data[[id]])
  idx_by  <- split(seq_len(nrow(data)), data[[id]])
  set.seed(seed)
  opt_c <- rep(NA_real_, B); slope_orig <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    draw <- sample(ids, length(ids), replace = TRUE)
    rows <- unlist(idx_by[as.character(draw)], use.names = FALSE)
    bd   <- data[rows, , drop = FALSE]
    # new cluster id per DRAW, so a twice-drawn participant is two clusters
    bd$.boot_id <- rep(seq_along(draw), lengths(idx_by[as.character(draw)]))
    fb <- tryCatch(survival::coxph(f_of(".boot_id"), data = bd, ties = "breslow",
                                   robust = TRUE), error = function(e) NULL)
    if (is.null(fb)) next
    cfb <- stats::coef(fb)
    opt_c[b]      <- .cidx(cfb, bd) - .cidx(cfb, data)   # optimism this replicate
    slope_orig[b] <- .slope(cfb, data)
    if (verbose && b %% 25 == 0) message("  optimism bootstrap ", b, "/", B)
  }
  ok <- is.finite(opt_c)
  q  <- function(x) stats::quantile(x, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  c_corr <- c_app - mean(opt_c[ok])
  # C-index: corrected_lo/hi = corrected +/- 1.96 x clustered SE of the apparent C;
  #          optimism_lo/hi  = 2.5th-97.5th percentile of the replicate optimisms.
  # Slope:   corrected_lo/hi = percentile range of the replicate models' slopes on
  #          the original data (the quantity whose mean is the corrected slope).
  data.frame(
    metric       = c("C-index", "Calibration slope"),
    apparent     = c(round(c_app, 4), 1),
    optimism     = c(round(mean(opt_c[ok]), 4), round(1 - mean(slope_orig, na.rm = TRUE), 4)),
    optimism_lo  = c(round(q(opt_c[ok])[1], 4), round(1 - q(slope_orig)[2], 4)),
    optimism_hi  = c(round(q(opt_c[ok])[2], 4), round(1 - q(slope_orig)[1], 4)),
    corrected    = c(round(c_corr, 4), round(mean(slope_orig, na.rm = TRUE), 4)),
    corrected_lo = c(round(c_corr - 1.96 * se_app, 4), round(q(slope_orig)[1], 4)),
    corrected_hi = c(round(c_corr + 1.96 * se_app, 4), round(q(slope_orig)[2], 4)),
    n_replicates = sum(ok), B = B, row.names = NULL)
}
