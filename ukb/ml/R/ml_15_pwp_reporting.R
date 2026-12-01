## =============================================================================
## ml_15_pwp_reporting.R — reporting helpers for PWP event-stratified
## recurrent-event models: stratum structure, per-stratum C, truncation
## sensitivity, PH test, absolute-risk decision curves, bootstrap optimism.
## Inputs: a fitted PWP cell from the registry. Outputs: pwp_*.csv/pdf in cfg$OUT_DIR.
## PWP is a conditional model: everything here describes conditional next-event
## risk, not the expected number of events.
## =============================================================================

# ---- 1. stratum structure ---------------------------------------------------
# Events and participants per stratum, to show which strata are estimable.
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
# Pooled within-stratum C and C per stratum (discrimination can decay with event number).
.pwp_lp <- function(fit, data) {                      # uncentred linear predictor
  cf <- stats::coef(fit); cf <- cf[is.finite(cf)]
  if (!length(cf)) return(rep(0, nrow(data)))
  # Design matrix from the model's own terms, so factor covariates are expanded correctly.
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
# Collapse the unestimable tail of event-number strata into one stratum, and
# refit across caps to show sensitivity to where the tail is collapsed.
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
# Schoenfeld residual test of the covariate effects (within stratum).
# On collinear feature sets cox.zph can fail on a singular covariance; the test is
# then re-run on `fallback_covars` and labelled as such.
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
# Absolute conditional risk from the PWP baseline:
#     P(next event within t | stratum s, x) = 1 - exp(-H0_s(t) e^{x'b})
# basehaz(centered = FALSE) gives H0_s at x = 0, so the uncentred .pwp_lp() is used.
# ML survival learners give no baseline hazard and get no decision curve.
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
# Harrell's bootstrap optimism correction. Participants (not intervals) are
# resampled, each draw gets a new cluster id, and the model is refitted in every
# replicate.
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
  data.frame(
    metric    = c("C-index", "Calibration slope"),
    apparent  = c(round(c_app, 4), 1),
    optimism  = c(round(mean(opt_c[ok]), 4), round(1 - mean(slope_orig, na.rm = TRUE), 4)),
    corrected = c(round(c_app - mean(opt_c[ok]), 4),
                  round(mean(slope_orig, na.rm = TRUE), 4)),
    n_replicates = sum(ok), B = B, row.names = NULL)
}

## ---- pipeline wrapper -------------------------------------------------------
# Loads the PWP gap-time cell from the registry, rebuilds its fitting frame
# (time variable `.gap`) and runs the full reporting set.
pwp_report_for_cell <- function(registry, clean_df, ag_df,
                                tag = NULL, horizons = c(1, 2, 5)) {
  suppressMessages({ library(survival); library(ggplot2) })
  if (is.null(tag)) {
    cand <- grep("^pwp_gt_.*_ag$", names(registry), value = TRUE)
    if (!length(cand)) { vlog("PWP reporting: no pwp_gt cell in the registry", level = "warn")
                         return(invisible(NULL)) }
    tag <- cand[1]
  }
  ent  <- registry[[tag]]
  cell <- tryCatch(load_cell(ent, clean_df, ag_df), error = function(e) NULL)
  if (is.null(cell)) { vlog("PWP reporting: cannot load ", tag, level = "warn")
                       return(invisible(NULL)) }
  fit <- cell$res$final_fit$model
  if (is.null(fit)) { vlog("PWP reporting: ", tag, " has no coxph model", level = "warn")
                      return(invisible(NULL)) }
  d <- cell$recipe$transform(cell$res$recipe_state,
                             cell$df[cell$splits$train_idx, , drop = FALSE],
                             in_training = TRUE)
  d$.gap <- pmax(d$tstop - d$tstart, 1e-6)

  st <- pwp_stratum_table(d, time = ".gap")
  cx <- pwp_stratum_cindex(fit, d, time = ".gap")
  ph <- pwp_ph_check(fit, data = d, stratum = "from_event_num", time = ".gap",
                     fallback_covars = c("eau_high", "n_eau_components",
                                         "age_at_first_stone", "sex", "prior_gap_months"))
  utils::write.csv(st, file.path(cfg$OUT_DIR, "pwp_stratum_structure.csv"), row.names = FALSE)
  utils::write.csv(cx, file.path(cfg$OUT_DIR, "pwp_stratum_cindex.csv"), row.names = FALSE)
  if (!is.null(ph$table)) utils::write.csv(ph$table,
    file.path(cfg$OUT_DIR, "pwp_ph_check.csv"), row.names = FALSE)
  vlog("PWP reporting (", tag, "): ", nrow(st), " strata, ",
       sum(st$estimable == "NO"), " not estimable; pooled C = ",
       sprintf("%.3f", tryCatch(survival::concordance(fit)$concordance,
                                error = function(e) NA_real_)), level = "ok")

  # truncation sensitivity on the model's own covariates (cap the count so the
  # refits stay cheap on a 50+ covariate frame)
  covs <- intersect(names(stats::coef(fit)), names(d))
  sens <- if (length(covs))
    pwp_truncation_sensitivity(d, covars = covs, cuts = c(4, 8, 11, max(d$from_event_num)),
                               time = ".gap") else NULL
  if (!is.null(sens)) utils::write.csv(sens,
    file.path(cfg$OUT_DIR, "pwp_truncation_sensitivity.csv"), row.names = FALSE)

  # Optimism correction (modest B: each replicate refits a large Cox model).
  opt <- if (length(covs)) tryCatch(
    pwp_optimism(d, covars = covs, B = cfg$PWP_OPTIMISM_B %||% 100L,
                 time = ".gap", verbose = FALSE),
    error = function(e) { vlog("optimism correction failed: ",
                               conditionMessage(e), level = "warn"); NULL }) else NULL
  if (!is.null(opt)) {
    utils::write.csv(opt, file.path(cfg$OUT_DIR, "pwp_optimism.csv"), row.names = FALSE)
    vlog("PWP optimism: apparent C = ", opt$apparent[1], ", corrected = ",
         opt$corrected[1], "; calibration slope = ", opt$corrected[2], level = "ok")
  }

  cmp <- list()
  # EAU at each stone, joined when the model frame lacks it
  if (!"eau_high" %in% names(d) && exists(".eau_at_stone")) d$eau_high <- .eau_at_stone(d, clean_df)$eau_high
  if ("eau_high" %in% names(d)) cmp[["EAU high-risk"]] <- d$eau_high
  if (all(c("eau_high", "from_event_num") %in% names(d))) cmp[["EAU high-risk or >= 2 stones"]] <-
    pmax(d$eau_high, as.integer(as.integer(d$from_event_num) >= 2L), na.rm = TRUE)
  if ("n_eau_components" %in% names(d)) cmp[["EAU components >=2"]] <-
    as.integer(d$n_eau_components >= 2)
  dca <- do.call(rbind, lapply(horizons, function(h)
    pwp_dca(fit, d, horizon = h, comparators = cmp, stratum = "from_event_num",
            time = ".gap", label_model = "PWP gap-time (absolute risk)")))
  p <- NULL
  if (!is.null(dca) && nrow(dca)) {
    utils::write.csv(dca, file.path(cfg$OUT_DIR, "pwp_dca_training.csv"), row.names = FALSE)
    p <- ggplot(dca, aes(threshold, net_benefit, colour = label)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~ paste0(horizon, "-year horizon"), ncol = 3) +
      geom_vline(xintercept = 0.2, linetype = "dashed", colour = "grey30") +
      coord_cartesian(xlim = c(0, 0.6),
                      ylim = c(-0.02, max(dca$net_benefit, na.rm = TRUE) * 1.05)) +
      labs(x = "Probability of Recurrence Threshold", y = "Net Benefit", colour = NULL,
           title = "Decision curve analysis - conditional next-event risk (PWP)",
           subtitle = "TRAINING data (apparent); absolute risk from the PWP baseline hazard, gap-time scale. Hold-out version: pwp_dca.pdf (ml_27)") +
      theme_bw(base_size = 12) + theme(legend.position = "bottom")
    print(p)
    ggplot2::ggsave(file.path(cfg$OUT_DIR, "pwp_dca_training.pdf"), p, width = 11, height = 5)
  }
  invisible(list(stratum = st, cindex = cx, ph = ph, sensitivity = sens,
                 optimism = opt, dca = dca, plot = p))
}
