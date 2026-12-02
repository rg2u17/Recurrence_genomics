# =============================================================================
# rec_model_set.R -- recurrence model comparison for any set of models.
# -----------------------------------------------------------------------------
# Defines rec_model_set(): rec_four_model (four_model_tables.R) generalised to any models built
# from the null covariates plus EAU and up to two scores, and any pairs of them. 5-year metrics
# are any-event (one row per transition), as rec_four_model. Every definition is
# rec_four_model's: PWP gap-time HRs (robust SE) on everyone; 5-fold cross-validated 5-year
# Cox risk and PWP linear predictors; IPCW 5-year td-AUC, Brier, E/O, slope; Harrell's C (PWP,
# pairs within event number); NRI on the null-model tertiles and the clinical bands, continuous
# NRI and IDI; participant bootstrap CIs; IPCW decision curves; calibration deciles. With the
# models Null | Null + EAU | Null + PRS | Null + EAU + PRS it returns rec_four_model's numbers.
# Needs four_model_tables.R loaded first (.fm_z, .fm_folds, .fm_design, .fm_lp, .fm_ci,
# .fm_reclass, .FM_RECLASS_NAMES, .fm_calib_groups). Sourced from ~/ by 15_umod and 16_slc30a10.
#   per:   one row per stone former: IID, anc, time, status (first recurrence, uncapped), eau
#          (EAU high risk at the index stone), the covariates, and the raw scores named in
#          `scores` (each standardised within ancestry here, as z_<name>)
#   iv:    one row per interval: IID, gap, event, stratum, eau (at the start of the interval)
#   terms: named list, model name -> the terms it adds to the null covariates, from "eau" and
#          the score names, e.g. list(Null = character(0), `Null + EAU` = "eau",
#          `Null + EAU + PRS + SNP` = c("eau", "PRS", "SNP"))
#   pairs: list of c(larger model, smaller model)
# Returns list(models, reclass, calib, dca). HR columns: HR_<term>_pwp (+ _lo, _hi, P_<term>_pwp).
# =============================================================================
rec_model_set <- function(per, iv, covs, scores, terms, pairs, H = 5, anc_adjust = FALSE, K = 5L, B = 200L,
                          seed = 1L, nri_cuts = NULL, nri_clin = c(0.20, 0.50), min_n = 20L, n_grp = 10L) {
  per <- as.data.frame(per); iv <- as.data.frame(iv)
  per <- per[stats::complete.cases(per[, c("IID", "anc", "time", "status", "eau", scores, covs)]) & per$time > 0, , drop = FALSE]
  per$IID <- as.character(per$IID); per$anc <- as.character(per$anc)
  zn <- setNames(paste0("z_", make.names(scores)), scores)
  for (s in scores) per[[zn[[s]]]] <- .fm_z(per[[s]], per$anc)
  per$t5 <- pmin(per$time, H); per$d5 <- as.integer(per$status == 1 & per$time <= H)
  if (sum(per$d5) < 50 || sum(per$time >= H) < 50) return(NULL)
  covs <- covs[vapply(covs, function(v) length(unique(per[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(per$anc)) > 1) {
    big <- names(which(table(per$anc) >= 10 * K))
    per$anc_f <- factor(ifelse(per$anc %in% big, per$anc, "other")); covs <- c(covs, "anc_f")
  }
  ivd <- merge(iv[, c("IID", "gap", "event", "stratum", "eau")],
               per[, c("IID", setdiff(covs, "eau"), unname(zn))], by = "IID")
  ivd <- ivd[stats::complete.cases(ivd) & ivd$gap > 0, , drop = FALSE]
  # 5-year outcome per TRANSITION (any-event): the next stone within H years of each
  # interval's start, every transition counted; EAU and the other terms as at that start
  ivd$t5 <- pmin(ivd$gap, H); ivd$d5 <- as.integer(ivd$event == 1 & ivd$gap <= H)
  if (sum(ivd$d5) < 50 || sum(ivd$gap > H) < 50) return(NULL)
  if (!length(unique(per$eau)) > 1) return(NULL)
  .tz <- function(t) ifelse(t %in% scores, zn[t], t)
  MODELS <- lapply(terms, function(t) c(covs, unname(.tz(t))))
  Xi <- lapply(MODELS, function(t) .fm_design(ivd, t))
  .cox <- function(y, X, sv = NULL, cl = NULL) tryCatch({
    f <- if (is.null(sv)) y ~ X else y ~ X + survival::strata(sv)
    if (is.null(cl)) survival::coxph(f, ties = "breslow") else survival::coxph(f, ties = "breslow", cluster = cl)
  }, error = function(e) NULL)
  .term <- function(fit, term) {
    if (is.null(fit)) return(rep(NA_real_, 4))
    cf <- summary(fit)$coefficients; j <- paste0("X", term)
    if (!j %in% rownames(cf)) return(rep(NA_real_, 4))
    se <- cf[j, if ("robust se" %in% colnames(cf)) "robust se" else "se(coef)"]
    c(exp(cf[j, "coef"] + c(0, -1.96, 1.96) * se), cf[j, ncol(cf)])
  }
  # ---- effect sizes on everyone: PWP gap-time HR (robust SE) for EAU and each score ----
  yi <- survival::Surv(ivd$gap, ivd$event)
  HR_TERMS <- c(eau = "eau", setNames(unname(zn), scores))
  hr <- lapply(names(MODELS), function(m) {
    fp <- .cox(yi, Xi[[m]], sv = ivd$stratum, cl = ivd$IID)
    setNames(lapply(HR_TERMS, function(t) .term(fp, t)), paste0("HR_", make.names(names(HR_TERMS)), "_pwp"))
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
      bh <- survival::basehaz(f5, centered = FALSE)
      H0 <- if (any(bh$time <= H)) max(bh$hazard[bh$time <= H]) else 0
      r[ite] <- 1 - exp(-H0 * exp(.fm_lp(Xi[[m]][ite, , drop = FALSE], stats::coef(f5))))
      fp <- .cox(survival::Surv(ivd$gap[itr], ivd$event[itr]), Xi[[m]][itr, , drop = FALSE], sv = ivd$stratum[itr])
      lpi[ite] <- .fm_lp(Xi[[m]][ite, , drop = FALSE], if (is.null(fp)) rep(NA, ncol(Xi[[m]])) else stats::coef(fp))
    }
    R[[m]] <- r; LPi[[m]] <- lpi
  }
  R <- do.call(cbind, R); LPi <- do.call(cbind, LPi)
  # ---- estimators on fixed predictions (as rec_four_model) ----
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
  null_m <- names(MODELS)[1]                          # the first model is the reference for the NRI tertiles
  cuts <- if (is.null(nri_cuts)) unname(stats::quantile(R[, null_m], c(1, 2) / 3)) else nri_cuts
  .rc <- function(case, ctrl, w, r0, r1) c(.fm_reclass(case, ctrl, w, r0, r1, cuts),
                                           .fm_reclass(case, ctrl, w, r0, r1, nri_clin)[1:3])
  RC_NAMES <- c(.FM_RECLASS_NAMES, "NRIclin_events", "NRIclin_nonevents", "NRIclin")
  idx_iv <- split(all_iv, ivd$IID)[per$IID]
  set.seed(seed)
  bs <- replicate(B, {
    i <- sample.int(nrow(per), replace = TRUE); ii <- unlist(idx_iv[i], use.names = FALSE)
    Gb <- .G(ivd$gap[ii], ivd$event[ii]); cwb <- .w(ivd$gap[ii], ivd$event[ii], Gb)
    a <- sapply(colnames(R), function(m) .tdauc(cwb, R[ii, m])); cc <- sapply(colnames(LPi), function(m) .cpwp(ii, LPi[, m]))
    c(unlist(lapply(pairs, function(p) c(a[p[1]] - a[p[2]], cc[p[1]] - cc[p[2]],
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
    pa <- length(pairs) * npair
    row$tdAUC_5y <- base["tdAUC", m]; q <- ci_of(pa + j); row$tdAUC_5y_lo <- q[1]; row$tdAUC_5y_hi <- q[2]
    row$C_pwp <- base["Cpwp", m]; q <- ci_of(pa + length(MODELS) + j); row$C_pwp_lo <- q[1]; row$C_pwp_hi <- q[2]
    row$Brier_5y <- base["Brier", m]; row$E_O_5y <- mean(r) / obs_risk
    row$cal_slope_5y <- if (is.null(fs)) NA else unname(stats::coef(fs))
    row
  }))
  reclass <- do.call(rbind, lapply(seq_along(pairs), function(k) {
    p <- pairs[[k]]; off <- (k - 1) * npair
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
