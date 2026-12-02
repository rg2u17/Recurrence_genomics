# =============================================================================
# prs_splits_dca.R -- decision curves for recurrence with the PRS coded as each paper split.
# -----------------------------------------------------------------------------
# Defines rec_splits_dca(). Needs four_model_tables.R (.fm_z, .fm_folds, .fm_design, .fm_lp)
# and prs_splits.R (.ps_q, .ps_quint, .ps_cv_split_iv, .ps_split_cols) loaded first.
# Sourced from ~/ by 09_prs_case_control (section 10c).
# Outcome (as rec_four_model): ANY-EVENT, one row per transition, the next stone within
# H years of the interval's start. Models (5-fold cross-validated 5-year Cox risk on the intervals, exactly as
# rec_four_model; folds by participant as rec_four_model and rec_splits):
#   Null + EAU                      age at first stone, sex, PCs (+ ancestry pooled), EAU at the start of each interval
#   Null + EAU + PRS, coded as      per SD (continuous z) | quintiles (Q3 reference) | top 25% | top 10% |
#                                   top 5% (vs the rest) | top 20% (= Q5 vs the rest) |
#                                   Youden | rule-out (sens 90%) |
#                                   rule-in (spec 90%)
# Within-ancestry percentiles; fixed quintile / top 25% / top 10% / top 5% cuts (top 5% = q >= 0.95 vs
# everyone else, from .ps_split_cols; not the forest plots' top 5% vs Q3); Youden, rule-out and rule-in
# cuts chosen in the training folds on the pooled transitions (next stone within H, known status), as
# rec_splits, and applied to the held-out fold.
# Net benefit at each risk threshold: IPCW over the intervals as rec_four_model (cases by H: 1/G(t-);
# event-free beyond H: 1/G(H); censored before H: 0; G from the uncapped gaps), thresholds 0.01 to 0.80.
# A binary split with fewer than min_n people on either side is dropped (small-cell rule), as
# in rec_splits. Only net benefits are returned: no counts.
# Follow-up rules: yes/no strategies scored with the same IPCW net benefit, following up the
# transitions the rule flags at every threshold:
#   Rule: EAU high risk                    EAU high risk at the start of the interval
#   Rule: PRS high (<split>)               the PRS in the high group of each binary split
#   Rule: EAU high or PRS high (<split>)   either
#   Rule: all except low-risk PRS + EAU low (bottom 5% / bottom 20%)   de-escalation: follow up
#                                          every transition EXCEPT those with the PRS in the bottom 5% (or 20%) of
#                                          its ancestry AND EAU low risk at the interval's start; dropped if
#                                          fewer than min_n transitions are spared
# A model curve is 0 above its highest risk.
# =============================================================================
rec_splits_dca <- function(per, iv, covs, H = 5, anc_adjust = FALSE, K = 5L, seed = 1L, min_n = 20L) {
  per <- as.data.frame(per); iv <- as.data.frame(iv)
  per$IID <- as.character(per$IID); iv$IID <- as.character(iv$IID)
  per <- per[stats::complete.cases(per[, c("IID", "anc", "time", "status", "eau", "prs", covs)]) & per$time > 0, , drop = FALSE]
  per$IID <- as.character(per$IID); per$anc <- as.character(per$anc)
  per$z <- .fm_z(per$prs, per$anc); q <- .ps_q(per$prs, per$anc)
  per$t5 <- pmin(per$time, H); per$d5 <- as.integer(per$status == 1 & per$time <= H)
  if (sum(per$d5) < 50 || sum(per$time >= H) < 50 || !length(unique(per$eau)) > 1) return(NULL)
  covs <- covs[vapply(covs, function(v) length(unique(per[[v]])) > 1, logical(1))]
  if (anc_adjust && length(unique(per$anc)) > 1) {
    big <- names(which(table(per$anc) >= 10 * K))
    per$anc_f <- factor(ifelse(per$anc %in% big, per$anc, "other")); covs <- c(covs, "anc_f")
  }
  # the split cut-points as rec_splits: chosen on the pooled transitions of the training
  # folds, the next stone within H years of each interval's start, known status only
  fold <- .fm_folds(paste(per$d5, per$anc), K, seed)
  iv0 <- iv[iv$IID %in% per$IID & iv$gap > 0, , drop = FALSE]; pidx0 <- match(iv0$IID, per$IID)
  sp <- .ps_split_cols(q, .ps_cv_split_iv(q, fold, pidx0, iv0$event == 1 & iv0$gap <= H, iv0$gap > H))
  sp[["Top 20%"]] <- q >= 0.80   # Q5 vs the rest
  per$quint <- .ps_quint(q)
  per$low5 <- as.integer(q < 0.05); per$low20 <- as.integer(q < 0.20)   # de-escalation rules
  CODES <- list(`Null + EAU` = c(covs, "eau"), `+ PRS per SD` = c(covs, "eau", "z"), `+ PRS quintiles` = c(covs, "eau", "quint"))
  hv <- character(0)
  for (s in c("Top 20%", "Top 25%", "Top 5%", "Top 10%", "Youden", "Rule-out (sens 90%)", "Rule-in (spec 90%)")) {
    h <- sp[[s]]; if (any(is.na(h))) next
    nh <- sum(h); if (nh < min_n || nrow(per) - nh < min_n) next
    v <- paste0("h_", make.names(s)); per[[v]] <- as.integer(h); hv <- c(hv, v)
    CODES[[paste("+ PRS", s)]] <- c(covs, "eau", v)
  }
  # the intervals carry the person-level terms; eau is the interval's own (time-varying), as rec_four_model
  ivd <- merge(iv[, c("IID", "gap", "event", "stratum", "eau")],
               per[, c("IID", setdiff(covs, "eau"), "z", "quint", "low5", "low20", hv)], by = "IID")
  ivd <- ivd[stats::complete.cases(ivd) & ivd$gap > 0, , drop = FALSE]
  ivd$t5 <- pmin(ivd$gap, H); ivd$d5 <- as.integer(ivd$event == 1 & ivd$gap <= H)
  if (sum(ivd$d5) < 50 || sum(ivd$gap > H) < 50) return(NULL)
  ifold <- fold[match(ivd$IID, per$IID)]
  .cox <- function(y, X) tryCatch(survival::coxph(y ~ X, ties = "breslow"), error = function(e) NULL)
  R <- sapply(names(CODES), function(m) {
    X <- .fm_design(ivd, CODES[[m]]); r <- numeric(nrow(ivd))
    for (k in seq_len(K)) {
      itr <- ifold != k; ite <- !itr
      f5 <- .cox(survival::Surv(ivd$t5[itr], ivd$d5[itr]), X[itr, , drop = FALSE])
      if (is.null(f5)) stop("5-year Cox fit failed in fold ", k, " (", m, ")")
      bh <- survival::basehaz(f5, centered = FALSE)
      H0 <- if (any(bh$time <= H)) max(bh$hazard[bh$time <= H]) else 0
      r[ite] <- 1 - exp(-H0 * exp(.fm_lp(X[ite, , drop = FALSE], stats::coef(f5))))
    }
    r
  })
  cf <- survival::survfit(survival::Surv(ivd$gap, 1 - ivd$event) ~ 1); G <- stats::stepfun(cf$time, c(1, cf$surv))
  case <- ivd$event == 1 & ivd$gap <= H; ctrl <- ivd$gap > H; w <- numeric(nrow(ivd))
  w[case] <- 1 / pmax(G(pmax(ivd$gap[case] - 1e-8, 0)), 1e-8); w[ctrl] <- 1 / pmax(G(H), 1e-8)
  s <- survival::survfit(survival::Surv(ivd$t5, ivd$d5) ~ 1)
  obs_risk <- 1 - (if (any(s$time <= H)) min(s$surv[s$time <= H]) else 1)
  # yes/no follow-up rules on the same transitions (a 0/1 "risk" flags the same people at every threshold)
  RULES <- list()
  if (sum(ivd$eau == 1) >= min_n && sum(ivd$eau == 0) >= min_n) RULES[["Rule: EAU high risk"]] <- ivd$eau
  for (v in hv) { sl <- sub("^\\+ PRS ", "", names(CODES)[match(v, vapply(CODES, function(t) t[length(t)], ""))])
    RULES[[paste0("Rule: PRS high (", sl, ")")]] <- ivd[[v]]
    eo <- as.integer(ivd$eau == 1 | ivd[[v]] == 1)
    if (sum(eo == 0) >= min_n) RULES[[paste0("Rule: EAU high or PRS high (", sl, ")")]] <- eo }
  for (lv in c(low5 = "bottom 5%", low20 = "bottom 20%")) {   # de-escalation: everyone except low PRS + EAU low
    de <- as.integer(!(ivd[[names(which(c(low5 = "bottom 5%", low20 = "bottom 20%") == lv))]] == 1 & ivd$eau == 0))
    if (sum(de == 0) >= min_n) RULES[[paste0("Rule: all except low-risk PRS + EAU low (", lv, ")")]] <- de }
  if (length(RULES)) R <- cbind(R, do.call(cbind, RULES))
  pts <- seq(0.01, 0.8, by = 0.01)
  do.call(rbind, lapply(pts, function(pt) {
    od <- pt / (1 - pt)
    nb <- sapply(colnames(R), function(m) { f <- R[, m] >= pt
      sum(w * (case & f)) / nrow(ivd) - sum(w * (ctrl & f)) / nrow(ivd) * od })
    data.frame(threshold = pt, model = c("Treat all", "Treat none", colnames(R)),
               net_benefit = c(obs_risk - (1 - obs_risk) * od, 0, nb))
  }))
}
