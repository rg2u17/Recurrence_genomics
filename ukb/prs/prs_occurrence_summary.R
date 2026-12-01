# prs_occurrence_summary(): occurrence (KSD vs no KSD) metrics for several polygenic scores in one target
# sample, laid out after Cao et al. 2025 (Nat Commun) Fig. 4; prs_occurrence_figure() draws them. The same
# function is used in 09_prs_case_control.ipynb, so both biobanks are analysed identically.
# Sourced by 02_ct_evaluation.Rmd.
#
#   d       one row per person: Trait (1 = KSD, 0 = no KSD), anc (ancestry label), the
#           covariates, one raw score column per model, and for panel D age_evt (age at
#           the first stone for cases, age at censoring for controls) and evt (1 case,
#           0 control, NA = case without a date: left out of D only)
#   covs    covariate terms (the covariates-only model)
#   models  named character vector: display name -> score column
#   anc_adjust  add factor(anc) to every model (the trans-ancestry sample)
#
# Scores are standardised, and quintiles / the top 5% taken, WITHIN ancestry.
#   A  Nagelkerke pseudo-R2 and AUC (DeLong 95% CI) of covariates-only and covariates +
#      PRS logistic models on the same people; ROC curves on a 0.01 false-positive grid
#   B  OR per SD; ORs for quintiles 1, 2, 4, 5 against quintile 3; OR for the top 5%
#      against quintile 3
#   D  Nelson-Aalen cumulative hazard of a first stone, age as the time scale, for the
#      bottom 20%, middle 60% and top 20%; log-rank p. Curves on a 0.5-year age grid,
#      stopping where fewer than min_n remain at risk (All of Us small-cell rule)
prs_occurrence_summary <- function(d, covs, models, anc_adjust = FALSE, min_n = 20L) {
  d <- as.data.frame(d)
  d <- d[stats::complete.cases(d[, c("Trait", "anc", covs, unname(models))]), , drop = FALSE]
  d$anc <- as.character(d$anc)
  covs <- covs[vapply(covs, function(v) length(unique(d[[v]])) > 1, logical(1))]
  rhs0 <- c(covs, if (anc_adjust && length(unique(d$anc)) > 1) "factor(anc)")
  .nag <- function(fit) { y <- fit$y; n <- length(y); p0 <- mean(y)
    ll0 <- sum(y * log(p0) + (1 - y) * log(1 - p0)); ll1 <- as.numeric(stats::logLik(fit))
    (1 - exp(2 * (ll0 - ll1) / n)) / (1 - exp(2 * ll0 / n)) }
  .glm <- function(rhs, data = d) stats::glm(stats::reformulate(rhs, "Trait"), data = data, family = stats::binomial)
  .or  <- function(m, term) { cf <- summary(m)$coefficients
    if (!term %in% rownames(cf)) return(c(NA_real_, NA_real_, NA_real_))
    exp(c(cf[term, 1], cf[term, 1] - 1.96 * cf[term, 2], cf[term, 1] + 1.96 * cf[term, 2])) }
  .roc_pts <- function(r, name) {
    fpr <- 1 - r$specificities; tpr <- r$sensitivities; o <- order(fpr, tpr)
    g <- seq(0, 1, 0.01)
    data.frame(model = name, fpr = g, tpr = stats::approx(fpr[o], tpr[o], xout = g, ties = max, rule = 2)$y)
  }
  # within-ancestry z, quintile and top 5% for every score
  for (nm in names(models)) {
    v <- d[[models[[nm]]]]; z <- q <- rep(NA_real_, nrow(d))
    for (a in unique(d$anc)) {
      i <- d$anc == a; s <- stats::sd(v[i])
      z[i] <- if (is.finite(s) && s > 0) (v[i] - mean(v[i])) / s else 0
      q[i] <- (rank(v[i], ties.method = "average") - 0.5) / sum(i)
    }
    k <- match(nm, names(models)); d[[sprintf(".z%d", k)]] <- z; d[[sprintf(".q%d", k)]] <- q   # syntactic names
  }

  m0 <- .glm(rhs0); r0 <- pROC::roc(m0$y, stats::fitted(m0), quiet = TRUE, direction = "<")
  ci0 <- as.numeric(pROC::ci.auc(r0, method = "delong"))
  metrics <- list(data.frame(model = "Covariates only", R2 = .nag(m0), AUC = ci0[2], AUC_lo = ci0[1], AUC_hi = ci0[3],
                             dAUC = NA, dAUC_lo = NA, dAUC_hi = NA))
  roc <- list(.roc_pts(r0, "Covariates only")); ors <- list(); cum <- list()
  for (nm in names(models)) {
    k <- match(nm, names(models)); zc <- sprintf(".z%d", k); q <- d[[sprintf(".q%d", k)]]
    m1 <- .glm(c(rhs0, zc)); r1 <- pROC::roc(m1$y, stats::fitted(m1), quiet = TRUE, direction = "<")
    ci1 <- as.numeric(pROC::ci.auc(r1, method = "delong"))
    rt  <- pROC::roc.test(r1, r0, method = "delong", paired = TRUE)
    dA  <- ci1[2] - ci0[2]
    se  <- if (is.finite(rt$statistic) && rt$statistic != 0) abs(dA / as.numeric(rt$statistic)) else NA_real_
    metrics[[length(metrics) + 1]] <- data.frame(model = nm, R2 = .nag(m1), AUC = ci1[2], AUC_lo = ci1[1], AUC_hi = ci1[3],
                                                 dAUC = dA, dAUC_lo = dA - 1.96 * se, dAUC_hi = dA + 1.96 * se)
    roc[[length(roc) + 1]] <- .roc_pts(r1, nm)
    # B: per SD, quintiles against Q3, top 5% against Q3
    qf <- cut(q, c(0, 0.2, 0.4, 0.6, 0.8, 1), labels = paste0("Q", 1:5), include.lowest = TRUE)
    d$.qf <- stats::relevel(factor(qf), ref = "Q3")
    mq <- .glm(c(rhs0, ".qf"))
    d$.top5 <- as.integer(q >= 0.95)
    m5 <- .glm(c(rhs0, ".top5"), data = d[q >= 0.95 | qf == "Q3", , drop = FALSE])
    o <- rbind(c("Per SD", .or(m1, zc)),
               do.call(rbind, lapply(c("Q1", "Q2", "Q4", "Q5"), function(k) c(k, .or(mq, paste0(".qf", k))))),
               c("Q3", 1, 1, 1),
               c("Top 5%", .or(m5, ".top5")))
    ors[[length(ors) + 1]] <- data.frame(model = nm, group = o[, 1], OR = as.numeric(o[, 2]),
                                         OR_lo = as.numeric(o[, 3]), OR_hi = as.numeric(o[, 4]),
                                         n = as.integer(c(nrow(d), as.vector(table(qf)[c("Q1", "Q2", "Q4", "Q5")]),
                                                          sum(qf == "Q3"), sum(q >= 0.95))))
    # D: cumulative hazard of a first stone by age, bottom 20% / middle 60% / top 20%
    if (all(c("age_evt", "evt") %in% names(d))) {
      dd <- d[!is.na(d$evt) & is.finite(d$age_evt) & d$age_evt > 0, , drop = FALSE]
      qq <- dd[[sprintf(".q%d", k)]]
      dd$grp <- factor(ifelse(qq < 0.2, "0-20%", ifelse(qq >= 0.8, "80-100%", "20-80%")),
                       levels = c("0-20%", "20-80%", "80-100%"))
      fit <- tryCatch(survival::survfit(survival::Surv(age_evt, evt) ~ grp, data = dd), error = function(e) NULL)
      lr  <- tryCatch(survival::survdiff(survival::Surv(age_evt, evt) ~ grp, data = dd), error = function(e) NULL)
      p_lr <- if (is.null(lr)) NA_real_ else stats::pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE)
      if (!is.null(fit)) {
        g  <- rep(sub("^grp=", "", names(fit$strata)), fit$strata)
        ch <- if (!is.null(fit$cumhaz)) fit$cumhaz else -log(pmax(fit$surv, 1e-12))
        se <- if (!is.null(fit$std.chaz)) fit$std.chaz else rep(NA_real_, length(ch))
        raw <- data.frame(g = g, t = fit$time, nr = fit$n.risk, ch = ch, lo = pmax(0, ch - 1.96 * se), hi = ch + 1.96 * se)
        grid <- seq(0, ceiling(max(dd$age_evt)), by = 0.5)
        for (k in levels(dd$grp)) {
          r <- raw[raw$g == k & raw$nr >= min_n, , drop = FALSE]
          if (!nrow(r) || sum(dd$grp == k) < min_n) next
          gk <- grid[grid >= min(r$t) - 0.5 & grid <= max(r$t)]
          j <- findInterval(gk, r$t)
          cum[[length(cum) + 1]] <- data.frame(model = nm, group = k, age = gk,
            est = ifelse(j == 0, 0, r$ch[pmax(j, 1)]), lo = ifelse(j == 0, 0, r$lo[pmax(j, 1)]),
            hi = ifelse(j == 0, 0, r$hi[pmax(j, 1)]), n_group = sum(dd$grp == k), p_logrank = p_lr)
        }
      }
    }
  }
  list(metrics = cbind(do.call(rbind, metrics), N = nrow(d), cases = sum(d$Trait == 1), controls = sum(d$Trait == 0)),
       roc = do.call(rbind, roc), ors = do.call(rbind, ors), cum = if (length(cum)) do.call(rbind, cum))
}

# ---- figure for ONE target: A (pseudo-R2 bars + ROC), B (ORs), D (cumulative hazard) ----
# res: the list above (or the same four tables read back from CSV); d_model: the score
# drawn in D (default: the model with the largest AUC).
prs_occurrence_figure <- function(res, d_model = NULL, age_lim = c(20, 90)) {
  mods <- res$metrics$model
  pal  <- stats::setNames(c("#f2dccb", "#c44e52", "#4c72b0", "#e8a87c", "#55a868", "#8172b2", "#937860")[seq_along(mods)], mods)
  met  <- res$metrics; met$model <- factor(met$model, levels = mods)
  pA1 <- ggplot2::ggplot(met, ggplot2::aes(model, R2, fill = model)) +
    ggplot2::geom_col(colour = "grey20", width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", R2)), vjust = -0.4, size = 3) +
    ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.12))) +
    ggplot2::labs(x = NULL, y = expression(Pseudo * "-" * R^2)) +
    ggplot2::theme_classic(base_size = 10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
  roc <- res$roc; roc$model <- factor(roc$model, levels = mods)
  leg <- stats::setNames(sprintf("%s  %.3f (%.3f-%.3f)", met$model, met$AUC, met$AUC_lo, met$AUC_hi), met$model)
  pA2 <- ggplot2::ggplot(roc, ggplot2::aes(fpr, tpr, colour = model)) +
    ggplot2::geom_abline(linetype = "dashed", colour = "grey60") + ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::scale_colour_manual(values = pal, labels = leg, name = "AUC (95% CI)") +
    ggplot2::coord_equal() + ggplot2::labs(x = "1 - Specificity", y = "Sensitivity") +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0), legend.text = ggplot2::element_text(size = 7),
                   legend.title = ggplot2::element_text(size = 8), legend.background = ggplot2::element_blank())
  ors <- res$ors; ors$model <- factor(ors$model, levels = mods)
  ors$group <- factor(ors$group, levels = c("Per SD", "Q1", "Q2", "Q3", "Q4", "Q5", "Top 5%"),
                      labels = c("Per SD", "Q1", "Q2", "Q3 (Ref)", "Q4", "Q5", "Top 5%"))
  pB <- ggplot2::ggplot(ors, ggplot2::aes(group, OR, colour = model)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = OR_lo, ymax = OR_hi), position = ggplot2::position_dodge(width = 0.6), size = 0.35) +
    ggplot2::scale_colour_manual(values = pal, name = NULL) + ggplot2::scale_y_log10() +
    ggplot2::labs(x = NULL, y = "OR (95% CI)") + ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(legend.position = "top")
  pD <- NULL
  if (NROW(res$cum)) {
    if (is.null(d_model)) d_model <- as.character(met$model[met$model != "Covariates only"][which.max(met$AUC[met$model != "Covariates only"])])
    cu <- res$cum[res$cum$model == d_model, , drop = FALSE]
    if (nrow(cu)) {
      cu$group <- factor(cu$group, levels = c("0-20%", "20-80%", "80-100%"))
      p <- cu$p_logrank[1]
      pD <- ggplot2::ggplot(cu, ggplot2::aes(age, est, colour = group, fill = group)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
        ggplot2::geom_step(linewidth = 0.8) +
        ggplot2::scale_colour_manual(values = c(`0-20%` = "#f2c6a0", `20-80%` = "#4c72b0", `80-100%` = "#c44e52"),
                                     aesthetics = c("colour", "fill"), name = d_model) +
        ggplot2::coord_cartesian(xlim = age_lim) +
        ggplot2::annotate("text", x = age_lim[1], y = Inf, hjust = 0, vjust = 1.5, size = 3.2,
                          label = if (is.finite(p) && p < 0.001) "Log-rank P < 0.001" else sprintf("Log-rank P = %.3g", p)) +
        ggplot2::labs(x = "Age (years)", y = "Cumulative hazard of a first stone") +
        ggplot2::theme_classic(base_size = 10) +
        ggplot2::theme(legend.position = c(0.02, 0.85), legend.justification = c(0, 1), legend.background = ggplot2::element_blank())
    }
  }
  top <- patchwork::wrap_plots(pA1, pA2, nrow = 1)
  bottom <- if (is.null(pD)) pB else patchwork::wrap_plots(pB, pD, nrow = 1, widths = c(1.4, 1))
  (top / bottom) + patchwork::plot_annotation(tag_levels = list(if (is.null(pD)) c("A", "", "B") else c("A", "", "B", "D")))
}
