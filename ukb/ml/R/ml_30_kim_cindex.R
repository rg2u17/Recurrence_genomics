## ml_30_kim_cindex.R: sensitivity analysis of the recurrent-event discrimination. Kim's C-index for
## recurrent events, each model against EAU high risk (the primary analysis is the stratified gap-time
## Harrell's C, ml_25 / ml_29).
##
## Kim S, Schaubel DE, McCullough KP. A C-index for recurrent event data.
## Biometrics 2018;74:734-43 (eq. 3-4). For a pair of participants (i, j):
##   comparable  if their observed event counts differ over the common follow-up
##               window [0, min(C_i, C_j)];
##   concordant  if the one with more events has the higher risk score.
##   C = sum_{i,j} I{N_i(C_i ^ C_j) > N_j(C_i ^ C_j)} h(s_i, s_j) / sum I{...}
## Unlike the stratified gap-time C (ml_09 cindex_5y) this is a participant-level,
## whole-follow-up statistic: it rewards ranking people by their recurrence burden.
##
## Here:
##   * time origin = start of the participant's first test interval (their first
##     stone in the recurrent-event frame); C_i = end of follow-up; events = every
##     further stone; tau truncates the window (Inf = whole follow-up, Kim's default;
##     5 = first 5 years);
##   * score = the model's risk score at that first interval (Kim's score is
##     time-fixed), EAU = the EAU high-risk flag at the first stone;
##   * tied scores count 1/2 and count ties are not comparable: the recurrent-event c statistic
##     of Spain et al., Diagn Progn Res 2026;10:23 ('C type4' in their vpmr code). Kim's
##     eq. 4 counts tied scores as discordant; with continuous scores this changes
##     nothing, but the binary EAU comparator needs the 1/2 rule to be compared fairly.
##     Spain et al. assume complete follow-up to a fixed horizon; with variable EHR
##     follow-up Kim's pairwise common window is kept;
##   * inference: exact leave-one-participant-out jackknife (participant = unit, as
##     Spain et al. recommend), computed from the pairwise row sums at no extra cost;
##     delta-C from the paired replicates. Two-sided z test; Holm across non-primary
##     models. The analytic U-statistic (Hoeffding) SE, the first term of Kim's
##     perturbation estimator, is kept as a column. run_kim_jackknife_ukb.R compares
##     these SEs with bootstrap and delete-d jackknife SEs (kim_se_check.csv).
##     A pair-level bootstrap is not feasible at All of Us sample sizes.
## The pair counts are computed once per block of participants and every model is
## scored inside the same pass, so all models cost about one O(n^2) sweep.
## Base R only: aou/notebooks/07_ml_external_validation.ipynb (cell 10e-iii) uses the same two functions.

## one row per participant: follow-up and event times from the first interval
kim_prep <- function(pid, tstart, tstop, event, tau = Inf) {
  pid <- as.character(pid); o <- order(pid, tstart)
  pid <- pid[o]; tstart <- tstart[o]; tstop <- tstop[o]; event <- as.integer(event[o])
  ids <- unique(pid); g <- match(pid, ids)
  t0  <- tapply(tstart, g, min)[as.character(seq_along(ids))]
  C   <- pmin(tapply(tstop, g, max)[as.character(seq_along(ids))] - t0, tau)
  et  <- tstop[event == 1L] - t0[g[event == 1L]]; eg <- g[event == 1L]
  keep <- et <= C[eg] & et > 0; et <- et[keep]; eg <- eg[keep]
  cnt <- tabulate(eg, length(ids)); K <- max(1L, cnt)
  E <- matrix(Inf, length(ids), K)
  if (length(et)) { oo <- order(eg, et); eg <- eg[oo]; et <- et[oo]
    E[cbind(eg, sequence(cnt[cnt > 0]))] <- et }
  list(pid = ids, C = unname(as.numeric(C)), E = E, n_events = cnt)
}

## S: participants x models matrix of risk scores (aligned to prep$pid, NA allowed);
## eau: EAU flag/score aligned to prep$pid. Returns one row per column of S.
kim_cindex <- function(prep, S, eau, chunk = 400L) {
  S <- as.matrix(S); n <- length(prep$C); ns <- ncol(S); K <- ncol(prep$E)
  mk <- (is.finite(S) & is.finite(eau)) * 1            # n x ns masks
  a <- e <- b <- matrix(0, n, ns)
  sgn_out <- function(x, I) { d <- outer(x[I], x, "-"); d[is.na(d)] <- 0; sign(d) }
  de_all <- NULL
  for (st in seq(1L, n, by = chunk)) {
    I <- st:min(n, st + chunk - 1L); m <- length(I)
    W <- outer(prep$C[I], prep$C, pmin)
    NI <- NJ <- matrix(0L, m, n)
    for (k in seq_len(K)) {
      NI <- NI + (prep$E[I, k] <= W)
      NJ <- NJ + (W >= rep(prep$E[, k], each = m))
    }
    cp <- sign(NI - NJ); ac <- abs(cp)                  # +1: row participant has more
    de <- sgn_out(as.numeric(eau), I)
    he <- ac * (1 + cp * de) / 2
    for (s in seq_len(ns)) {
      hm <- ac * (1 + cp * sgn_out(S[, s], I)) / 2
      a[I, s] <- hm %*% mk[, s]; e[I, s] <- he %*% mk[, s]; b[I, s] <- ac %*% mk[, s]
    }
  }
  do.call(rbind, lapply(seq_len(ns), function(s) {
    w <- mk[, s] == 1; nn <- sum(w)
    A <- a[w, s]; Ee <- e[w, s]; B <- b[w, s]
    cm <- sum(A) / sum(B); ce <- sum(Ee) / sum(B); thB <- sum(B) / (nn * (nn - 1))
    phm <- (A / (nn - 1) - cm * B / (nn - 1)) / thB
    phe <- (Ee / (nn - 1) - ce * B / (nn - 1)) / thB
    se <- function(p) 2 * stats::sd(p) / sqrt(nn)
    ## Reported: exact leave-one-participant-out jackknife. Dropping participant k
    ## removes all of k's pairs, i.e. 2*a_k from the ordered-pair numerator and
    ## 2*b_k from the denominator, so every replicate comes from the row sums at no
    ## extra cost. var = (n-1)/n * sum (theta_-k - mean)^2.
    jk <- function(num) { th <- (sum(num) - 2 * num) / (sum(B) - 2 * B)
      sqrt((nn - 1) / nn * sum((th - mean(th))^2)) }
    jk_d <- function() { tm <- (sum(A) - 2 * A) / (sum(B) - 2 * B); te <- (sum(Ee) - 2 * Ee) / (sum(B) - 2 * B)
      x <- tm - te; sqrt((nn - 1) / nn * sum((x - mean(x))^2)) }
    sm <- jk(A); s_e <- jk(Ee); sd_ <- jk_d(); dl <- cm - ce
    data.frame(model = colnames(S)[s], n_participants = nn,
               n_events = sum(prep$n_events[w]), comparable_pairs = sum(B) / 2,
               C_kim_model = cm, C_kim_model_lo = cm - 1.96 * sm, C_kim_model_hi = cm + 1.96 * sm,
               C_kim_eau = ce, C_kim_eau_lo = ce - 1.96 * s_e, C_kim_eau_hi = ce + 1.96 * s_e,
               delta_kim = dl, delta_kim_lo = dl - 1.96 * sd_, delta_kim_hi = dl + 1.96 * sd_,
               p_kim = 2 * stats::pnorm(-abs(dl / sd_)),
               se_jk_model = sm, se_jk_delta = sd_,
               se_analytic_model = se(phm), se_analytic_delta = se(phm - phe), stringsAsFactors = FALSE)
  }))
}

## ---- UK Biobank driver: every recurrent-event model, test split ------------------
## First-interval score per participant from .ag_scores (ml_25), EAU = the EAU-only
## PWP reference (ml_25 .eau_reference_lp; one binary predictor, so it ranks exactly
## as the EAU flag). Writes cfg$OUT_DIR/kim_delta_cindex.csv.
kim_delta_cindex_ukb <- function(registry, clean_df, ag_df, keys = NULL, taus = c(Inf, 5),
                                 primary_key = "pwp_gt_all_portable_prs_ag", B_check = 200L) {
  ag_keys <- names(registry)[vapply(registry, function(e) !identical(e$kind, "binary") &&
                                      identical(e$outcome, "ag"), logical(1))]
  if (!is.null(keys)) ag_keys <- intersect(ag_keys, keys)
  first <- function(d, x) { o <- order(as.character(d$participant_id), d$tstart)
    f <- !duplicated(as.character(d$participant_id)[o])
    stats::setNames(x[o][f], as.character(d$participant_id)[o][f]) }
  sc <- list(); ev <- NULL; eau <- NULL
  for (k in ag_keys) {
    vlog("Kim C scores: ", k)
    s <- tryCatch(.ag_scores(registry[[k]], clean_df, ag_df, "test"), error = function(e) NULL)
    if (is.null(s) || !any(is.finite(s$pred))) next
    d <- as.data.frame(s$df)
    if (is.null(ev)) {
      ev <- d
      pr <- tryCatch(.eau_reference_lp(s$train_pids, d, clean_df, ag_df), error = function(e) NULL)
      if (!is.null(pr)) eau <- first(d, pr)
    }
    sc[[k]] <- first(d, s$pred)
  }
  if (is.null(ev) || is.null(eau)) stop("no recurrent-event scores / EAU reference")
  ev <- ev[is.finite(ev$tstart) & is.finite(ev$tstop) & ev$tstop > ev$tstart, ]
  vlog("first test interval at stone: ",
       paste(names(table(first(ev, ev$from_event_num))), table(first(ev, ev$from_event_num)), collapse = ", "))
  out <- list()
  for (tau in taus) {
    pp <- kim_prep(ev$participant_id, ev$tstart, ev$tstop, ev$event, tau = tau)
    S  <- vapply(sc, function(v) unname(v[pp$pid]), numeric(length(pp$pid)))
    r  <- kim_cindex(pp, S, unname(eau[pp$pid]))
    r$tau <- if (is.finite(tau)) paste0(tau, " y") else "whole follow-up"
    r$se_check_boot <- NA_real_
    ## check the analytic SE of the primary delta against a participant bootstrap
    if (B_check > 0 && primary_key %in% colnames(S)) {
      set.seed(cfg$SEED); idx <- split(seq_len(nrow(ev)), as.character(ev$participant_id))
      bd <- vapply(seq_len(B_check), function(bb) {
        sm <- sample(names(idx), length(idx), replace = TRUE)
        rows <- unlist(idx[sm], use.names = FALSE)
        newid <- rep(seq_along(sm), lengths(idx[sm]))
        p2 <- kim_prep(newid, ev$tstart[rows], ev$tstop[rows], ev$event[rows], tau = tau)
        src <- sm[as.integer(p2$pid)]
        kim_cindex(p2, cbind(primary = S[match(src, pp$pid), primary_key]), unname(eau[src]))$delta_kim
      }, numeric(1))
      r$se_check_boot[r$model == primary_key] <- stats::sd(bd)
    }
    out[[length(out) + 1]] <- r
  }
  res <- dplyr::bind_rows(out) |>
    dplyr::rename(key = model) |>
    dplyr::mutate(model = vapply(key, function(k) registry[[k]]$model, ""),
                  label = vapply(key, function(k) registry[[k]]$label, ""),
                  primary = key == primary_key, .after = key) |>
    dplyr::group_by(tau) |>
    dplyr::mutate(p_kim_holm = { p <- p_kim; p[!primary] <- stats::p.adjust(p_kim[!primary], "holm"); p }) |>
    dplyr::ungroup() |>
    dplyr::arrange(tau, dplyr::desc(primary), dplyr::desc(delta_kim))
  data.table::fwrite(res, file.path(cfg$OUT_DIR, "kim_delta_cindex.csv"))
  res
}
