# =============================================================================
# prs_lowrisk_5y.R -- 5-year recurrence risk of low-risk groups defined by the PRS, alone
# or with EAU low risk (is any group below 20%?).
# -----------------------------------------------------------------------------
# Defines rec_lowrisk_5y(). Needs prs_splits.R (.ps_q) loaded first (and four_model_tables.R
# before it). Sourced from ~/ by 09_prs_case_control (section 10d) and by the UK Biobank
# low-risk replication.
# The score is ranked WITHIN ancestry (q = within-ancestry percentile, as every PRS split).
# Two outcomes:
#   First recurrence   one row per participant, time from the index stone to the first recurrence
#                      (per$time, per$status); EAU = EAU high risk at the index stone.
#   Any event          one row per transition (every inter-event interval, iv$gap, iv$event), the next stone
#                      within 5 years of each stone; EAU = EAU high risk at the start of each interval;
#                      PRS group fixed per participant; CI robust, clustered on participant
#                      (survfit id = , robust = TRUE).
# 5-year risk = 1 - Kaplan-Meier survival at H years (censoring handled by KM: nobody is dropped for short follow-up).
# Low-risk groups:
#   (a) percentile scan: PRS below each cut c = 0.05, 0.10, ..., 1.00 (c = 1: everyone), with EAU any and EAU low
#   (b) the paper's codings: not top 25% (bottom 75%), not top 5% (bottom 95%), Q1 (bottom 20%), Q1-Q2 (bottom 40%).
# Small cells: an estimate is NA when the group has fewer than min_n participants, or fewer than min_n
# events or event-free participants (transitions for any event) by H years; counts are not returned.
# Output: one row per (outcome, eau, group): risk5, risk5_lo, risk5_hi, below_20 (point estimate < 0.20),
# below_20_ci (upper 95% limit < 0.20).
# =============================================================================
rec_lowrisk_5y <- function(per, iv, H = 5, min_n = 20L, thr = 0.20) {
  per <- as.data.frame(per); iv <- as.data.frame(iv)
  per <- per[stats::complete.cases(per[, c("IID", "anc", "time", "status", "prs")]) & per$time > 0, , drop = FALSE]
  per$IID <- as.character(per$IID); per$anc <- as.character(per$anc); iv$IID <- as.character(iv$IID)
  per$q <- .ps_q(per$prs, per$anc)
  iv <- iv[iv$IID %in% per$IID & iv$gap > 0, , drop = FALSE]
  iv$q <- per$q[match(iv$IID, per$IID)]
  .km <- function(time, event, id = NULL) {
    if (length(time) < min_n) return(c(NA, NA, NA))
    ev5 <- sum(event == 1 & time <= H); free5 <- sum(time > H)
    if (ev5 < min_n || free5 < min_n) return(c(NA, NA, NA))
    f <- if (is.null(id)) survival::survfit(survival::Surv(time, event) ~ 1)
         else survival::survfit(survival::Surv(time, event) ~ 1, id = id, robust = TRUE)
    s <- summary(f, times = H, extend = TRUE)
    c(1 - s$surv, 1 - s$upper, 1 - s$lower)
  }
  groups <- c(lapply(setNames(seq(0.05, 1, by = 0.05), sprintf("Below %d%%", round(100 * seq(0.05, 1, by = 0.05)))),
                     function(c) function(q) if (c >= 1) rep(TRUE, length(q)) else q < c),
              list(`Not top 25% (bottom 75%)` = function(q) q < 0.75, `Not top 5% (bottom 95%)` = function(q) q < 0.95,
                   `Q1 (bottom 20%)` = function(q) q < 0.20, `Q1-Q2 (bottom 40%)` = function(q) q < 0.40))
  out <- list()
  for (eau in c("EAU any", "EAU low")) for (g in names(groups)) {
    # first recurrence: EAU at the index stone
    pk <- groups[[g]](per$q) & (eau == "EAU any" | (!is.na(per$eau) & per$eau == 0))
    r1 <- .km(per$time[pk], per$status[pk])
    # any event: EAU at the start of each interval
    ik <- groups[[g]](iv$q) & (eau == "EAU any" | (!is.na(iv$eau) & iv$eau == 0))
    r2 <- .km(iv$gap[ik], iv$event[ik], iv$IID[ik])
    out[[length(out) + 1]] <- data.frame(
      outcome = c("First recurrence", "Any event"), eau = eau, group = g,
      scan = grepl("^Below ", g), cut = if (grepl("^Below ", g)) as.numeric(sub("^Below (\\d+)%$", "\\1", g)) / 100 else NA_real_,
      risk5 = c(r1[1], r2[1]), risk5_lo = c(r1[2], r2[2]), risk5_hi = c(r1[3], r2[3]))
  }
  out <- do.call(rbind, out)
  out$below_20 <- out$risk5 < thr; out$below_20_ci <- out$risk5_hi < thr
  out
}
