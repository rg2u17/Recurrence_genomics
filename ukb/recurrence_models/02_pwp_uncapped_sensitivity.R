# PWP sensitivity analysis: EAU risk and the presentation / intervention re-ascertained at every
# stone, compared with EAU frozen at the 4th stone and carried forward (the rule in pwp_eau_ukb.csv).
# Inputs (working directory, from 01_prognostic_accuracy_grid_search.Rmd): event_dates_long_ukb.csv,
# transitions_long_ukb.csv, dates_detailed_ukb.csv, event_covariates_ukb.rds (m6 = 6-month episodes).
# The PWP intervals are built as in the grid Rmd's andersen-gill chunk; every model is fitted on the
# same intervals (gap-time primary, total-time sensitivity; strata(from_event_num); robust variance
# clustered on participant; Breslow ties). Models: EAU capped / uncapped / uncapped with age < 25 at
# the first stone; intervention or presentation of the stone that opens the interval; interventions
# to date; EAU component counts.
# Outputs: pwp_uncapped_sensitivity_ukb.csv, pwp_uncapped_sensitivity_metrics_ukb.csv (aggregate).
# Run in the grid step's working directory, after the grid Rmd: Rscript 02_pwp_uncapped_sensitivity.R
suppressMessages({ library(survival); library(data.table) })

ev   <- fread("event_dates_long_ukb.csv")[, `:=`(participant_id = as.integer(participant_id),
                                                 event_date = as.Date(event_date))]
tl   <- fread("transitions_long_ukb.csv")[, participant_id := as.integer(participant_id)]
dd   <- fread("dates_detailed_ukb.csv")[, .(participant_id = as.integer(participant_id),
                                            index_date = as.Date(index_date))]
ecov <- as.data.table(readRDS("event_covariates_ukb.rds")$m6)
ecov[, participant_id := as.integer(participant_id)]

# ---- intervals: same construction as the `andersen-gill` chunk ------------------------
setorder(ev, participant_id, event_num)
ev[, next_date := shift(event_date, type = "lead"), by = participant_id]
last_dates <- tl[, .(last_date = max(as.Date(last_date), na.rm = TRUE)), by = participant_id]
eau_tl <- tl[, .(participant_id, event_num = from_event_num, eau_risk_tl = as.character(eau_risk))]
ag <- merge(ev, eau_tl, by = c("participant_id", "event_num"), all.x = TRUE)
setorder(ag, participant_id, event_num)
fill_down <- function(x) { for (i in seq_along(x)[-1]) if (is.na(x[i])) x[i] <- x[i - 1]; x }
ag[, eau_risk_tl := fill_down(eau_risk_tl), by = participant_id]     # as vctrs::vec_fill_missing(direction = "down")
ag <- merge(ag, last_dates, by = "participant_id", all.x = TRUE)
ag <- merge(ag, dd, by = "participant_id", all.x = TRUE)
ag[, `:=`(stop_date = fifelse(!is.na(next_date), next_date, last_date))]
ag[, `:=`(tstart = as.numeric(event_date - index_date) / 365.25,
          tstop  = as.numeric(stop_date  - index_date) / 365.25,
          event  = as.integer(!is.na(next_date)),
          from_event_num = event_num)]
ag <- ag[is.finite(tstart) & is.finite(tstop) & tstop > tstart]
ag[, gap := pmax(tstop - tstart, 1e-6)]
ag[, eau_published := as.integer(eau_risk_tl == "high_risk")]

# ---- per-event covariates (6-month episodes) --------------------------------------------
cc <- ecov[, .(participant_id, event_num, event_date_cov = as.Date(event_date),
               eau_unc = eau_high, ncrit_unc = eau_n_criteria,
               young_ev = young_onset, age_first = age_at_first_stone,
               presentation, intervention, interventions_before)]
ag <- merge(ag, cc, by = c("participant_id", "event_num"), all.x = TRUE)
setorder(ag, participant_id, event_num)
n_unmatched <- sum(is.na(ag$eau_unc))
n_datediff  <- sum(!is.na(ag$event_date_cov) & ag$event_date_cov != ag$event_date)

# capped = same per-event values, frozen at the 4th stone (isolates the cap itself)
ag[, cap_num := pmin(from_event_num, 4L)]
ag <- merge(ag, cc[event_num <= 4, .(participant_id, cap_num = event_num, eau_cap = eau_unc,
                                     ncrit_cap = ncrit_unc, young_cap = young_ev)],
            by = c("participant_id", "cap_num"), all.x = TRUE)
setorder(ag, participant_id, event_num)
ag[, eau_unc_first := as.integer(ncrit_unc >= 1 | (!is.na(age_first) & age_first < 25))]
ag[, `:=`(ncomp_cap = ncrit_cap + young_cap, ncomp_unc = ncrit_unc + young_ev)]
grp <- function(n) factor(fcase(n == 0, "0", n == 1, "1", n == 2, "2", default = "≥3"),
                          levels = c("0", "1", "2", "≥3"))
ag[, `:=`(ccgrp_cap = grp(ncomp_cap), ccgrp_unc = grp(ncomp_unc))]
ag[, `:=`(prev_presentation = factor(presentation, levels = c("Colic", "ESWL", "URS", "PCNL/open")),
          intervention_at_start = intervention,
          interventions_to_date = interventions_before + intervention)]
# numeric dummies (colic = reference) so pwp_optimism(), which takes numeric covariates, can refit them
ag[, `:=`(pres_eswl = as.integer(presentation == "ESWL"), pres_urs = as.integer(presentation == "URS"),
          pres_pcnl_open = as.integer(presentation == "PCNL/open"))]

cat(sprintf("PWP intervals: %s | participants %s | events %s | max stone no. %d\n",
            format(nrow(ag), big.mark = ","), format(uniqueN(ag$participant_id), big.mark = ","),
            format(sum(ag$event), big.mark = ","), max(ag$from_event_num)))
cat(sprintf("intervals with no per-event covariates: %d | event-date mismatches: %d\n", n_unmatched, n_datediff))
cat(sprintf("published EAU vs capped rebuild: %d of %d intervals differ (should be 0)\n",
            sum(ag$eau_published != ag$eau_cap, na.rm = TRUE), sum(!is.na(ag$eau_cap))))
x <- ag[from_event_num >= 5]
cat(sprintf("intervals opening at stone 5+: %s; EAU changes when uncapped in %s (%s low->high, %s high->low)\n",
            format(nrow(x), big.mark = ","), format(sum(x$eau_unc != x$eau_cap, na.rm = TRUE), big.mark = ","),
            format(sum(x$eau_unc > x$eau_cap, na.rm = TRUE), big.mark = ","),
            format(sum(x$eau_unc < x$eau_cap, na.rm = TRUE), big.mark = ",")))
cat(sprintf("EAU high-risk share of intervals: capped %.1f%% | uncapped %.1f%% | uncapped, age at 1st stone %.1f%%\n",
            100 * mean(ag$eau_cap, na.rm = TRUE), 100 * mean(ag$eau_unc, na.rm = TRUE),
            100 * mean(ag$eau_unc_first, na.rm = TRUE)))

# ---- fits ---------------------------------------------------------------------------------
cidx <- function(fit) {
  cc <- tryCatch(survival::concordance(fit), error = function(e) NULL)
  if (is.null(cc)) return(c(NA, NA, NA)); se <- sqrt(cc$var)
  c(cc$concordance, cc$concordance - 1.96 * se, cc$concordance + 1.96 * se)
}
fit_pwp <- function(rhs, clock) {
  lhs <- if (clock == "gap-time") "Surv(gap, event)" else "Surv(tstart, tstop, event)"
  f <- as.formula(paste(lhs, "~", rhs, "+ strata(from_event_num) + cluster(participant_id)"))
  coxph(f, data = ag, ties = "breslow")
}
MODELS <- list(
  "A  EAU capped (published rule)"              = "eau_cap",
  "B  EAU uncapped"                             = "eau_unc",
  "C  EAU uncapped, age<25 at 1st stone"        = "eau_unc_first",
  "D  Intervention at stone k-1 only"           = "intervention_at_start",
  "E  EAU capped + intervention k-1"            = "eau_cap + intervention_at_start",
  "F  EAU uncapped + intervention k-1"          = "eau_unc + intervention_at_start",
  "G  EAU uncapped + presentation k-1"          = "eau_unc + pres_eswl + pres_urs + pres_pcnl_open",
  "H  EAU uncapped + presentation k-1 + interventions to date" =
    "eau_unc + pres_eswl + pres_urs + pres_pcnl_open + interventions_to_date",
  "I  Component count capped (per component)"   = "ncomp_cap",
  "J  Component count uncapped (per component)" = "ncomp_unc",
  "K  Component group capped"                   = "ccgrp_cap",
  "L  Component group uncapped"                 = "ccgrp_unc")
res <- rbindlist(lapply(c("gap-time", "total-time"), function(clock) rbindlist(lapply(names(MODELS), function(nm) {
  fit <- fit_pwp(MODELS[[nm]], clock); s <- summary(fit); ci <- s$conf.int; co <- s$coefficients; cx <- cidx(fit)
  data.table(clock, model = nm, term = rownames(ci), HR = ci[, "exp(coef)"], CI_low = ci[, "lower .95"],
             CI_high = ci[, "upper .95"], robust_p = co[, "Pr(>|z|)"], c_index = cx[1], c_low = cx[2], c_high = cx[3],
             n_intervals = fit$n, n_events = fit$nevent, n_participants = uniqueN(ag$participant_id))
}))))
fwrite(res, "pwp_uncapped_sensitivity_ukb.csv")

show <- res[, .(clock, model, term, `HR (95% CI)` = sprintf("%.3f (%.3f-%.3f)", HR, CI_low, CI_high),
                p = signif(robust_p, 3), C = sprintf("%.3f", c_index))]
options(width = 200)
for (k in c("gap-time", "total-time")) { cat(sprintf("\n=== PWP %s ===\n", k)); print(show[clock == k, -1], row.names = FALSE) }

# ---- gap-time: optimism-corrected Harrell's C and 5-year AUC(t) ---------------------------
# As in the grid Rmd: pwp_optimism() (participant-resampling bootstrap, new id per draw) and
# timeROC on the gap-time scale with the centred linear predictor (no CI: timeROC ignores
# clustering). The grouped component-count models (K, L) are skipped: pwp_optimism needs
# numeric terms.
source("pwp_reporting.R")
B_OPT <- as.integer(Sys.getenv("PWP_B", "500"))
td5 <- function(fit) {
  if (!requireNamespace("timeROC", quietly = TRUE)) return(NA_real_)
  cf <- coef(fit); X <- model.matrix(fit); lp <- as.numeric(sweep(X, 2, fit$means, "-") %*% cf)
  y <- fit$y; t <- y[, ncol(y) - 1]; d <- y[, ncol(y)]
  a <- timeROC::timeROC(T = t, delta = d, marker = lp, cause = 1, times = c(1, 5), iid = FALSE)
  as.numeric(a$AUC[match(5, a$times)])
}
setDF(ag)
thesis_metrics <- rbindlist(lapply(setdiff(names(MODELS), grep("^[KL] ", names(MODELS), value = TRUE)), function(nm) {
  covs <- trimws(strsplit(MODELS[[nm]], "+", fixed = TRUE)[[1]])
  op <- pwp_optimism(ag, covars = covs, B = B_OPT, verbose = FALSE)
  c_row <- op[op$metric == "C-index", ]
  data.table(model = nm, c_apparent = c_row$apparent, c_optimism_corrected = c_row$corrected,
             c_corr_low = c_row$corrected_lo, c_corr_high = c_row$corrected_hi,
             calibration_slope = op$corrected[op$metric == "Calibration slope"],
             td_auc_5y = td5(fit_pwp(MODELS[[nm]], "gap-time")), B = B_OPT)
}))
setDT(ag)
fwrite(thesis_metrics, "pwp_uncapped_sensitivity_metrics_ukb.csv")
cat("\n=== PWP gap-time: optimism-corrected C and 5-year time-dependent AUC ===\n")
print(thesis_metrics[, .(model, `C corrected (95% CI)` = sprintf("%.3f (%.3f-%.3f)", c_optimism_corrected, c_corr_low, c_corr_high),
                         `AUC(5y)` = sprintf("%.3f", td_auc_5y), slope = calibration_slope)], row.names = FALSE)

# interventions by stone number (context for the k-1 terms)
cat("\nintervention at the opening stone, by stone number (intervals):\n")
print(dcast(ag[, .N, by = .(stone = pmin(from_event_num, 6L), prev_presentation)], stone ~ prev_presentation,
            value.var = "N", fill = 0L))
cat("\nSaved: pwp_uncapped_sensitivity_ukb.csv, pwp_uncapped_sensitivity_metrics_ukb.csv\n")
