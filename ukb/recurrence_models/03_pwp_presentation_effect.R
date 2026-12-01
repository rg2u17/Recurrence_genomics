# Effect of the presentation / intervention of a stone on the risk of the next stone. Exposure: the
# most definitive intervention in the episode that opens the interval (URS = reference / Colic / ESWL
# / PCNL/open); EAU and presentation are taken at every stone and age is age at that stone.
#   1. PWP gap-time (primary) and total-time: presentation alone, + EAU, + age, + interventions
#      before this stone; any intervention vs colic
#   2. effect modification by stone number (1 / 2 / 3 / 4+), robust Wald test
#   3. frailty (coxme random intercept), total-time
#   4. 30-day episodes (w30) sensitivity
#   5. Kaplan-Meier cumulative incidence of the next stone at 1 and 5 years
#   6. Harrell's C, optimism-corrected C and 5-year AUC(t) for EAU + age with and without presentation
# Inputs (working directory, from 01_prognostic_accuracy_grid_search.Rmd): event_dates_long_ukb.csv,
# transitions_long_ukb.csv, dates_detailed_ukb.csv, event_covariates_ukb.rds (m6, w30).
# Outputs (aggregate): presentation_effect_{hr,by_stone,km,metrics}_ukb.csv. PWP_B sets the number of
# bootstrap replicates (default 500). Run in the grid step's working directory: Rscript 03_pwp_presentation_effect.R
suppressMessages({ library(survival); library(data.table) })
B_OPT <- as.integer(Sys.getenv("PWP_B", "500"))
PRES  <- c("URS", "Colic", "ESWL", "PCNL/open")     # first level = reference

ev   <- fread("event_dates_long_ukb.csv")[, `:=`(participant_id = as.integer(participant_id),
                                                 event_date = as.Date(event_date))]
tl   <- fread("transitions_long_ukb.csv")[, participant_id := as.integer(participant_id)]
dd   <- fread("dates_detailed_ukb.csv")[, .(participant_id = as.integer(participant_id),
                                            index_date = as.Date(index_date))]
ecov <- readRDS("event_covariates_ukb.rds")
last_dates <- tl[, .(last_date = max(as.Date(last_date), na.rm = TRUE)), by = participant_id]

add_covs <- function(ag, cv) {
  cv <- as.data.table(cv)[, .(participant_id = as.integer(participant_id), event_num = as.integer(event_num),
                              eau_high, presentation, intervention, interventions_before, age_at_event)]
  ag <- merge(ag, cv, by = c("participant_id", "event_num"), all.x = TRUE)
  stopifnot(!anyNA(ag$presentation), !anyNA(ag$eau_high))
  ag[, `:=`(pres = factor(presentation, levels = PRES),
            pres_eswl = as.integer(presentation == "ESWL"), pres_urs = as.integer(presentation == "URS"),
            pres_pcnl_open = as.integer(presentation == "PCNL/open"),
            age10 = age_at_event / 10,
            stone_grp = factor(pmin(from_event_num, 4L), levels = 1:4, labels = c("1", "2", "3", "4+")))]
  setorder(ag, participant_id, event_num)
  ag
}

# ---- intervals: 6-month episodes, same construction as the `andersen-gill` chunk --------
setorder(ev, participant_id, event_num)
ev[, next_date := shift(event_date, type = "lead"), by = participant_id]
ag <- merge(merge(ev, last_dates, by = "participant_id", all.x = TRUE), dd, by = "participant_id", all.x = TRUE)
ag[, stop_date := fifelse(!is.na(next_date), next_date, last_date)]
ag[, `:=`(tstart = as.numeric(event_date - index_date) / 365.25,
          tstop  = as.numeric(stop_date  - index_date) / 365.25,
          event  = as.integer(!is.na(next_date)), from_event_num = event_num)]
ag <- ag[is.finite(tstart) & is.finite(tstop) & tstop > tstart]
ag[, gap := pmax(tstop - tstart, 1e-6)]
ag <- add_covs(ag, ecov$m6)

# ---- intervals: 30-day episodes (sensitivity), built the same way from ecov$w30 ----------
w <- as.data.table(ecov$w30)[, .(participant_id = as.integer(participant_id), event_num = as.integer(event_num),
                                 event_date = as.Date(event_date))]
setorder(w, participant_id, event_num)
w[, `:=`(next_date = shift(event_date, type = "lead"), index_date = rep(event_date[1], .N)), by = participant_id]
w <- merge(w, last_dates, by = "participant_id", all.x = TRUE)
w[, `:=`(last_date = pmax(last_date, event_date, na.rm = TRUE))]
w[, stop_date := fifelse(!is.na(next_date), next_date, last_date)]
w[, `:=`(tstart = as.numeric(event_date - index_date) / 365.25, tstop = as.numeric(stop_date - index_date) / 365.25,
         event = as.integer(!is.na(next_date)), from_event_num = event_num)]
w <- w[is.finite(tstart) & is.finite(tstop) & tstop > tstart]
w[, gap := pmax(tstop - tstart, 1e-6)]
w <- add_covs(w, ecov$w30)

cat(sprintf("6-month episodes: %s intervals | %s participants | %s next stones\n",
            format(nrow(ag), big.mark = ","), format(uniqueN(ag$participant_id), big.mark = ","),
            format(sum(ag$event), big.mark = ",")))
cat(sprintf("30-day episodes:  %s intervals | %s participants | %s next stones\n",
            format(nrow(w), big.mark = ","), format(uniqueN(w$participant_id), big.mark = ","),
            format(sum(w$event), big.mark = ",")))
cat("\nPresentation of the stone opening each interval (6-month episodes):\n")
print(dcast(ag[, .N, by = .(stone = stone_grp, pres)], stone ~ pres, value.var = "N", fill = 0L))

# ---- 1. PWP models -------------------------------------------------------------------------
cidx <- function(fit) {
  cc <- tryCatch(survival::concordance(fit), error = function(e) NULL)
  if (is.null(cc)) return(c(NA, NA, NA)); se <- sqrt(cc$var)
  c(cc$concordance, cc$concordance - 1.96 * se, cc$concordance + 1.96 * se)
}
fit_pwp <- function(rhs, clock, data) {
  lhs <- if (clock == "gap-time") "Surv(gap, event)" else "Surv(tstart, tstop, event)"
  coxph(as.formula(paste(lhs, "~", rhs, "+ strata(from_event_num) + cluster(participant_id)")),
        data = data, ties = "breslow")
}
tidy <- function(fit, ...) {
  s <- summary(fit); ci <- s$conf.int; co <- s$coefficients; cx <- cidx(fit)
  data.table(..., term = rownames(ci), HR = ci[, "exp(coef)"], CI_low = ci[, "lower .95"], CI_high = ci[, "upper .95"],
             robust_p = co[, "Pr(>|z|)"], c_index = cx[1], c_low = cx[2], c_high = cx[3],
             n_intervals = fit$n, n_events = fit$nevent)
}
MODELS <- c(
  "P1  presentation"                                 = "pres",
  "P2  presentation + EAU"                           = "pres + eau_high",
  "P3  presentation + EAU + age (primary)"           = "pres + eau_high + age10",
  "P4  P3 + interventions before this stone"         = "pres + eau_high + age10 + interventions_before",
  "I1  any intervention + EAU + age"                 = "intervention + eau_high + age10",
  "R0  EAU + age (reference for discrimination)"     = "eau_high + age10")
res <- rbindlist(lapply(c("gap-time", "total-time"), function(clock) rbindlist(lapply(names(MODELS), function(nm)
  tidy(fit_pwp(MODELS[[nm]], clock, ag), episodes = "6-month", clock = clock, model = nm)))))
res <- rbind(res, tidy(fit_pwp(MODELS[["P3  presentation + EAU + age (primary)"]], "gap-time", w),
                       episodes = "30-day", clock = "gap-time", model = "P3  presentation + EAU + age (primary)"))

# ---- 3. frailty (total-time, random intercept per participant) -----------------------------
if (requireNamespace("coxme", quietly = TRUE)) {
  fr <- tryCatch(coxme::coxme(Surv(tstart, tstop, event) ~ pres + eau_high + age10 + (1 | participant_id),
                              data = ag), error = function(e) { message("frailty failed: ", conditionMessage(e)); NULL })
  if (!is.null(fr)) {
    b <- coxme::fixef(fr); se <- sqrt(diag(as.matrix(vcov(fr))))
    res <- rbind(res, data.table(episodes = "6-month", clock = "total-time (frailty)",
                                 model = "F3  presentation + EAU + age, frailty", term = names(b),
                                 HR = exp(b), CI_low = exp(b - 1.96 * se), CI_high = exp(b + 1.96 * se),
                                 robust_p = 2 * pnorm(-abs(b / se)), c_index = NA_real_, c_low = NA_real_,
                                 c_high = NA_real_, n_intervals = nrow(ag), n_events = sum(ag$event)), fill = TRUE)
    cat(sprintf("\nfrailty variance (presentation + EAU + age): %.3f\n", unlist(coxme::VarCorr(fr))[1]))
  }
}
res[, term := sub("^pres", "", term)]
fwrite(res, "presentation_effect_hr_ukb.csv")

show <- function(x) x[, .(model, term, `HR (95% CI)` = sprintf("%.2f (%.2f-%.2f)", HR, CI_low, CI_high),
                          p = signif(robust_p, 3), C = fifelse(is.na(c_index), "", sprintf("%.3f", c_index)))]
options(width = 200)
for (k in unique(res[, paste(episodes, clock, sep = " | ")])) {
  cat(sprintf("\n=== %s ===\n", k)); print(show(res[paste(episodes, clock, sep = " | ") == k]), row.names = FALSE)
}

# ---- 2. effect modification by stone number ------------------------------------------------
fi <- fit_pwp("pres * stone_grp + eau_high + age10", "gap-time", ag)
int_terms <- grep(":", names(coef(fi)), value = TRUE)
int_terms <- int_terms[is.finite(coef(fi)[int_terms])]
bi <- coef(fi)[int_terms]; Vi <- vcov(fi)[int_terms, int_terms]
wald <- as.numeric(t(bi) %*% solve(Vi, bi))
cat(sprintf("\nPresentation x stone number (gap-time, robust Wald): chi2 = %.1f on %d df, p = %.3g\n",
            wald, length(bi), pchisq(wald, length(bi), lower.tail = FALSE)))
by_stone <- rbindlist(lapply(levels(ag$stone_grp), function(g) {
  d <- ag[stone_grp == g]
  tidy(fit_pwp("pres + eau_high + age10", "gap-time", d), stone = g,
       n_participants = uniqueN(d$participant_id))[grepl("^pres", term)]
}))
by_stone[, term := sub("^pres", "", term)]
by_stone[, interaction_wald_p := pchisq(wald, length(bi), lower.tail = FALSE)]
fwrite(by_stone, "presentation_effect_by_stone_ukb.csv")
cat("Presentation HR (vs URS) within each stone number, adjusted for EAU + age (gap-time):\n")
print(dcast(by_stone[, .(stone, term, hr = sprintf("%.2f (%.2f-%.2f)", HR, CI_low, CI_high))],
            stone ~ term, value.var = "hr"), row.names = FALSE)

# ---- 5. absolute risk: KM cumulative incidence of the next stone --------------------------
km_tab <- function(d, by, label) {
  rbindlist(lapply(split(d, by = by, keep.by = TRUE), function(x) {
    f <- survfit(Surv(gap, event) ~ 1, data = x)
    s <- summary(f, times = c(1, 5), extend = TRUE)
    data.table(analysis = label, group = paste(vapply(x[1, ..by], as.character, ""), collapse = " / "), n = nrow(x),
               next_stones = sum(x$event), years = s$time,
               cum_inc = 1 - s$surv, ci_low = 1 - s$upper, ci_high = 1 - s$lower)
  }))
}
s1 <- ag[from_event_num == 1]
km <- rbind(km_tab(s1, "pres", "from stone 1, by presentation"),
            km_tab(s1[, eau := fifelse(eau_high == 1, "EAU high", "EAU low")], c("eau", "pres"),
                   "from stone 1, by EAU x presentation"),
            km_tab(ag, "pres", "any stone (pooled intervals), by presentation"))
fwrite(km, "presentation_effect_km_ukb.csv")
cat("\nCumulative incidence of the next stone (Kaplan-Meier, 1 - S):\n")
print(dcast(km[, .(analysis, group, n, yrs = paste0(years, "y"),
                   v = sprintf("%.1f%% (%.1f-%.1f)", 100 * cum_inc, 100 * ci_low, 100 * ci_high))],
            analysis + group + n ~ yrs, value.var = "v"), row.names = FALSE)

# ---- 6. discrimination: does presentation add to EAU + age? ------------------------------
source("pwp_reporting.R")
td5 <- function(fit) {
  if (!requireNamespace("timeROC", quietly = TRUE)) return(NA_real_)
  cf <- coef(fit); X <- model.matrix(fit); lp <- as.numeric(sweep(X, 2, fit$means, "-") %*% cf)
  y <- fit$y; a <- timeROC::timeROC(T = y[, ncol(y) - 1], delta = y[, ncol(y)], marker = lp, cause = 1,
                                    times = c(1, 5), iid = FALSE)
  as.numeric(a$AUC[match(5, a$times)])
}
DISC <- c("EAU + age"                      = "eau_high + age10",
          "EAU + age + presentation"       = "eau_high + age10 + pres_eswl + pres_urs + pres_pcnl_open",
          "EAU + age + any intervention"   = "eau_high + age10 + intervention")
agf <- as.data.frame(ag)
met <- rbindlist(lapply(names(DISC), function(nm) {
  covs <- trimws(strsplit(DISC[[nm]], "+", fixed = TRUE)[[1]])
  op <- pwp_optimism(agf, covars = covs, B = B_OPT, verbose = FALSE)
  cr <- if (is.null(op)) NULL else as.data.table(op)[metric == "C-index"]
  data.table(model = nm, c_apparent = cr$apparent, c_optimism_corrected = cr$corrected,
             c_corr_low = cr$corrected_lo, c_corr_high = cr$corrected_hi,
             td_auc_5y = td5(fit_pwp(DISC[[nm]], "gap-time", ag)), B = B_OPT)
}))
fwrite(met, "presentation_effect_metrics_ukb.csv")
cat("\nDiscrimination (PWP gap-time):\n")
print(met[, .(model, `C corrected (95% CI)` = sprintf("%.3f (%.3f-%.3f)", c_optimism_corrected, c_corr_low, c_corr_high),
              `AUC(5y)` = sprintf("%.3f", td_auc_5y))], row.names = FALSE)
cat("\nSaved: presentation_effect_hr_ukb.csv, presentation_effect_by_stone_ukb.csv,",
    "presentation_effect_km_ukb.csv, presentation_effect_metrics_ukb.csv\n")
