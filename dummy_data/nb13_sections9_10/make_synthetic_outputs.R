# Synthetic versions of the four-model and PRS-split result tables written by
# aou/notebooks/09_prs_case_control.ipynb, in the same format, so that the
# summary_stats/reporting scripts can be run without All of Us access.
# All values are simulated. Runs the real functions in aou/lib/ with a small B.
#   Rscript dummy_data/nb13_sections9_10/make_synthetic_outputs.R   (from the repository root)
suppressMessages({ library(survival); library(pROC); library(dplyr) })
source("aou/lib/four_model_tables.R"); source("aou/lib/prs_splits.R")
OUT <- "dummy_data/nb13_sections9_10"
B <- 50L; K <- 5L; H <- 5; MIN <- 20L
FM_SCORES <- c(
  `UKB EUR (C+T 250 kb, p < 1e-4)`                 = "ukb_eur__ct250_p1e-4",
  `UKB EUR (LDpred2-auto)`                         = "ldp_ukb_eur__ldpred2",
  `UKB EUR (PRS-CSx)`                              = "ext_ukb_eur_prscsx__extcsx",
  `UKB + BBJ + FinnGen MA (C+T 250 kb, p < 1e-4)`  = "ukb_ksd__ct250_p1e-4",
  `Cao et al. 2025 (C+T, p < 1e-6)`                = "ext_cao_ct_p1e6__extct",
  `Cao et al. 2025 (LDpred2-auto)`                 = "ldp_cao_meta__ldpred2",
  `Cao et al. 2025 (PRS-CSx)`                      = "ext_cao_prscsx__extcsx",
  `New MA, AoU left out (C+T 250 kb, p < 1e-4)`    = "newma_xaou__ct250_p1e-4",
  `New MA, AoU left out (LDpred2-auto, EUR)`       = "ldp_newma_xaou_eur__ldpred2",
  `New MA, AoU left out (PRS-CSx)`                 = "ext_newma_xaou_prscsx__extcsx",
  `AoU occurrence (C+T 250 kb, p < 1e-4)`          = "aou_ksd__ct250_p1e-4",
  `AoU occurrence (LDpred2-auto, EUR)`             = "ldp_aou_eur__ldpred2")
FM_REC_ONLY <- c("aou_ksd__ct250_p1e-4", "ldp_aou_eur__ldpred2")
PANELS <- c("All ancestries", "AFR", "AMR", "EAS", "EUR", "MID", "SAS")
# correlation of each score with the latent genetic liability (arbitrary, for shape only)
RHO <- setNames(c(.20, .25, .27, .24, .18, .22, .24, .28, .32, .34, .30, .30), FM_SCORES)

set.seed(11); n <- 15000
anc <- sample(c("eur", "afr", "amr", "eas", "mid", "sas"), n, TRUE, prob = c(.5, .18, .18, .05, .045, .045))
G <- rnorm(n)
d0 <- data.frame(IID = paste0("s", 1:n), ancestry = anc, current_age = runif(n, 30, 80), sex = rbinom(n, 1, .5),
                 PC1 = rnorm(n), PC2 = rnorm(n))
for (k in FM_SCORES) d0[[k]] <- RHO[[k]] * G + sqrt(1 - RHO[[k]]^2) * rnorm(n) + (anc == "afr") * 0.3
d0$occurrence <- rbinom(n, 1, plogis(-2.6 + 0.45 * G + 0.01 * (d0$current_age - 50)))
# stone formers: recurrent events, hazard rising with G and EAU high risk
sf <- d0[d0$occurrence == 1 | seq_len(n) <= 3000, ]; sf$eau <- rbinom(nrow(sf), 1, .4)
sf$age_at_first_stone <- sf$current_age - runif(nrow(sf), 0, 20)
rows <- vector("list", 0)
for (i in seq_len(nrow(sf))) {
  lam <- 0.11 * exp(0.25 * G[match(sf$IID[i], d0$IID)] + 0.45 * sf$eau[i]); fu <- runif(1, 0.5, 12); t <- 0; k <- 1
  repeat { g <- rexp(1, lam); if (t + g > fu) { rows[[length(rows) + 1]] <- c(i, t, fu, 0, k); break }
    rows[[length(rows) + 1]] <- c(i, t, t + g, 1, k); t <- t + g; k <- k + 1 }
}
ag <- as.data.frame(do.call(rbind, rows)); names(ag) <- c("i", "tstart", "tstop", "event", "stratum")
ag$IID <- sf$IID[ag$i]; ag$eau <- sf$eau[ag$i]
per0 <- do.call(rbind, lapply(split(ag, ag$IID), function(a) data.frame(IID = a$IID[1],
  time = if (any(a$event == 1)) min(a$tstop[a$event == 1]) else max(a$tstop), status = as.integer(any(a$event == 1)))))
rec_base <- merge(per0, sf, by = "IID")
iv_gap <- data.frame(IID = ag$IID, gap = ag$tstop - ag$tstart, event = ag$event, stratum = ag$stratum, eau = ag$eau)
iv_ts <- ag[, c("IID", "tstart", "tstop", "event", "stratum", "eau")]
COV_OCC <- c("current_age", "sex", "PC1", "PC2"); COV_RC <- c("age_at_first_stone", "sex", "PC1", "PC2")

jobs <- rbind(expand.grid(outcome = "occurrence", score = names(FM_SCORES)[!FM_SCORES %in% FM_REC_ONLY], panel = PANELS, stringsAsFactors = FALSE),
              expand.grid(outcome = "recurrence", score = names(FM_SCORES), panel = PANELS, stringsAsFactors = FALSE))
run <- function(j, fun_occ, fun_rec, ivr) {
  jb <- jobs[j, ]; col <- FM_SCORES[[jb$score]]; allp <- jb$panel == "All ancestries"
  r <- tryCatch(if (jb$outcome == "occurrence") {
    d <- d0[allp | toupper(d0$ancestry) == jb$panel, ]
    fun_occ(data.frame(Y = d$occurrence, anc = d$ancestry, d[, COV_OCC], prs = d[[col]]), COV_OCC,
            anc_adjust = allp, K = K, B = B, seed = j, min_n = MIN)
  } else {
    p <- rec_base[allp | toupper(rec_base$ancestry) == jb$panel, ]
    per <- data.frame(IID = p$IID, anc = p$ancestry, time = p$time, status = p$status, eau = p$eau, p[, COV_RC], prs = p[[col]])
    fun_rec(per, ivr[ivr$IID %in% per$IID, ], COV_RC, H = H, anc_adjust = allp, K = K, B = B, seed = j, min_n = MIN)
  }, error = function(e) conditionMessage(e))
  if (is.character(r)) cat("ERROR", jb$outcome, jb$score, jb$panel, r, "\n")
  list(jb = jb, r = r)
}
coll <- function(res, oc, part) bind_rows(lapply(Filter(function(x) x$jb$outcome == oc && is.list(x$r), res), function(x)
  if (is.null(x$r[[part]])) NULL else cbind(outcome = oc, panel = x$jb$panel, score = x$jb$score,
                                             source = FM_SCORES[[x$jb$score]], x$r[[part]])))
t0 <- Sys.time()
res9 <- lapply(seq_len(nrow(jobs)), run, fun_occ = occ_two_model, fun_rec = rec_four_model, ivr = iv_gap)
for (oc in c("occurrence", "recurrence")) for (part in c("models", "reclass", "calib", "dca"))
  write.csv(coll(res9, oc, part), file.path(OUT, sprintf("four_model_%s%s_aou.csv", oc, if (part == "models") "" else paste0("_", part))), row.names = FALSE)
res10 <- lapply(seq_len(nrow(jobs)), run, fun_occ = occ_splits, fun_rec = rec_splits, ivr = iv_ts)
write.csv(coll(res10, "occurrence", "effects"), file.path(OUT, "prs_splits_occurrence_aou.csv"), row.names = FALSE)
write.csv(coll(res10, "recurrence", "effects"), file.path(OUT, "prs_splits_recurrence_aou.csv"), row.names = FALSE)
mcf <- coll(res10, "recurrence", "mcf"); mcf <- mcf[abs(mcf$time * 4 - round(mcf$time * 4)) < 1e-6, ]   # quarter-year grid keeps the file small
write.csv(mcf, file.path(OUT, "prs_splits_recurrence_mcf_aou.csv"), row.names = FALSE)
cat(sprintf("synthetic NB13 section 9-10 outputs written to %s in %.1f min\n", OUT, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
