# Stone-free rate after standard SWL for renal stones: random-effects meta-analysis of proportions from the control
# arms of published RCTs. The pooled rate and its 95% CI are the "ESWL renal" input of 09_prs_case_control section 10i.
# Inputs (prepared; folder KSD_SWL_RCT, default KSD_WORK/swl_rct): Rearranged_for_MA_new.csv (alpha-blocker RCTs:
# control arm = SWL without an alpha-blocker) and Stent.csv (pre-stenting RCTs: control arm = SWL without a stent), with
# per-study control-arm counts. Outputs: DIR_FIGURES/stone_free/swl_renal_sfr_studies.csv, swl_renal_sfr_meta.csv, swl_renal_sfr_forest.png.
# Run from summary_stats/reporting/: Rscript stone_free_swl_sfr_meta.R
# Arms kept: control arms whose stones were all renal (upper / middle / lower pole or pelvis flags only; any ureteric
# or renal-and-ureteric flag excluded). A control arm shared by two comparisons (rows repeated per treatment arm)
# is counted once. Stone-free = Control SF_n / Control_n (the *_SF_percent columns are % of the whole trial).
# Primary: logit-transformed proportions, inverse variance, REML tau^2, Hartung-Knapp CI; sensitivity: GLMM.
source("../config.R")
suppressMessages({ library(meta); library(dplyr) })
D <- Sys.getenv("KSD_SWL_RCT", file.path(KSD_WORK, "swl_rct"))   # the prepared RCT extraction tables
ab <- read.csv(file.path(D, "Rearranged_for_MA_new.csv"), check.names = FALSE, fileEncoding = "UTF-8-BOM")
st <- read.csv(file.path(D, "Stent.csv"), check.names = FALSE, fileEncoding = "UTF-8-BOM")
loc_renal <- c("UP", "MP", "LP", "RP"); loc_ure <- c("Prox_ureter", "Mid_ureter", "Dist_ureter", "Renal_and_ureteric")
flag <- function(d, k) { v <- suppressWarnings(as.numeric(d[[paste0("Control_", k, "_n")]])); !is.na(v) & v > 0 }
arms <- function(d, sf_col, src) {
  d <- d[!is.na(d$Author) & d$Author != "", ]
  ren <- Reduce(`|`, lapply(loc_renal, function(k) flag(d, k))); ure <- Reduce(`|`, lapply(loc_ure, function(k) flag(d, k)))
  data.frame(study = paste(trimws(d$Author), sub("[ab]$", "", d$Year)), source = src,
             sf = suppressWarnings(as.numeric(d[[sf_col]])), n = suppressWarnings(as.numeric(d$Control_n)),
             renal_only = ren & !ure, fu_months = d[[grep("Control.?FU_time_months", names(d), value = TRUE)[1]]])
}
a <- bind_rows(arms(ab, "Control SF_n", "Alpha-blocker RCTs (no alpha-blocker arm)"),
               arms(st, "Control_SF_n", "Pre-stenting RCTs (no stent arm)"))
dat <- a %>% filter(renal_only, is.finite(sf), is.finite(n), n > 0) %>% distinct(study, sf, n, .keep_all = TRUE)
stopifnot(!anyDuplicated(dat$study), all(dat$sf <= dat$n))
print(dat, row.names = FALSE)
m  <- metaprop(sf, n, studlab = study, data = dat, sm = "PLO", method = "Inverse", method.tau = "REML",
               method.random.ci = "HK", prediction = TRUE, subgroup = source)
mg <- metaprop(sf, n, studlab = study, data = dat, sm = "PLO", method = "GLMM", prediction = TRUE)
print(summary(m)); print(summary(mg))
il <- function(x) 1 / (1 + exp(-x))
out <- data.frame(
  analysis = c("Primary: inverse variance, logit, REML, Hartung-Knapp", "Sensitivity: GLMM (random intercept logistic)"),
  k = c(m$k, mg$k), n = sum(dat$n),
  sfr = il(c(m$TE.random, mg$TE.random)), lo = il(c(m$lower.random, mg$lower.random)), hi = il(c(m$upper.random, mg$upper.random)),
  pi_lo = il(c(m$lower.predict, mg$lower.predict)), pi_hi = il(c(m$upper.predict, mg$upper.predict)),
  I2 = c(m$I2, mg$I2), tau2 = c(m$tau2, mg$tau2))
print(out)
OUT <- file.path(DIR_FIGURES, "stone_free"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
write.csv(dat, file.path(OUT, "swl_renal_sfr_studies.csv"), row.names = FALSE)
write.csv(out, file.path(OUT, "swl_renal_sfr_meta.csv"), row.names = FALSE)
png(file.path(OUT, "swl_renal_sfr_forest.png"), width = 2600, height = 1500, res = 250)
forest(m, leftcols = c("studlab", "event", "n"), leftlabs = c("Study", "Stone-free", "Treated"), xlab = "Stone-free rate after SWL (renal stones)",
       pscale = 100, digits = 0, print.subgroup.labels = TRUE, col.diamond = "#0072B2")
invisible(dev.off())
