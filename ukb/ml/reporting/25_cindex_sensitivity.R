## 25_cindex_sensitivity.R: supplementary table, recurrent-event discrimination under each C-index, from
## aggregate results only. Primary: stratified gap-time Harrell's C at 5 y. Sensitivity: Uno's C (same
## resamples) and Kim's recurrent-event C (whole follow-up and 5 y). Rows: the six recurrent-event models exported
## to All of Us (ICD-pair set), plus EAU. Cohorts: UK Biobank internal test (reference) and All of Us (all
## ancestries). Harrell model/EAU CIs are blank where the input has no CI columns.
## Reads outputs_icd_pair/uno_delta_cindex.csv, kim_delta_cindex.csv; aou_results/<ICD-pair set>/
## aou_uno_delta_cindex and aou_kim_delta_cindex exports. Writes tabS_cindex_sensitivity.csv to report/.
## Run from ukb/ml/: Rscript reporting/25_cindex_sensitivity.R
suppressPackageStartupMessages(library(dplyr))
source("reporting/config_local.R")
OUT <- REPORT_DIR
A   <- file.path("aou_results", AOU_MODEL_SETS[["icd_pair"]])
U   <- UKB_SETS$icd_pair$out
POP <- "all ancestries"
MODEL <- c(pwp_gt = "PWP gap-time", pwp_tt = "PWP total-time", xgb_ag = "XGBoost (Cox)", deepsurv = "DeepSurv")

ci  <- function(e, l, h) ifelse(is.na(e), "", ifelse(is.na(l), sprintf("%.3f", e), sprintf("%.3f (%.3f to %.3f)", e, l, h)))
dci <- function(e, l, h) ifelse(is.na(e), "", sprintf("%+.3f (%+.3f to %+.3f)", e, l, h))
pf  <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", formatC(signif(p, 2), digits = 2, format = "fg", flag = "#")))
fill <- function(x) { for (v in c("C_harrell_model_lo", "C_harrell_model_hi", "C_harrell_eau_lo", "C_harrell_eau_hi"))
  if (!v %in% names(x)) x[[v]] <- NA_real_; x }

one <- function(uno, kim, cohort) {
  keys <- uno$key[grepl("_(all_portable|all_portable_prs)_ag$", uno$key) &
                  sub("_(all_portable_prs|all_portable)_ag$", "", uno$key) %in% names(MODEL)]
  kw <- kim %>% filter(tau == "whole follow-up"); k5 <- kim %>% filter(tau == "5 y")
  mrow <- function(k) {
    u <- uno[uno$key == k, ]; a <- kw[kw$key == k, ]; b <- k5[k5$key == k, ]
    tibble(cohort, model = paste0(MODEL[sub("_(all_portable_prs|all_portable)_ag$", "", k)], ifelse(grepl("prs", k), " + PRS", "")),
           primary = isTRUE(u$primary),
           harrell = ci(u$C_harrell_model, u$C_harrell_model_lo, u$C_harrell_model_hi),
           harrell_delta = dci(u$delta_harrell, u$delta_harrell_lo, u$delta_harrell_hi),
           harrell_p = pf(u$p_harrell), harrell_p_holm = pf(ifelse(u$primary, NA, u$p_harrell_holm)),
           uno = ci(u$C_uno_model, u$C_uno_model_lo, u$C_uno_model_hi),
           uno_delta = dci(u$delta_uno, u$delta_uno_lo, u$delta_uno_hi), uno_p = pf(u$p_uno),
           kim_whole = ci(a$C_kim_model, a$C_kim_model_lo, a$C_kim_model_hi),
           kim_whole_delta = dci(a$delta_kim, a$delta_kim_lo, a$delta_kim_hi), kim_whole_p = pf(a$p_kim),
           kim_5y = ci(b$C_kim_model, b$C_kim_model_lo, b$C_kim_model_hi),
           kim_5y_delta = dci(b$delta_kim, b$delta_kim_lo, b$delta_kim_hi), kim_5y_p = pf(b$p_kim),
           sortC = u$C_harrell_model)
  }
  u1 <- uno[1, ]; a1 <- kw[1, ]; b1 <- k5[1, ]
  eau <- tibble(cohort, model = "EAU high risk (reference)", primary = FALSE,
                harrell = ci(u1$C_harrell_eau, u1$C_harrell_eau_lo, u1$C_harrell_eau_hi),
                uno = ci(u1$C_uno_eau, u1$C_uno_eau_lo, u1$C_uno_eau_hi),
                kim_whole = ci(a1$C_kim_eau, a1$C_kim_eau_lo, a1$C_kim_eau_hi),
                kim_5y = ci(b1$C_kim_eau, b1$C_kim_eau_lo, b1$C_kim_eau_hi), sortC = -Inf)
  bind_rows(lapply(keys, mrow)) %>% arrange(desc(primary), desc(sortC)) %>% bind_rows(eau)
}
ukb <- one(fill(read.csv(file.path(U, "uno_delta_cindex.csv"))),
           read.csv(file.path(U, "kim_delta_cindex.csv")), "UK Biobank (internal test)")
aou <- one(fill(read.csv(file.path(A, sprintf("aou_uno_delta_cindex__%s.csv", AOU_MODEL_SETS[["icd_pair"]]))) %>% filter(population == POP)),
           read.csv(file.path(A, sprintf("aou_kim_delta_cindex__%s.csv", AOU_MODEL_SETS[["icd_pair"]]))) %>% filter(population == POP),
           "All of Us (external validation)")
TAB <- bind_rows(aou, ukb) %>% select(-sortC) %>% mutate(across(everything(), ~ ifelse(is.na(.x), "", as.character(.x))))
write.csv(TAB, file.path(OUT, "tabS_cindex_sensitivity.csv"), row.names = FALSE)
print(as.data.frame(TAB %>% select(cohort, model, harrell, harrell_delta, harrell_p, kim_whole_delta, kim_whole_p)), right = FALSE)
