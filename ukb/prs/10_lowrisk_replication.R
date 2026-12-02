# UK Biobank replication of the All of Us 5-year low-risk analysis (bottom of the PRS + EAU low risk), with the
# same function (rec_lowrisk_5y in aou/lib/prs_lowrisk_5y.R), groups, H = 5 and min_n = 20, on UK Biobank stone
# formers scored with the Updated MA that leaves UK Biobank out (external here):
#   ldp  LDpred2-auto EUR  LDpred2_newMA_xUKB_EUR_score.sscore  (primary)
#   csx  PRS-CSx META      PRSCSx_newMA_xUKB_score.sscore      (secondary)
# Phenotypes as 09_four_model_tables.R: first recurrence from the index stone with EAU at the index stone; any
# event = every inter-event interval with EAU at its start. The phenotype file has no ancestry column, so there
# is one panel (anc = "UKB") and the percentile is taken across all genotyped stone formers.
# In : the scores from 06/07, pheno_allsf_nsf.txt, the recurrence hand-offs and four_model_tables.R,
#      prs_splits.R and prs_lowrisk_5y.R from aou/lib, all in the working directory
# Out: {prs_splits_lowrisk5y_recurrence_ukb,ukb_lowrisk_headline_vs_aou,ukb_newma_xukb_score_checks}.csv
# Run: Rscript 10_lowrisk_replication.R (in that working directory)
suppressMessages({ library(data.table); library(dplyr); library(survival) })
source("four_model_tables.R")
source("prs_splits.R")       # .ps_q
source("prs_lowrisk_5y.R")   # rec_lowrisk_5y
H <- 5; MIN_N <- 20L
PCS <- paste0("PC", 1:10)

# ---- scores (plink2 .sscore SCORE1_SUM, or plink 1.9 .profile SCORESUM) ----
SCORES <- c(`Updated MA, UKB left out (LDpred2-auto, EUR)` = "LDpred2_newMA_xUKB_EUR_score",
            `Updated MA, UKB left out (PRS-CSx)`           = "PRSCSx_newMA_xUKB_score")
read_score <- function(stem) {
  f <- paste0(stem, c(".sscore", ".profile"))
  f <- f[file.exists(f)][1]
  if (is.na(f)) return(NULL)
  d <- fread(f); names(d) <- sub("^#", "", names(d))
  col <- intersect(c("SCORE1_SUM", "SCORESUM"), names(d))[1]
  data.table(IID = as.character(d$IID), prs = as.numeric(d[[col]]))
}
prs <- lapply(SCORES, read_score)
miss <- names(SCORES)[sapply(prs, is.null)]
if (length(miss)) cat("not yet downloaded (skipped):", paste(SCORES[miss], collapse = ", "), "\n")
prs <- prs[!sapply(prs, is.null)]
if (!length(prs)) stop("no score file in the working directory -- run 08_score_newma_xukb_rap.sh on the RAP and download the .sscore files")

# ---- occurrence sample (genotyped, with sex + PCs) ----
sf <- fread("pheno_allsf_nsf.txt")
setnames(sf, paste0("genetic_principal_components_array_", 1:10), PCS)
sf <- sf[, c("IID", "pheno", "age_at_recruitment", "sex", PCS), with = FALSE][, IID := as.character(IID)]

# ---- recurrence: as 09_four_model_tables.R ----
tl <- fread("transitions_long_ukb.csv")[, participant_id := as.character(participant_id)]
tl[, eau_high := as.integer(eau_risk == "high_risk")]
last_d <- tl[, .(last_date = max(as.Date(last_date), na.rm = TRUE)), by = participant_id]
eau_k  <- unique(tl[!is.na(eau_high), .(participant_id, event_num = from_event_num, eau_high)])
ev <- fread("event_dates_long_ukb.csv")[
  , `:=`(participant_id = as.character(participant_id), event_date = as.Date(event_date))]
ev <- ev[participant_id %in% last_d$participant_id][order(participant_id, event_num)]
ev[, next_date := shift(event_date, type = "lead"), by = participant_id]
ev <- merge(merge(ev, last_d, by = "participant_id"), eau_k, by = c("participant_id", "event_num"), all.x = TRUE)
setorder(ev, participant_id, event_num)
ev[, eau_high := nafill(eau_high, "locf"), by = participant_id]
ev[, `:=`(gap = as.numeric(fcoalesce(next_date, last_date) - event_date) / 365.25, event = as.integer(!is.na(next_date)))]
ev <- ev[is.finite(gap) & gap > 0 & !is.na(eau_high)]
iv_all <- ev[, .(IID = participant_id, gap, event, stratum = event_num, eau = eau_high)]
first  <- ev[event_num == 1, .(IID = participant_id, time = gap, status = event, eau = eau_high)]
age1 <- as.data.table(readRDS("age_at_first_stone_df.rds"))[
  , .(IID = as.character(participant_id), age_at_first_stone = as.numeric(age_at_first_stone))]

res <- list(); chk <- list()
for (sc in names(prs)) {
  p <- prs[[sc]]
  # sign / sanity check: occurrence OR per SD (external: UK Biobank is not in the meta) and first-recurrence HR per SD
  o <- merge(sf, p, by = "IID"); o[, z := (prs - mean(prs)) / sd(prs)]
  m_o <- glm(reformulate(c("z", "age_at_recruitment", "sex", PCS), "pheno"), binomial, data = o)
  per <- Reduce(function(a, b) merge(a, b, by = "IID"), list(first, age1, p, sf[, c("IID", "sex", PCS), with = FALSE]))
  per[, z := (prs - mean(prs)) / sd(prs)]
  m_r <- coxph(reformulate(c("z", "eau", "age_at_first_stone", "sex", PCS), "Surv(time, status)"), data = per)
  ci <- function(b, se) sprintf("%.3f (%.3f-%.3f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))
  chk[[sc]] <- data.frame(score = sc, n_occ = nrow(o), cases = sum(o$pheno),
                          OR_occurrence_per_SD = ci(coef(m_o)[["z"]], sqrt(vcov(m_o)["z", "z"])),
                          n_rec = nrow(per), recurrences = sum(per$status),
                          HR_first_recurrence_per_SD = ci(coef(m_r)[["z"]], sqrt(vcov(m_r)["z", "z"])))
  if (coef(m_o)[["z"]] < 0) warning(sc, ": occurrence OR per SD < 1 -- check the weights' effect-allele direction")
  # the low-risk analysis
  r <- rec_lowrisk_5y(data.frame(IID = per$IID, anc = "UKB", time = per$time, status = per$status, eau = per$eau, prs = per$prs),
                      iv_all[IID %in% per$IID], H = H, min_n = MIN_N)
  res[[sc]] <- cbind(panel = "UK Biobank (all genotyped stone formers)", score = sc, r)
}
chk <- bind_rows(chk); res <- bind_rows(res)
write.csv(chk, "ukb_newma_xukb_score_checks.csv", row.names = FALSE)
write.csv(res, "prs_splits_lowrisk5y_recurrence_ukb.csv", row.names = FALSE)
cat("\n==== score checks ====\n"); print(chk, row.names = FALSE)

# ---- headline: All of Us bottom-5% estimates, side by side ----
AOU <- data.frame(outcome = c("First recurrence", "First recurrence", "Any event", "Any event"),
                  eau = c("EAU any", "EAU low", "EAU any", "EAU low"),
                  aou_bottom5 = c("17.2 (13.9-20.4)", "14.5 (10.3-18.6)", "24.6 (19.8-29.1)", "16.7 (12.0-21.1)"))
.f <- function(e, l, h) ifelse(is.na(e), "NA (small cell)", sprintf("%.1f (%.1f-%.1f)", 100 * e, 100 * l, 100 * h))
hl <- res %>% filter(group %in% c("Below 5%", "Below 100%", "Q1 (bottom 20%)")) %>%
  mutate(risk = .f(risk5, risk5_lo, risk5_hi)) %>% select(score, outcome, eau, group, risk, below_20, below_20_ci) %>%
  tidyr::pivot_wider(names_from = group, values_from = c(risk, below_20, below_20_ci)) %>%
  left_join(AOU, by = c("outcome", "eau"))
# relative to everyone (Below 100%, EAU any) in the same cohort and outcome: the transportable comparison, because the
# two biobanks' recurrence definitions give different absolute 5-year risks
AOU_ALL <- c(`First recurrence` = 0.254, `Any event` = 0.342)
AOU_B5  <- c(`First recurrence|EAU any` = 0.172, `First recurrence|EAU low` = 0.145, `Any event|EAU any` = 0.246, `Any event|EAU low` = 0.167)
base <- res %>% filter(group == "Below 100%", eau == "EAU any") %>% select(score, outcome, all5 = risk5)
rel <- res %>% filter(group == "Below 5%") %>% left_join(base, by = c("score", "outcome")) %>%
  transmute(score, outcome, eau, ukb_ratio_bottom5_vs_all = round(risk5 / all5, 2),
            aou_ratio_bottom5_vs_all = round(AOU_B5[paste(outcome, eau, sep = "|")] / AOU_ALL[outcome], 2))
hl <- left_join(hl, rel, by = c("score", "outcome", "eau"))
write.csv(hl, "ukb_lowrisk_headline_vs_aou.csv", row.names = FALSE)
cat("\n==== 5-year risk, %: UK Biobank vs All of Us (bottom 5% of the PRS) ====\n")
print(as.data.frame(hl[, c("score", "outcome", "eau", "risk_Below 100%", "risk_Q1 (bottom 20%)", "risk_Below 5%",
                           "below_20_ci_Below 5%", "aou_bottom5")]), row.names = FALSE)
cat("\nbottom 5% relative to everyone (same cohort and outcome; point estimates):\n")
print(as.data.frame(hl[, c("score", "outcome", "eau", "ukb_ratio_bottom5_vs_all", "aou_ratio_bottom5_vs_all")]), row.names = FALSE)
cat("\nevery group under 20% (point estimate):\n")
print(res %>% filter(below_20) %>% transmute(score, outcome, eau, group, risk = .f(risk5, risk5_lo, risk5_hi), below_20_ci), row.names = FALSE)
cat("\nwrote", c("prs_splits_lowrisk5y_recurrence_ukb.csv", "ukb_lowrisk_headline_vs_aou.csv",
                 "ukb_newma_xukb_score_checks.csv"), sep = "\n  ")
