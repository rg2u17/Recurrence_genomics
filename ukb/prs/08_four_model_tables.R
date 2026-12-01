# UK Biobank side of the four-model comparison tables (KSD occurrence and recurrence), using the same functions
# and settings as the All of Us tables in 09_prs_case_control.ipynb (K = 5, B = 200, H = 5, one fold seed for
# every score). Scores: C+T 250 kb, p < 1e-4 from the UKB + BBJ + FinnGen meta-analysis (includes UK Biobank,
# so occurrence is in-sample) and from the All of Us KSD GWAS (external to UK Biobank).
# In : {MA_score_250.1e-4,AoU_score_250kb.1e-4}.profile, pheno_allsf_nsf.txt, the recurrence hand-offs
#      (transitions_long_ukb.csv, event_dates_long_ukb.csv, age_at_first_stone_df.rds) and four_model_tables.R
#      from aou/lib, all in the working directory
# Out: four_model_{occurrence,recurrence}{,_reclass,_calib,_dca}_ukb_dryrun.csv
# Run: Rscript 08_four_model_tables.R (in that working directory)
suppressMessages({ library(data.table); library(dplyr); library(survival); library(pROC) })
source("four_model_tables.R")
FM_K <- 5L; FM_B <- 200L; FM_H <- 5; FM_MIN <- 20L; FM_SEED <- 1L
PCS  <- paste0("PC", 1:10)

# ---- scores: C+T 250 kb, p < 1e-4; the MA series is sign-inverted (02_ct_evaluation.Rmd, MA_SIGN) ----
SCORES <- data.frame(
  key   = c("ma", "aou"),
  label = c("UKB + BBJ + FinnGen MA (C+T 250 kb, p < 1e-4)", "Old AoU KSD GWAS (C+T 250 kb, p < 1e-4)"),
  file  = c("MA_score_250.1e-4.profile", "AoU_score_250kb.1e-4.profile"),
  sign  = c(-1, 1), stringsAsFactors = FALSE)
prs <- Reduce(function(a, b) merge(a, b, by = "IID"), lapply(seq_len(nrow(SCORES)), function(i)
  fread(SCORES$file[i], select = c("IID", "SCORE"))[
    , setNames(list(as.character(IID), SCORES$sign[i] * SCORE), c("IID", paste0("prs_", SCORES$key[i])))]))
PRS_COLS <- paste0("prs_", SCORES$key)

# ---- occurrence: KSD vs no KSD (UKB has no ancestry column here: one panel) ----
sf <- fread("pheno_allsf_nsf.txt")
setnames(sf, paste0("genetic_principal_components_array_", 1:10), PCS)
occ <- merge(sf[, c("IID", "pheno", "age_at_recruitment", "sex", PCS), with = FALSE][, IID := as.character(IID)],
             prs, by = "IID")
stopifnot(all(occ$pheno %in% 0:1))
COV_OCC <- c("age_at_recruitment", "sex", PCS)

# ---- recurrence: intervals from every recorded event, EAU time-varying (as 02_ct_evaluation.Rmd) ----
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
ev[, eau_high := nafill(eau_high, "locf"), by = participant_id]          # carried past the last transition
ev[, `:=`(gap = as.numeric(fcoalesce(next_date, last_date) - event_date) / 365.25,
          event = as.integer(!is.na(next_date)))]
ev <- ev[is.finite(gap) & gap > 0 & !is.na(eau_high)]
iv <- ev[, .(IID = participant_id, gap, event, stratum = event_num, eau = eau_high)]

age1 <- as.data.table(readRDS("age_at_first_stone_df.rds"))[
  , .(IID = as.character(participant_id), age_at_first_stone = as.numeric(age_at_first_stone))]
first <- ev[event_num == 1, .(IID = participant_id, time = gap, status = event, eau = eau_high)]
per <- Reduce(function(a, b) merge(a, b, by = "IID"),
              list(first, age1, occ[, c("IID", "sex", PCS, PRS_COLS), with = FALSE]))
COV_RC <- c("age_at_first_stone", "sex", PCS)
iv <- iv[IID %in% per$IID]
cat(sprintf("occurrence: %s people (%s cases) | recurrence: %s stone formers, %s intervals, %s recurrences, EAU high risk at index %.0f%%\n",
            format(nrow(occ), big.mark = ","), format(sum(occ$pheno), big.mark = ","),
            format(nrow(per), big.mark = ","), format(nrow(iv), big.mark = ","),
            format(sum(iv$event), big.mark = ","), 100 * mean(per$eau)))

# ---- run every outcome x score (in parallel); one fold split shared by every score ----
jobs <- expand.grid(outcome = c("occurrence", "recurrence"), i = seq_len(nrow(SCORES)), stringsAsFactors = FALSE)
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(jobs)), mc.cores = min(nrow(jobs), 4L), FUN = function(j) {
  col <- PRS_COLS[jobs$i[j]]
  if (jobs$outcome[j] == "occurrence")
    occ_two_model(data.frame(Y = occ$pheno, anc = "UKB", occ[, COV_OCC, with = FALSE], prs = occ[[col]]),
                  COV_OCC, K = FM_K, B = FM_B, seed = FM_SEED, min_n = FM_MIN)
  else
    rec_four_model(data.frame(per[, c("IID", "time", "status", "eau", COV_RC), with = FALSE], prs = per[[col]], anc = "UKB"),
                   iv, COV_RC, H = FM_H, K = FM_K, B = FM_B, seed = FM_SEED, min_n = FM_MIN)
})
cat(sprintf("done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
for (oc in c("occurrence", "recurrence")) {
  ok <- which(jobs$outcome == oc)
  for (j in ok) { r <- res[[j]]
    if (inherits(r, "try-error") || is.character(r)) cat("ERROR", oc, SCORES$label[jobs$i[j]], ":", as.character(r), "\n")
    else if (is.null(r)) cat(oc, SCORES$label[jobs$i[j]], ": too few events\n") }
  for (part in c("models", "reclass", "calib", "dca")) {
    d <- do.call(rbind, lapply(ok, function(j) { r <- res[[j]]
      if (!is.list(r) || is.null(r[[part]])) NULL else
        cbind(outcome = oc, panel = "UKB (all)", score = SCORES$label[jobs$i[j]], r[[part]]) }))
    if (is.null(d)) next
    f <- sprintf("four_model_%s%s_ukb_dryrun.csv", oc, if (part == "models") "" else paste0("_", part))
    write.csv(d, f, row.names = FALSE); cat("wrote", basename(f), nrow(d), "rows\n")
  }
}
