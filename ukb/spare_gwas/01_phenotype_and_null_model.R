# UK Biobank recurrent-event (SPARE) GWAS, step 1 of 3: Andersen-Gill phenotype, covariates,
# genotype keep-list and the frailty null model, as in aou/notebooks/03_spare_gwas.ipynb so the two
# cohorts can be meta-analysed. Runs on the UKB Research Analysis Platform (RAP), JupyterLab (R kernel)
# or RStudio; participant-level data stay on the RAP.
# Inputs (working directory, else downloaded from PROJ_FOLDER; written by
#   recurrence_models/01_prognostic_accuracy_grid_search.Rmd):
#   event_dates_long_ukb.csv (participant_id, event_num, event_date: every stone episode, >= 6 months
#   apart) and transitions_long_ukb.csv (participant_id, ..., last_date). participant_id must be the
#   eid of the application that owns the RAP project. Covariates come from the project's .dataset
#   record (environment variable UKB_DATASET) via dx extract_dataset.
# Outputs (uploaded to spare_gwas_ukb/): ag_pheno_ukb.tsv, ukb_spare_eids.txt, obj_null_ukb_<anc>.rds,
#   null_model_summary_ukb.csv.  Run: Rscript 01_phenotype_and_null_model.R

suppressMessages({ library(data.table); library(survival); library(coxme) })
if (!requireNamespace("SPARE", quietly = TRUE)) {          # needs internet access from the RAP session
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("JasperHof/SPARE")
}
suppressMessages(library(SPARE))

# ---- settings ---------------------------------------------------------------
PROJ_FOLDER <- "spare_gwas_ukb"               # RAP project folder that stages the files of steps 1-3
WORK_DIR   <- getwd()                         # local outputs, uploaded with dx upload below
DATASET    <- Sys.getenv("UKB_DATASET")       # the project's .dataset record, e.g. "app<application id>_<date>.dataset"
ANCESTRIES <- c(eur = 1L)                     # field 22006 "Genetic ethnic grouping": 1 = Caucasian (white British)
UNRELATED_ONLY <- TRUE                        # field 22020 = 1 (used in genetic PCs: unrelated, QC-passed)
MIN_EVENTS <- 50L                             # same floor as AoU for a stable frailty fit
stopifnot(nzchar(DATASET))
# Read from the working directory when the file is there, else dx download it from PROJ_FOLDER.
.input <- function(f) {
  if (file.exists(f)) return(f)
  if (system2("dx", c("download", shQuote(paste0("/", PROJ_FOLDER, "/", f)), "-o", shQuote(f), "-f")) != 0)
    stop(f, " not found in /", PROJ_FOLDER, " -- upload it first")
  f
}

# ---- 1. covariates from the UKB dataset --------------------------------------
# 31 sex | 22001 genetic sex | 34/52 birth year/month | 22006 genetic ethnic grouping
# 22020 used in PCA | 22027 het/missingness outlier | 22009 PC1-5
# 40000 date of death | 191 date lost to follow-up  (for censoring)
fields <- c("participant.eid", "participant.p31", "participant.p22001", "participant.p34",
            "participant.p52", "participant.p22006", "participant.p22020", "participant.p22027",
            sprintf("participant.p22009_a%d", 1:5), "participant.p40000_i0", "participant.p191")
if (!file.exists("ukb_spare_covars_raw.csv")) {
  rc <- system2("dx", c("extract_dataset", DATASET, "--fields", paste(fields, collapse = ","),
                        "-o", "ukb_spare_covars_raw.csv"))
  if (rc != 0 || !file.exists("ukb_spare_covars_raw.csv")) stop("dx extract_dataset failed (exit ", rc, ")")
}
cv <- fread("ukb_spare_covars_raw.csv", colClasses = "character")
setnames(cv, sub("^participant\\.", "", names(cv)))
setnames(cv, c("eid", "p31", "p22001", "p34", "p52", "p22006", "p22020", "p22027", sprintf("p22009_a%d", 1:5),
               "p40000_i0", "p191"),
             c("eid", "sex_self", "sex", "birth_year", "birth_month", "ethnic_genetic", "in_pca", "het_outlier",
               paste0("PC", 1:5), "death_date", "lost_date"))
# dx extract_dataset can return codes ("1") or labels ("Male", "Caucasian", "January"); accept either.
.code <- function(x, labels) { y <- suppressWarnings(as.integer(x)); i <- is.na(y) & !is.na(x) & nzchar(x)
                               y[i] <- labels[x[i]]; y }
cv[, `:=`(eid = as.integer(eid),
          sex_self = .code(sex_self, c(Female = 0L, Male = 1L)),
          sex = .code(sex, c(Female = 0L, Male = 1L)),
          birth_year = as.integer(birth_year),
          birth_month = .code(birth_month, setNames(1:12, month.name)),
          ethnic_genetic = .code(ethnic_genetic, c(Caucasian = 1L)),
          in_pca = .code(in_pca, c(Yes = 1L)),
          het_outlier = .code(het_outlier, c(Yes = 1L)),
          death_date = as.IDate(death_date), lost_date = as.IDate(lost_date))]
for (k in paste0("PC", 1:5)) set(cv, j = k, value = as.numeric(cv[[k]]))
stopifnot(!anyNA(cv$eid), any(cv$sex %in% 0:1), any(cv$birth_month %in% 1:12))
n0 <- nrow(cv)
cv <- cv[!is.na(sex) & sex_self == sex]                       # genetic sex present and concordant
cv <- cv[!het_outlier %in% 1L]                               # not a heterozygosity/missingness outlier
if (UNRELATED_ONLY) cv <- cv[in_pca %in% 1L]
cv <- cv[complete.cases(cv[, paste0("PC", 1:5), with = FALSE])]
# birth date approximated as the 15th of the birth month (UKB releases year and month only)
cv[, birth_date := as.IDate(sprintf("%d-%02d-15", birth_year, birth_month))]
cat(sprintf("covariates: %s participants in the dataset -> %s after sex/QC/relatedness filters\n",
            format(n0, big.mark = ","), format(nrow(cv), big.mark = ",")))

# ---- 2. Andersen-Gill phenotype (same layout as the All of Us recurrence phenotype) ----
# Episode 1 is the time origin (t = 0); episodes 2+ are events (status = 1);
# each participant gets a trailing censored interval to last_date (status = 0).
ev <- fread(.input("event_dates_long_ukb.csv"))[, event_date := as.IDate(event_date)]
tr <- fread(.input("transitions_long_ukb.csv"))
setorder(ev, participant_id, event_date)
ev[, episode_num := seq_len(.N), by = participant_id]
# End of follow-up: the latest last_date across a participant's transitions, as
# the UKB recurrence pipeline does; the cohort census date for anyone without one.
ld <- tr[, .(last_date = max(as.IDate(last_date), na.rm = TRUE)), by = participant_id]
census <- max(ld$last_date[is.finite(ld$last_date)])
ev <- merge(ev, ld, by = "participant_id", all.x = TRUE)
ev[!is.finite(last_date), last_date := census]
# Censor at death or loss to follow-up when earlier (the recurrence pipeline's last_date does not).
# Never censor before a recorded episode: a date earlier than the last episode is a recording error,
# and the episode is kept.
ev <- merge(ev, cv[, .(participant_id = eid, death_date, lost_date)], by = "participant_id", all.x = TRUE)
ev[, `:=`(index_date = min(event_date), last_ev = max(event_date)), by = participant_id]
ev[, last_date_raw := last_date]
ev[, last_date := as.IDate(pmin(last_date, death_date, lost_date, na.rm = TRUE))]
ev[, last_date := as.IDate(pmax(last_date, last_ev))]
.cens <- unique(ev[, .(participant_id, moved = last_date < last_date_raw,
                       by_death = !is.na(death_date) & death_date < last_date_raw)])
cat(sprintf("censoring: %d participants' follow-up shortened (%d by death)\n", sum(.cens$moved), sum(.cens$by_death)))
stopifnot(all(ev$last_date >= ev$last_ev))                   # follow-up never ends before the last episode
ev[, t := as.numeric(event_date - index_date) / 365.25]
# (tstart, tstop] from each episode to the next, status = 1 at each recurrence
ag_events <- ev[order(participant_id, episode_num)][
  , .(tstart = head(t, -1), tstop = tail(t, -1), status = 1L), by = participant_id]
ag_tail <- ev[, .(tstart = max(t), tstop = as.numeric(last_date[1] - index_date[1]) / 365.25, status = 0L),
              by = participant_id]
ag <- rbind(ag_events, ag_tail)[tstop > tstart]
setorder(ag, participant_id, tstart)
fp <- ev[episode_num == 1L, .(participant_id, index_date)]

# ---- 3. join covariates, ancestry, age at first stone ------------------------------
pheno <- merge(ag, fp, by = "participant_id")
pheno <- merge(pheno, cv[, c("eid", "sex", "birth_date", "ethnic_genetic", paste0("PC", 1:5)), with = FALSE],
               by.x = "participant_id", by.y = "eid")
pheno[, age_at_first_stone := as.numeric(index_date - birth_date) / 365.25]
pheno[, subject := as.character(participant_id)]
pheno <- na.omit(pheno[, .(subject, tstart, tstop, status, age_at_first_stone, sex, ethnic_genetic,
                           PC1, PC2, PC3, PC4, PC5)])
stopifnot(all(pheno$tstop > pheno$tstart), all(pheno$status %in% 0:1),
          all(pheno$age_at_first_stone > 0 & pheno$age_at_first_stone < 120))
fwrite(pheno, "ag_pheno_ukb.tsv", sep = "\t")
cat(sprintf("AG phenotype: %s participants | %s recurrence events | %s interval rows\n",
            format(uniqueN(pheno$subject), big.mark = ","), format(sum(pheno$status), big.mark = ","),
            format(nrow(pheno), big.mark = ",")))

# genotype keep-list: one eid per line (step 2 matches it to the .psam's own ID format)
writeLines(unique(pheno$subject), "ukb_spare_eids.txt")

# ---- 4. frailty null model per ancestry (same model as AoU) -----------------------
null_summary <- rbindlist(lapply(names(ANCESTRIES), function(anc) {
  d <- pheno[ethnic_genetic == ANCESTRIES[[anc]]]
  nid <- uniqueN(d$subject); nev <- sum(d$status)
  if (nev < MIN_EVENTS) {
    cat(sprintf("  %s: %d subjects, %d events -- below MIN_EVENTS, skipped\n", anc, nid, nev))
    return(data.table(ancestry = anc, subjects = nid, events = nev, fitted = FALSE))
  }
  fit <- coxme(Surv(tstart, tstop, status) ~ age_at_first_stone + sex + PC1 + PC2 + PC3 + PC4 + PC5 + (1 | subject),
               data = as.data.frame(d), ties = "breslow")
  obj <- Null_model(fitme = fit, data = as.data.frame(d), IDs = unique(d$subject))
  saveRDS(obj, sprintf("obj_null_ukb_%s.rds", anc))
  cat(sprintf("  %s: %d subjects, %d events, frailty variance %.3f -> obj_null_ukb_%s.rds\n",
              anc, nid, nev, VarCorr(fit)$subject, anc))
  data.table(ancestry = anc, subjects = nid, events = nev, fitted = TRUE)
}))
fwrite(null_summary, "null_model_summary_ukb.csv")
print(null_summary)

# ---- 5. stage outputs in the project (they stay on the RAP) -------------------------
# DNAnexus allows duplicate file names in a folder, and /mnt/project would then
# point at an ambiguous copy: remove any previous version before uploading.
for (f in c("ag_pheno_ukb.tsv", "ukb_spare_eids.txt", "null_model_summary_ukb.csv",
            sprintf("obj_null_ukb_%s.rds", null_summary[fitted == TRUE, ancestry]))) {
  system2("dx", c("rm", "-a", shQuote(paste0("spare_gwas_ukb/", f))), stdout = FALSE, stderr = FALSE)
  rc <- system2("dx", c("upload", f, "--path", "spare_gwas_ukb/", "--parents", "--brief"))
  if (rc != 0) stop("dx upload failed for ", f)
}
cat("Step 1 done. Next: 02_genotypes_to_bed.sh\n")
