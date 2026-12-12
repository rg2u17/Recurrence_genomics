# Case/control and recurrence counts for every All of Us GWAS, rebuilt from the inputs the analyses used.
# Run in an R cell on the workbench from the directory where 04_ksd_gwas and 03_spare_gwas ran; inputs not
# found there are fetched from the workspace bucket's data/ folder.
#   source("~/gwas_sample_sizes_aou.R")
# Inputs: ksd_pheno.txt, covar_ksd_<anc>.txt and chr22_<anc>.KSD.glm.logistic.hybrid (04_ksd_gwas);
# anc_null_summary.csv and ag_pheno_regwas.tsv (03_spare_gwas Step 2; the .tsv is only in 03's folder).
# Output: gwas_sample_sizes_aou.csv (aggregate counts; counts from 1 to 20 are written as "<=20"), downloaded
# to DIR_AOU_RES for summary_stats/recurrence_gwas.
# Each block is checked against the analysed sample: plink2 OBS_CT for KSD, the null-model summary for SPARE.

suppressMessages(library(data.table))

BUCKET <- system("wb resource resolve --id=bucket", intern = TRUE)
fetch <- function(f, remote = file.path(BUCKET, "data", f)) {
  if (!file.exists(f)) system(sprintf("wb gsutil cp %s .", shQuote(remote)))
  if (!file.exists(f)) stop("not found locally or in the bucket: ", f)
  f
}
strip_hash <- function(d) { setnames(d, sub("^#", "", names(d))); d }

# ---- KSD vs no KSD (occurrence), plink2 --glm ----
# Everyone with a phenotype and complete covariates is analysed; ancestry is membership of covar_ksd_<anc>.txt.
# Covariates: current age, sex and PC1-10 in every ancestry.
ANC  <- c("afr", "amr", "eas", "eur", "mid", "sas")
COVS <- function(a) c("current_age", "sex", paste0("PC", 1:10))

ph <- strip_hash(fread(fetch("ksd_pheno.txt")))           # FID IID KSD, 1 = control, 2 = case
ksd <- rbindlist(lapply(ANC, function(a) {
  cv <- strip_hash(fread(fetch(sprintf("covar_ksd_%s.txt", a))))
  cv <- cv[complete.cases(cv[, COVS(a), with = FALSE])]
  m  <- merge(ph[KSD %in% c(1, 2), .(IID, KSD)], unique(cv[, .(IID)]), by = "IID")
  # analysed sample size: OBS_CT at a fully genotyped variant
  r <- sprintf("chr22_%s.KSD.glm.logistic.hybrid", a)
  if (!file.exists(r))
    system(sprintf("wb gsutil cp %s .", shQuote(file.path(BUCKET, "data", "ksd_gwas", a, r))))
  obs <- if (file.exists(r)) max(fread(r, select = "OBS_CT")$OBS_CT) else NA_integer_
  data.table(comparator = "occurrence", biobank = "AoU", ancestry = toupper(a),
             cases = sum(m$KSD == 2), controls = sum(m$KSD == 1), analysed_n = obs)
}))
ksd[, check := fifelse(is.na(analysed_n), "plink2 output not found",
                fifelse(cases + controls == analysed_n, "matches plink2 OBS_CT", "MISMATCH"))]

# ---- Recurrent events (SPARE) ----
# Stone formers followed from their first stone; an event is a recurrence. Counted from the phenotype the
# null models were fitted to (ag_pheno_regwas.tsv, after na.omit) and checked against anc_null_summary.csv.
ns <- fread(fetch("anc_null_summary.csv"))
ag <- fread(fetch("ag_pheno_regwas.tsv"))
per <- ag[, .(recurred = any(status == 1), events = sum(status == 1)),
          by = .(genotypeid, ancestry_pred)]
sp <- per[, .(participants = .N, with_recurrence = sum(recurred),
              recurrence_events = sum(events)), by = .(ancestry = ancestry_pred)]
sp <- merge(sp, ns[, .(ancestry, null_subjects = subjects, null_events = events, fitted)],
            by = "ancestry", all = TRUE)
sp[, check := fifelse(participants == null_subjects & recurrence_events == null_events,
                      "matches null model", "MISMATCH")]
sp <- sp[, .(comparator = "recurrence", biobank = "AoU", ancestry = toupper(ancestry),
             participants, with_recurrence, without_recurrence = participants - with_recurrence,
             recurrence_events, fitted, check)]

# ---- write, with small cells suppressed ----
out <- rbindlist(list(ksd, sp), fill = TRUE)
cnt <- c("cases", "controls", "analysed_n", "participants", "with_recurrence",
         "without_recurrence", "recurrence_events")
for (k in cnt) set(out, j = k, value = fifelse(is.na(out[[k]]), NA_character_,
                       fifelse(out[[k]] >= 1 & out[[k]] <= 20, "<=20", as.character(out[[k]]))))
fwrite(out, "gwas_sample_sizes_aou.csv")
print(out)
if (any(out$check == "MISMATCH", na.rm = TRUE))
  warning("at least one row does not match what the analysis used -- see `check`")
cat("\nwrote gwas_sample_sizes_aou.csv (aggregate counts only; 1-20 suppressed)\n")
