# =============================================================================
# 09_sensitivity_occurrence.R -- occurrence GWAS meta-analysis: primary vs sensitivity analyses
# -----------------------------------------------------------------------------
# Primary: 13-cohort IVW, LDSC intercept per cohort + meta-level (07_primary_ivw_ldsc.R). Sensitivity analyses:
#   S1 IVW, lambda GC per cohort (05)
#   S2 MR-MEGA, LDSC-corrected inputs, no output GC (06)
#   S3 MR-MEGA, lambda GC on inputs and output (04)
#   S4 leave-AoU-out IVW, LDSC (08, GC = ldsc) -- also the AoU PRS weights
#   S5 leave-UKB-out IVW, LDSC (08, GC = ldsc) -- also the UKB PRS weights
# Per analysis: variants, lambda, genome-wide significant variants and loci (leads > 500 kb apart).
# Against the primary's loci: recovered (a p < 5e-8 variant within 500 kb of the primary lead), new
# loci (no primary lead within 500 kb), and, for the IVW analyses, whether the primary lead's effect
# has the same sign. Also: primary loci with I2 > 50% (the lambda-GC IVW file carries Q / I2).
# Outputs (DIR_META): sensitivity/occurrence_sensitivity_summary.csv, sensitivity/occurrence_primary_loci_by_analysis.csv
# Run from this folder: Rscript 09_sensitivity_occurrence.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
setDTthreads(8)
dir.create("sensitivity", showWarnings = FALSE)
lam <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
clump <- function(d, win = 5e5) {
  s <- d[P < 5e-8][order(P)]; keep <- logical(nrow(s))
  for (ch in unique(s$CHR)) {
    idx <- which(s$CHR == ch); taken <- numeric(0)
    for (j in idx) if (!length(taken) || all(abs(s$POS[j] - taken) > win)) { keep[j] <- TRUE; taken <- c(taken, s$POS[j]) }
  }
  s[keep]
}
near <- function(leads, sig, win = 5e5)          # TRUE where a sig variant lies within win of the lead
  vapply(seq_len(nrow(leads)), function(i) sig[CHR == leads$CHR[i] & abs(POS - leads$POS[i]) <= win, .N > 0], logical(1))
mrmega <- function(f) fread(f, select = c("MarkerName", "Chromosome", "Position", "chisq_association", "ndf_association"))[
  , .(SNP = MarkerName, CHR = Chromosome, POS = Position, P = pchisq(chisq_association, ndf_association, lower.tail = FALSE))][is.finite(P)]

A <- list(
  primary = fread("primary/new_meta_ivw_ldsc.txt.gz", select = c("MARKERNAME", "CHR", "BP", "BETA", "P"))[
    , .(SNP = MARKERNAME, CHR, POS = BP, BETA, P)],
  S1_ivw_lambda = fread("ivw/ivw_sensitivity.txt.gz", select = c("MARKERNAME", "CHROMOSOME", "POSITION", "BETA", "P", "K", "I2"))[
    K >= 2, .(SNP = MARKERNAME, CHR = CHROMOSOME, POS = POSITION, BETA, P, I2)],
  S2_mrmega_ldsc   = mrmega("ldsc_gc/mrmega_ldscgc.result"),
  S3_mrmega_lambda = mrmega("mrmega/mrmega_primary.result"),
  S4_leave_aou_out = fread("leaveout_ldsc/aou/all_ivw.txt.gz", select = c("SNP", "CHR", "POS", "BETA", "P")),
  S5_leave_ukb_out = fread("leaveout_ldsc/ukb/all_ivw.txt.gz", select = c("SNP", "CHR", "POS", "BETA", "P")))
LABEL <- c(primary = "IVW, LDSC intercept (primary)", S1_ivw_lambda = "IVW, lambda GC",
           S2_mrmega_ldsc = "MR-MEGA, LDSC intercept", S3_mrmega_lambda = "MR-MEGA, lambda GC in and out (earlier primary)",
           S4_leave_aou_out = "IVW, LDSC, leave AoU out", S5_leave_ukb_out = "IVW, LDSC, leave UKB out")
# cohort counts: 13 in all; leave-AoU-out drops the six AoU ancestries; leave-UKB-out drops UKB
COH <- c(primary = 13, S1_ivw_lambda = 13, S2_mrmega_ldsc = 13, S3_mrmega_lambda = 13, S4_leave_aou_out = 7, S5_leave_ukb_out = 12)

P0 <- clump(A$primary)
cat(sprintf("primary: %d loci\n", nrow(P0)))
by_locus <- P0[, .(SNP, CHR, POS, BETA, P_primary = P)]
summ <- rbindlist(lapply(names(A), function(n) {
  d <- A[[n]]; L <- clump(d); sig <- d[P < 5e-8]
  rec <- near(P0, sig); new <- !near(L, P0)
  by_locus[, (paste0("recovered_", n)) := rec]
  lead_p <- d[match(P0$SNP, SNP), P]
  by_locus[, (paste0("p_", n)) := lead_p]
  same <- if ("BETA" %in% names(d)) { b <- d[match(P0$SNP, SNP), BETA]; sum(sign(b) == sign(P0$BETA), na.rm = TRUE) } else NA_integer_
  tested <- sum(!is.na(lead_p))
  data.table(analysis = LABEL[[n]], cohorts = COH[[n]], variants = nrow(d), lambda_gc = round(lam(d$P), 3),
             gw_variants = nrow(sig), gw_loci = nrow(L),
             primary_loci_recovered = sprintf("%d / %d", sum(rec), nrow(P0)),
             new_loci_vs_primary = sum(new),
             primary_leads_tested = tested,
             primary_leads_same_direction = if (is.na(same)) NA_character_ else sprintf("%d / %d", same, tested))
}))
i2 <- A$S1_ivw_lambda[match(P0$SNP, SNP), I2]
by_locus[, I2_ivw := round(i2, 2)]
summ[1, note := sprintf("%d of %d primary leads have I2 > 50%% across cohorts", sum(i2 > 0.5, na.rm = TRUE), nrow(P0))]
print(summ)
fwrite(summ, "sensitivity/occurrence_sensitivity_summary.csv")
fwrite(by_locus[order(CHR, POS)], "sensitivity/occurrence_primary_loci_by_analysis.csv")
cat("wrote sensitivity/occurrence_sensitivity_summary.csv and occurrence_primary_loci_by_analysis.csv\n")
