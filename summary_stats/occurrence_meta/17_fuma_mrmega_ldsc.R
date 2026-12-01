# =============================================================================
# 17_fuma_mrmega_ldsc.R -- FUMA input for the 13-cohort MR-MEGA on LDSC-corrected inputs (sensitivity S2)
# -----------------------------------------------------------------------------
# A FUMA job for the MR-MEGA sensitivity analysis, so its loci are FUMA genomic risk loci like the primary's.
# P = MR-MEGA association p from its chi-square and df (07_primary_ivw_ldsc.R stores it as P_mrmega in
# primary/new_meta_ivw_ldsc.txt.gz; p recomputed from chi-square because this MR-MEGA build returns NaN);
# BETA = the primary IVW effect of A1 (direction and size for FUMA's tables; MR-MEGA has no single pooled
# effect). Markers: tested by MR-MEGA (>= pc + 3 = 6 cohorts), finite p. No output genomic control
# (matches S2 in 09_sensitivity_occurrence.R; lambda is printed). FUMA form: input build GRCh38; N as printed.
# Outputs (DIR_META): fuma/new_meta_mrmega_ldsc_fuma_grch38.txt.gz (reference, with rsID and N)
#          fuma/new_meta_mrmega_ldsc_fuma_grch38_6col.txt.gz (the file to upload)
# Run from this folder: Rscript 17_fuma_mrmega_ldsc.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
setDTthreads(8)
lam_p <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
d <- fread("primary/new_meta_ivw_ldsc.txt.gz",
           select = c("MARKERNAME", "rsid", "CHR", "BP", "A1", "A2", "BETA", "SE", "N", "K", "P_mrmega"))[
  is.finite(P_mrmega) & P_mrmega > 0 & CHR %in% 1:22]
fuma <- d[, .(SNP = ifelse(is.na(rsid) | !grepl("^rs", rsid), paste0("chr", CHR, ":", BP), rsid), CHR, BP,
              A1, A2, P = P_mrmega, BETA, SE, N)][order(CHR, BP)]
fwrite(fuma, "fuma/new_meta_mrmega_ldsc_fuma_grch38.txt.gz", sep = "\t")
fwrite(fuma[, .(chromosome = CHR, base_pair_location = BP, effect_allele = A1, other_allele = A2, beta = BETA,
                p_value = pmax(P, 1e-300))], "fuma/new_meta_mrmega_ldsc_fuma_grch38_6col.txt.gz", sep = "\t")
cat(sprintf("13-cohort MR-MEGA (LDSC inputs): %s variants | lambda_GC %.3f | %s at p < 5e-8\n",
            format(nrow(fuma), big.mark = ","), lam_p(fuma$P), format(sum(fuma$P < 5e-8), big.mark = ",")))
cat(sprintf("by number of cohorts: %s\n", paste(capture.output(print(d[, .N, keyby = K])), collapse = " ")))
cat(sprintf("FUMA file: %.1f%% with an rsID -> fuma/new_meta_mrmega_ldsc_fuma_grch38_6col.txt.gz (%.0f MB)\n",
            100 * mean(grepl("^rs", fuma$SNP)), file.size("fuma/new_meta_mrmega_ldsc_fuma_grch38_6col.txt.gz") / 1e6))
cat(sprintf("N: median %s, max %s per variant\n", format(median(fuma$N), big.mark = ","), format(max(fuma$N), big.mark = ",")))
