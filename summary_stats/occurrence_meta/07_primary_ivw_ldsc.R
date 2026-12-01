# =============================================================================
# 07_primary_ivw_ldsc.R -- the PRIMARY occurrence GWAS: 13-cohort IVW with LDSC-intercept correction
# -----------------------------------------------------------------------------
# Correction: each cohort's SE x sqrt(LDSC intercept) (03_ldsc_intercepts.R, applied in 06_meta_ldsc_gc.R),
# then the meta-analysis's own intercept (EUR HapMap3 LD scores; most of the sample is EUR, so this is
# approximate) applied once more if > 1. MR-MEGA (LDSC-corrected inputs, no output GC) supplies the
# ancestry-heterogeneity p-values.
# Inputs (DIR_META): ldsc_gc/ivw_ldscgc.txt.gz, ldsc_gc/mrmega_ldscgc.result, ivw/ivw_sensitivity.txt.gz
#          (N per marker: same markers and cohorts), harmonised/rsid_map.txt.gz, ldsc/ld_eur.tsv.gz
# Outputs: primary/new_meta_ivw_ldsc.txt.gz (full), fuma/new_meta_ivw_ldsc_fuma_grch38.txt.gz and
#          _6col (FUMA SNP2GENE input, GRCh38), primary/primary_summary.csv, primary/loci_primary.csv
# Markers: in >= 2 cohorts (K >= 2).
# Run from this folder: Rscript 07_primary_ivw_ldsc.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages({ library(data.table); library(bigsnpr) })
setDTthreads(8)
dir.create("primary", showWarnings = FALSE); dir.create("fuma", showWarnings = FALSE)

iv <- fread("ldsc_gc/ivw_ldscgc.txt.gz")[K >= 2]
iv <- iv[is.finite(CHROMOSOME) & is.finite(POSITION)]   # a few MVP markers carry no position
iv <- merge(iv, fread("ivw/ivw_sensitivity.txt.gz", select = c("MARKERNAME", "N")), by = "MARKERNAME", all.x = TRUE)
rs <- fread("harmonised/rsid_map.txt.gz")
iv <- merge(iv, rs, by = "MARKERNAME", all.x = TRUE)
iv[, c("A1", "A2") := tstrsplit(MARKERNAME, ":", fixed = TRUE)[3:4]]   # BETA refers to A1

# ---- meta-level LDSC intercept ------------------------------------------------------------------
ld <- fread("ldsc/ld_eur.tsv.gz", select = c("SNP", "L2"))
d <- merge(iv[!is.na(rsid) & !(CHROMOSOME == 6 & POSITION > 25e6 & POSITION < 34e6), .(rsid, chi2 = (BETA / SE)^2)],
           ld, by.x = "rsid", by.y = "SNP")[!duplicated(rsid)][chi2 < 80]
set.seed(1)
f <- snp_ldsc(d$L2, nrow(ld), d$chi2, sample_size = 1, blocks = 200)
mint <- f[["int"]]
cat(sprintf("meta-level LDSC intercept (EUR LD): %.3f (SE %.3f), mean chi2 %.3f, ratio %.2f\n",
            mint, f[["int_se"]], mean(d$chi2), (mint - 1) / (mean(d$chi2) - 1)))
if (mint > 1) iv[, SE := SE * sqrt(mint)]
iv[, P := 2 * pnorm(-abs(BETA / SE))]

# ---- MR-MEGA heterogeneity (LDSC-corrected inputs, no output GC) ---------------------------------
mm <- fread("ldsc_gc/mrmega_ldscgc.result",
            select = c("MarkerName", "Ncohort", "chisq_association", "ndf_association", "chisq_ancestry_het",
                       "ndf_ancestry_het", "chisq_residual_het", "ndf_residual_het"))
mm <- mm[, .(MARKERNAME = MarkerName,
             P_mrmega  = pchisq(chisq_association, ndf_association, lower.tail = FALSE),
             P_anc_het = pchisq(chisq_ancestry_het, ndf_ancestry_het, lower.tail = FALSE),
             P_res_het = pchisq(chisq_residual_het, ndf_residual_het, lower.tail = FALSE))]
iv <- merge(iv, mm, by = "MARKERNAME", all.x = TRUE)
iv <- iv[order(CHROMOSOME, POSITION)]
fwrite(iv[, .(MARKERNAME, rsid, CHR = CHROMOSOME, BP = POSITION, A1, A2, BETA, SE, P, N, K,
              P_mrmega, P_anc_het, P_res_het)], "primary/new_meta_ivw_ldsc.txt.gz", sep = "\t")

# ---- loci (lead variants > 500 kb apart) ----------------------------------------------------------
s <- iv[P < 5e-8][order(P)]; keep <- logical(nrow(s))
for (ch in unique(s$CHROMOSOME)) {
  idx <- which(s$CHROMOSOME == ch); taken <- numeric(0)
  for (j in idx) if (!length(taken) || all(abs(s$POSITION[j] - taken) > 5e5)) { keep[j] <- TRUE; taken <- c(taken, s$POSITION[j]) }
}
loci <- s[keep, .(MARKERNAME, rsid, CHR = CHROMOSOME, BP = POSITION, A1, A2, BETA, SE, P, K, P_anc_het)]
fwrite(loci, "primary/loci_primary.csv")

# ---- FUMA (GRCh38) --------------------------------------------------------------------------------
fuma <- iv[, .(SNP = ifelse(is.na(rsid), paste0("chr", CHROMOSOME, ":", POSITION), rsid), CHR = CHROMOSOME,
               BP = POSITION, A1, A2, P, BETA, SE, N)]
fwrite(fuma, "fuma/new_meta_ivw_ldsc_fuma_grch38.txt.gz", sep = "\t")
fwrite(fuma[, .(chromosome = CHR, base_pair_location = BP, effect_allele = A1, other_allele = A2, beta = BETA,
                p_value = pmax(P, 1e-300))], "fuma/new_meta_ivw_ldsc_fuma_grch38_6col.txt.gz", sep = "\t")

lam <- median(qchisq(iv$P, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
summ <- data.table(analysis = "IVW, per-cohort + meta-level LDSC intercept (primary)", variants = nrow(iv),
                   meta_intercept = mint, meta_intercept_se = f[["int_se"]], lambda_gc = lam,
                   gw_variants = sum(iv$P < 5e-8), gw_loci_500kb = nrow(loci),
                   loci_lead_untested_by_mrmega = sum(is.na(loci$P_anc_het)),
                   loci_anc_het_p_lt_0.05_over_loci = sum(loci$P_anc_het < 0.05 / nrow(loci), na.rm = TRUE))
fwrite(summ, "primary/primary_summary.csv"); print(t(summ))
