# =============================================================================
# 03_ldsc_intercepts.R -- LDSC intercept for every harmonised cohort
# -----------------------------------------------------------------------------
# Lambda GC divides each cohort's chi-square by its median inflation, which for a large polygenic
# GWAS is mostly true signal (Bulik-Sullivan 2015); the LDSC intercept estimates the confounding part only.
# LD scores: ldsc/ld_<anc>.tsv.gz from 02_ld_scores_1kg.py (1000G, HapMap3, matched by rsID through
# harmonised/rsid_map.txt.gz). Cohort -> reference: AFR -> afr; AMR / MVP HIS -> amr; EAS / BBJ / CKB -> eas;
# EUR / FinnGen / UKB / MVP EUR -> eur. AoU SAS and MID have no 1000G panel here, so they use the EUR scores.
# Fit: bigsnpr::snp_ldsc (block jackknife, 200 blocks), MHC (chr6 25-34 Mb, GRCh38) removed,
# chi-square > max(80, 0.001 N) removed as in ldsc --chisq-max default.
# Output: DIR_META/ldsc/intercepts.csv (cohort, ref, n_snps, lambda, intercept, se, h2_obs, ratio)
# Run from this folder: Rscript 03_ldsc_intercepts.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages({ library(data.table); library(bigsnpr) })
setDTthreads(8)
REF_OF <- c(aou_afr = "afr", aou_amr = "amr", aou_eas = "eas", aou_eur = "eur", aou_mid = "eur",
            aou_sas = "eur", bbj_eas = "eas", ckb_eas = "eas", finngen_r12 = "eur", mvp_afr = "afr", mvp_eur = "eur",
            mvp_his = "amr", ukb_wgs_eur = "eur")
rs <- fread("harmonised/rsid_map.txt.gz")
ld <- lapply(setNames(nm = unique(REF_OF)), function(a) fread(sprintf("ldsc/ld_%s.tsv.gz", a), select = c("SNP", "L2")))
lam <- function(z2) median(z2, na.rm = TRUE) / qchisq(0.5, 1)

res <- rbindlist(lapply(names(REF_OF), function(co) {
  d <- fread(sprintf("harmonised/%s.txt.gz", co), select = c("MARKERNAME", "N", "BETA", "SE", "CHROMOSOME", "POSITION"))
  d[, chi2 := (BETA / SE)^2]
  l_all <- lam(d$chi2)
  d <- d[!(CHROMOSOME == 6 & POSITION > 25e6 & POSITION < 34e6)]
  d <- merge(d, rs, by = "MARKERNAME")
  d <- merge(d, ld[[REF_OF[[co]]]], by.x = "rsid", by.y = "SNP")
  d <- d[!duplicated(rsid)]
  d <- d[chi2 < max(80, 0.001 * max(N))]
  set.seed(1)
  f <- snp_ldsc(ld_score = d$L2, ld_size = nrow(ld[[REF_OF[[co]]]]), chi2 = d$chi2,
                sample_size = d$N, blocks = 200)
  mchi <- mean(d$chi2)
  out <- data.table(cohort = co, ref = REF_OF[[co]], n_snps = nrow(d), lambda = l_all,
                    mean_chi2 = mchi, intercept = f[["int"]], intercept_se = f[["int_se"]],
                    h2_obs = f[["h2"]], h2_se = f[["h2_se"]],
                    ratio = if (mchi > 1) (f[["int"]] - 1) / (mchi - 1) else NA_real_)
  print(out[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 4) else x)])
  out
}))
fwrite(res, "ldsc/intercepts.csv")
cat("\nwrote ldsc/intercepts.csv\n")
