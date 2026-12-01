# =============================================================================
# 05_ivw_lambda_gc.R -- sensitivity analysis S1: IVW meta with lambda genomic control, plus the FUMA
# input and summary for the lambda-GC MR-MEGA (04_mrmega_lambda_gc.sh)
# -----------------------------------------------------------------------------
# IVW: fixed-effect inverse-variance (= METAL SCHEME STDERR, GENOMICCONTROL ON), with Cochran's Q / I^2
# across the cohorts carrying each variant.
# FUMA file, GRCh38: rsID (FinnGen R12), CHR, BP (GRCh38), A1/A2, P = MR-MEGA association p-value,
# BETA/SE = IVW (direction and size for FUMA's tables; MR-MEGA has no single per-variant effect),
# N = summed N. Markers: in >= 2 cohorts (MR-MEGA's own minimum for a test) and a finite p.
# Outputs (DIR_META): ivw/ivw_sensitivity.txt.gz; fuma/new_meta_mrmega_fuma_grch38.txt.gz (+ _6col);
#          meta_summary.csv (lambda, numbers of genome-wide significant variants)
# Run from this folder: Rscript 05_ivw_lambda_gc.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
setDTthreads(8)
dir.create("ivw", showWarnings = FALSE); dir.create("fuma", showWarnings = FALSE)
lam <- function(b, s) median((b / s)^2, na.rm = TRUE) / qchisq(0.5, 1)
lam_p <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)

# ---- IVW, lambda GC (sensitivity S1) ----------------------------------------------------------------
files <- setdiff(list.files("harmonised", pattern = "\\.txt\\.gz$", full.names = TRUE), "harmonised/rsid_map.txt.gz")
long <- rbindlist(lapply(files, function(f) {
  d <- fread(f); l <- lam(d$BETA, d$SE)
  if (l > 1) d[, SE := SE * sqrt(l)]                               # GC on each input
  cat(sprintf("%-14s lambda %.3f\n", sub("\\.txt\\.gz$", "", basename(f)), l))
  # align every cohort to the alphabetically first allele of the marker name
  d[, A := tstrsplit(MARKERNAME, ":", fixed = TRUE)[[3]]]
  d[, .(MARKERNAME, CHROMOSOME, POSITION, b = ifelse(EA == A, BETA, -BETA), w = 1 / SE^2, N,
        cohort = sub("\\.txt\\.gz$", "", basename(f)))]
}))
ivw <- long[, {
  B <- sum(b * w) / sum(w); Q <- sum(w * (b - B)^2); k <- .N
  .(CHROMOSOME = CHROMOSOME[1], POSITION = POSITION[1], BETA = B, SE = sqrt(1 / sum(w)), N = sum(N), K = k,
    Q = Q, I2 = if (k > 1) pmax(0, (Q - (k - 1)) / Q) else NA_real_)
}, by = MARKERNAME]
ivw[, P := 2 * pnorm(-abs(BETA / SE))][, Q_P := pchisq(Q, pmax(K - 1, 1), lower.tail = FALSE)]
ivw[, c("A1", "A2") := tstrsplit(MARKERNAME, ":", fixed = TRUE)[3:4]]   # BETA refers to A1
fwrite(ivw, "ivw/ivw_sensitivity.txt.gz", sep = "\t")
rm(long); invisible(gc())

# ---- MR-MEGA, lambda GC (sensitivity S3) ---------------------------------------------
# p recomputed from chi-square and df: the macOS build of MR-MEGA v0.2 returns NaN for P-value_*
# above chi-square ~4.07, while its chisq_* / ndf_* are correct.
mm <- fread("mrmega/mrmega_primary.result",
            select = c("MarkerName", "Ncohort", "chisq_association", "ndf_association", "chisq_ancestry_het",
                       "ndf_ancestry_het", "chisq_residual_het", "ndf_residual_het"))
mm <- mm[, .(MARKERNAME = MarkerName, n_cohorts = as.integer(Ncohort),
             P_mrmega  = pchisq(chisq_association, ndf_association, lower.tail = FALSE),
             P_anc_het = pchisq(chisq_ancestry_het, ndf_ancestry_het, lower.tail = FALSE),
             P_res_het = pchisq(chisq_residual_het, ndf_residual_het, lower.tail = FALSE))]
res <- merge(mm, ivw[, .(MARKERNAME, CHROMOSOME, POSITION, A1, A2, BETA, SE, P_ivw = P, N, K, I2)], by = "MARKERNAME")
res <- res[is.finite(P_mrmega) & K >= 2]

# ---- rsID for FUMA; positions stay GRCh38 ---------------------------------------------
rs <- fread("harmonised/rsid_map.txt.gz")
res <- merge(res, rs, by = "MARKERNAME", all.x = TRUE)
fuma <- res[, .(SNP = ifelse(is.na(rsid), paste0("chr", CHROMOSOME, ":", POSITION), rsid), CHR = CHROMOSOME,
                BP = POSITION, A1, A2, P = P_mrmega, BETA, SE, N)][order(CHR, BP)]
fwrite(fuma, "fuma/new_meta_mrmega_fuma_grch38.txt.gz", sep = "\t")
# FUMA with input build GRCh38 needs exactly these 6 columns in this order (no rsID, no N column;
# enter N on the submission form). This is the file to upload; the one above is for reference.
fwrite(fuma[, .(chromosome = CHR, base_pair_location = BP, effect_allele = A1, other_allele = A2, beta = BETA,
                p_value = pmax(P, 1e-300))], "fuma/new_meta_mrmega_fuma_grch38_6col.txt.gz", sep = "\t")

s <- data.table(
  analysis = c("MR-MEGA (primary)", "IVW (sensitivity)"),
  variants = c(nrow(res), nrow(ivw[K >= 2])),
  lambda_gc = c(lam_p(res$P_mrmega), lam(ivw[K >= 2]$BETA, ivw[K >= 2]$SE)),
  genome_wide_5e8 = c(sum(res$P_mrmega < 5e-8), sum(ivw[K >= 2]$P < 5e-8)))
fwrite(s, "meta_summary.csv"); print(s)
cat(sprintf("FUMA file (GRCh38): %s variants (%.1f%% with an rsID) -> fuma/new_meta_mrmega_fuma_grch38.txt.gz\n",
            format(nrow(fuma), big.mark = ","), 100 * mean(grepl("^rs", fuma$SNP))))
