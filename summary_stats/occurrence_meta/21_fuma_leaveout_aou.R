# =============================================================================
# 21_fuma_leaveout_aou.R -- FUMA input for the leave-AoU-out MR-MEGA (20_mrmega_leaveout_aou.sh; sensitivity)
# -----------------------------------------------------------------------------
# P = MR-MEGA association p-value, recomputed from its chi-square and df (this MR-MEGA build returns NaN
# p-values above chi-square ~4.07); BETA = the leave-AoU-out lambda-GC IVW (leaveout/aou/all_ivw.txt.gz:
# GC on each input, BETA refers to EA, the first allele of the marker name) for direction and size in
# FUMA's tables. Markers: tested by MR-MEGA (>= pc + 3 cohorts) with a finite p. GRCh38: select GRCh38 as
# the input build in FUMA, and enter N on the form (median N is printed).
# Outputs (DIR_META): leaveout/aou/mrmega/mrmega_xaou_results.txt.gz, mrmega_xaou_fuma_grch38.txt.gz
#          (reference, with rsID and N) and mrmega_xaou_fuma_grch38_6col.txt.gz (the file to upload)
# Run from this folder: Rscript 21_fuma_leaveout_aou.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
setDTthreads(8)
OUT <- "leaveout/aou/mrmega"
lam_p <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)

mm <- fread(file.path(OUT, "mrmega_xaou.result"),
            select = c("MarkerName", "Ncohort", "chisq_association", "ndf_association", "chisq_ancestry_het",
                       "ndf_ancestry_het", "chisq_residual_het", "ndf_residual_het"))
mm <- mm[, .(SNP = MarkerName, n_cohorts = as.integer(Ncohort),
             P_mrmega  = pchisq(chisq_association, ndf_association, lower.tail = FALSE),
             P_anc_het = pchisq(chisq_ancestry_het, ndf_ancestry_het, lower.tail = FALSE),
             P_res_het = pchisq(chisq_residual_het, ndf_residual_het, lower.tail = FALSE))]
ivw <- fread("leaveout/aou/all_ivw.txt.gz")      # SNP rsid CHR POS EA NEA BETA SE P N K
res <- merge(mm[is.finite(P_mrmega)], ivw[, .(SNP, rsid, CHR, POS, EA, NEA, BETA, SE, P_ivw = P, N, K)], by = "SNP")
stopifnot(nrow(res) > 0, all(res$n_cohorts == res$K))
fwrite(res[order(CHR, POS)], file.path(OUT, "mrmega_xaou_results.txt.gz"), sep = "\t")

fuma <- res[, .(SNP = ifelse(is.na(rsid), paste0("chr", CHR, ":", POS), rsid), CHR, BP = POS,
                A1 = EA, A2 = NEA, P = P_mrmega, BETA, SE, N)][order(CHR, BP)]
fwrite(fuma, file.path(OUT, "mrmega_xaou_fuma_grch38.txt.gz"), sep = "\t")
# FUMA with input build GRCh38 needs exactly these 6 columns in this order
fwrite(fuma[, .(chromosome = CHR, base_pair_location = BP, effect_allele = A1, other_allele = A2, beta = BETA,
                p_value = pmax(P, 1e-300))], file.path(OUT, "mrmega_xaou_fuma_grch38_6col.txt.gz"), sep = "\t")

cat(sprintf("MR-MEGA (leave-AoU-out): %s markers tested | lambda_GC %.3f | %s at p < 5e-8\n",
            format(nrow(res), big.mark = ","), lam_p(res$P_mrmega), format(sum(res$P_mrmega < 5e-8), big.mark = ",")))
cat(sprintf("markers by number of cohorts: %s\n", paste(capture.output(print(res[, .N, keyby = n_cohorts])), collapse = " ")))
cat(sprintf("FUMA file: %s variants (%.1f%% with an rsID) -> %s\n", format(nrow(fuma), big.mark = ","),
            100 * mean(grepl("^rs", fuma$SNP)), file.path(OUT, "mrmega_xaou_fuma_grch38_6col.txt.gz")))
cat(sprintf("N for the FUMA form: median %s (max %s)\n", format(median(res$N), big.mark = ","), format(max(res$N), big.mark = ",")))
