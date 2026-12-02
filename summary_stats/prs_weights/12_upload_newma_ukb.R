# =============================================================================
# 12_upload_newma_ukb.R -- UK Biobank RAP upload files from the LDSC-corrected leave-UKB-out meta
# -----------------------------------------------------------------------------
# The UK Biobank counterpart of 10_upload_newma_aou.R. Writes, in DIR_PRS/upload_ukb_ldsc/:
#   newma_xukb_ldsc_eur_ldpred2.txt.gz   LDpred2-auto input: CHR POS A1 A2 BETA SE NEFF (GRCh38) from the EUR
#                                        leave-UKB-out IVW (All of Us EUR + FinnGen R12 + MVP EUR). NEFF = the EUR
#                                        cohorts' summed effective N (4 / (1/cases + 1/controls)) x N / max N in the
#                                        file, as in 10_upload_newma_aou.R.
#   prscsx_newma_xukb_ldsc_meta.txt      written by 08_prscsx_newma_weights.R (TARGET=ukb): CHR POS A1 A0 BETA
# Prints the md5 and size of both, for checking after the upload. Summary statistics only.
# Next: the UK Biobank LDpred2-auto fit on the RAP (ukb/prs/).
# Run from this folder: Rscript 12_upload_newma_ukb.R
# =============================================================================
source("config_local.R"); setwd(DIR_PRS)
suppressMessages(library(data.table))
CC <- list(aou_eur = c(21145, 279706),          # AoU EUR cases / controls of the occurrence GWAS
           finngen_r12 = c(12999, 486185), mvp_eur = c(33224, 401930), ukb_wgs_eur = c(11344, 468977))
src <- file.path(DIR_META, "leaveout_ldsc", "ukb"); out <- "upload_ukb_ldsc"
dir.create(out, showWarnings = FALSE)

coh <- readLines(file.path(src, "cohorts.txt"))
stopifnot(!"ukb_wgs_eur" %in% coh)                 # leave-UKB-out
eur <- intersect(coh, names(CC))
stopifnot(setequal(eur, c("aou_eur", "finngen_r12", "mvp_eur")))
neff <- sum(sapply(CC[eur], function(x) 4 / (1 / x[1] + 1 / x[2])))
e <- fread(file.path(src, "eur_ivw.txt.gz"), select = c("CHR", "POS", "EA", "NEA", "BETA", "SE", "N"))
e <- e[is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(N)]
ntot <- max(e$N)
e <- e[, .(CHR, POS, A1 = EA, A2 = NEA, BETA, SE, NEFF = round(neff * N / ntot))]
f_ldp <- file.path(out, "newma_xukb_ldsc_eur_ldpred2.txt.gz")
fwrite(e, f_ldp, sep = "\t")
cat(sprintf("EUR cohorts %s | cases %s, controls %s | effective N %s of %s | %s variants\n",
            paste(eur, collapse = "+"), format(sum(sapply(CC[eur], `[`, 1)), big.mark = ","),
            format(sum(sapply(CC[eur], `[`, 2)), big.mark = ","),
            format(round(neff), big.mark = ","), format(ntot, big.mark = ","), format(nrow(e), big.mark = ",")))

for (f in c(f_ldp, file.path(out, "prscsx_newma_xukb_ldsc_meta.txt"))) {
  stopifnot(file.exists(f))
  cat(sprintf("%s  %s  %s bytes\n", tools::md5sum(f), basename(f), format(file.size(f), big.mark = ",")))
}
