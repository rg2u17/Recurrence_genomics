# =============================================================================
# 10_upload_newma_aou.R -- AoU upload files from the LDSC-corrected leave-AoU-out meta (DIR_META/leaveout_ldsc/aou)
# -----------------------------------------------------------------------------
#   newma_xaou_ldsc_ivw_38.txt.gz         C+T source (aou/notebooks/05_prs_ct_build): all-ancestry leave-out IVW
#   newma_xaou_ldsc_eur_ldpred2.txt.gz    LDpred2-auto input (aou/notebooks/08_ldpred2_weights): CHR POS A1 A2
#                                         BETA SE NEFF from the EUR leave-out IVW. NEFF = the EUR cohorts' summed
#                                         effective N (4 / (1/cases + 1/controls)) x N / max N in the file.
# Both are split into 90 MiB parts (upload_aou_ldsc/parts/) for the workbench upload.
# Needs the lambda-GC leave-out metas too (08_leaveout_metas.R, GC = lambda): the cohort lists must match.
# Output (DIR_PRS): upload_aou_ldsc/
# Run from this folder: Rscript 10_upload_newma_aou.R
# =============================================================================
source("config_local.R"); setwd(DIR_PRS)
suppressMessages(library(data.table))
CC <- list(finngen_r12 = c(12999, 486185), ukb_wgs_eur = c(11344, 468977), mvp_eur = c(33224, 401930))
src <- file.path(DIR_META, "leaveout_ldsc", "aou"); out <- "upload_aou_ldsc"
dir.create(file.path(out, "parts"), recursive = TRUE, showWarnings = FALSE)
stopifnot(identical(sort(readLines(file.path(src, "cohorts.txt"))),
                    sort(readLines(file.path(DIR_META, "leaveout", "aou", "cohorts.txt")))))

file.copy(file.path(src, "all_ivw.txt.gz"), file.path(out, "newma_xaou_ldsc_ivw_38.txt.gz"), overwrite = TRUE)

coh <- readLines(file.path(src, "cohorts.txt"))
eur <- intersect(coh, names(CC))
neff <- sum(sapply(CC[eur], function(x) 4 / (1 / x[1] + 1 / x[2])))
e <- fread(file.path(src, "eur_ivw.txt.gz"), select = c("CHR", "POS", "EA", "NEA", "BETA", "SE", "N"))
ntot <- max(e$N)                     # scaled by the largest N in the file
e <- e[, .(CHR, POS, A1 = EA, A2 = NEA, BETA, SE, NEFF = round(neff * N / ntot))]
fwrite(e, file.path(out, "newma_xaou_ldsc_eur_ldpred2.txt.gz"), sep = "\t")
cat(sprintf("EUR cohorts %s | effective N %s of %s | %s variants\n", paste(eur, collapse = "+"),
            format(round(neff), big.mark = ","), format(ntot, big.mark = ","), format(nrow(e), big.mark = ",")))

for (f in c("newma_xaou_ldsc_ivw_38.txt.gz", "newma_xaou_ldsc_eur_ldpred2.txt.gz"))
  system(sprintf("cd '%s' && split -b 90m '%s' 'parts/%s.part_'", out, f, f))
print(file.info(list.files(out, recursive = TRUE, full.names = TRUE))[, "size", drop = FALSE])
