# =============================================================================
# 11_upload_newma_aou_anc.R -- per-ancestry LDpred2-auto inputs from the LDSC-corrected leave-AoU-out meta
# -----------------------------------------------------------------------------
# The EAS, AFR and AMR counterparts of 10_upload_newma_aou.R's EUR file, in the same format: CHR POS A1 A2 BETA
# SE NEFF (GRCh38, A1 = effect allele) from DIR_META/leaveout_ldsc/aou/<anc>_ivw.txt.gz. NEFF = that ancestry's
# cohorts' summed effective N (4 / (1/cases + 1/controls)) x N / max N in the file. Each is fitted in
# aou/notebooks/08_ldpred2_weights Part E with 1000 Genomes LD of the same super-population.
#   EAS = BBJ + CKB   AFR = MVP AFR   AMR = MVP Hispanic
# Files are split into 90 MiB parts (upload_aou_ldsc_anc/parts/) for the workbench upload.
# Output (DIR_PRS): upload_aou_ldsc_anc/newma_xaou_ldsc_{eas,afr,amr}_ldpred2.txt.gz, inputs_info.tsv
#         (-> data/sumstats_newma/ on the workbench)
# Run from this folder: Rscript 11_upload_newma_aou_anc.R
# =============================================================================
source("config_local.R"); setwd(DIR_PRS)
suppressMessages(library(data.table))
CC <- list(bbj_eas = c(11699, 167027), ckb_eas = c(2047, 74398), mvp_afr = c(4988, 113725), mvp_his = c(3639, 54379))
ANC <- c(bbj_eas = "eas", ckb_eas = "eas", mvp_afr = "afr", mvp_his = "amr")
src <- file.path(DIR_META, "leaveout_ldsc", "aou"); out <- "upload_aou_ldsc_anc"
dir.create(file.path(out, "parts"), recursive = TRUE, showWarnings = FALSE)
coh <- readLines(file.path(src, "cohorts.txt"))
stopifnot(!any(grepl("^aou", coh)))                    # leave-AoU-out
info <- list()
for (an in c("eas", "afr", "amr")) {
  ks <- intersect(coh, names(ANC)[ANC == an])
  neff <- sum(sapply(CC[ks], function(x) 4 / (1 / x[1] + 1 / x[2])))
  e <- fread(file.path(src, sprintf("%s_ivw.txt.gz", an)), select = c("CHR", "POS", "EA", "NEA", "BETA", "SE", "N"))
  e <- e[is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(N)]
  ntot <- max(e$N)
  e <- e[, .(CHR, POS, A1 = EA, A2 = NEA, BETA, SE, NEFF = round(neff * N / ntot))]
  f <- sprintf("newma_xaou_ldsc_%s_ldpred2.txt.gz", an)
  fwrite(e, file.path(out, f), sep = "\t")
  system(sprintf("cd '%s' && rm -f 'parts/%s.part_'* && split -b 90m '%s' 'parts/%s.part_'", out, f, f, f))
  info[[an]] <- data.table(ancestry = toupper(an), cohorts = paste(ks, collapse = "+"),
                           cases = sum(sapply(CC[ks], `[`, 1)), controls = sum(sapply(CC[ks], `[`, 2)),
                           neff = round(neff), max_N = ntot, variants = nrow(e),
                           md5 = tools::md5sum(file.path(out, f))[[1]], bytes = file.size(file.path(out, f)))
}
info <- rbindlist(info); print(info)
fwrite(info, file.path(out, "inputs_info.tsv"), sep = "\t")
