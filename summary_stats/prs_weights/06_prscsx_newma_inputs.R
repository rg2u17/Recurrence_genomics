# =============================================================================
# 06_prscsx_newma_inputs.R -- PRS-CSx inputs from the LDSC-corrected leave-target-out metas
# -----------------------------------------------------------------------------
# Per-ancestry leave-target-out IVW meta-analyses (occurrence_meta/08_leaveout_metas.R, GC = ldsc;
# DIR_META/leaveout_ldsc/) -> PRS-CSx format (SNP A1 A2 BETA SE; SNP = rsID, which the 1000 Genomes
# HapMap3 reference uses). Only variants with an rsID are kept, since PRS-CSx matches on rsID.
# n_gwas for each ancestry = effective N, the sum over its cohorts of 4 / (1/cases + 1/controls):
# total N (mostly controls) would overstate the information and weaken PRS-CSx's shrinkage.
# An ancestry enters PRS-CSx only with >= 1,000 cases in total (AoU SAS and MID are too small).
# Output (DIR_PRS): prscsx_ldsc/<target>/input_<anc>.txt and inputs_info.tsv
# Run from this folder: Rscript 06_prscsx_newma_inputs.R
# =============================================================================
source("config_local.R"); setwd(DIR_PRS)
suppressMessages(library(data.table))
CC <- list(finngen_r12 = c(12999, 486185), ukb_wgs_eur = c(11344, 468977), bbj_eas = c(11699, 167027),
           ckb_eas = c(2047, 74398), aou_afr = c(3432, 96885), aou_amr = c(5516, 101962), aou_eas = c(455, 15369),
           aou_eur = c(21145, 279706), aou_sas = c(149, 5960), aou_mid = c(93, 2036),
           mvp_eur = c(33224, 401930), mvp_afr = c(4988, 113725), mvp_his = c(3639, 54379))
ANC <- c(finngen_r12 = "eur", ukb_wgs_eur = "eur", bbj_eas = "eas", ckb_eas = "eas", aou_afr = "afr", aou_amr = "amr",
         aou_eas = "eas", aou_eur = "eur", aou_sas = "sas", aou_mid = "mid", mvp_eur = "eur", mvp_afr = "afr", mvp_his = "amr")
MIN_CASES <- 1000
LO <- file.path(DIR_META, "leaveout_ldsc"); PX <- "prscsx_ldsc"
cat("leave-out metas from", LO, "-> PRS-CSx inputs in", PX, "\n")
for (tg in c("aou", "ukb")) {
  src <- file.path(LO, tg); if (!dir.exists(src)) next
  out <- file.path(PX, tg); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  coh <- readLines(file.path(src, "cohorts.txt"))
  info <- list()
  for (an in c("eur", "eas", "afr", "amr", "sas")) {
    f <- file.path(src, sprintf("%s_ivw.txt.gz", an)); if (!file.exists(f)) next
    ks <- coh[ANC[coh] == an]; cases <- sum(sapply(CC[ks], `[`, 1))
    neff <- round(sum(sapply(CC[ks], function(x) 4 / (1 / x[1] + 1 / x[2]))))
    if (cases < MIN_CASES) { cat(sprintf("%s %s: %d cases (< %d) -- not used in PRS-CSx\n", tg, toupper(an), cases, MIN_CASES)); next }
    d <- fread(f, select = c("rsid", "EA", "NEA", "BETA", "SE", "N"))[!is.na(rsid) & grepl("^rs", rsid)]
    d <- d[!(duplicated(rsid) | duplicated(rsid, fromLast = TRUE))]
    fwrite(d[, .(SNP = rsid, A1 = EA, A2 = NEA, BETA, SE)], file.path(out, sprintf("input_%s.txt", an)), sep = "\t")
    info[[an]] <- data.table(pop = toupper(an), file = sprintf("input_%s.txt", an), n_gwas = neff, variants = nrow(d),
                             cases = cases, cohorts = paste(ks, collapse = "+"))
    cat(sprintf("%s %s: %s variants with rsID | %s cases | effective N %s (%s)\n", tg, toupper(an),
                format(nrow(d), big.mark = ","), format(cases, big.mark = ","), format(neff, big.mark = ","), paste(ks, collapse = "+")))
  }
  fwrite(rbindlist(info), file.path(out, "inputs_info.tsv"), sep = "\t")
}
