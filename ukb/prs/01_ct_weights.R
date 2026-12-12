# PLINK inputs for clumping-and-thresholding (C+T) scoring of UK Biobank with two sets of European weights:
#   aou_eur  All of Us European occurrence GWAS (04_ksd_gwas.ipynb), one plink2 file per chromosome
#   ukb_eur  UK Biobank European WGS occurrence GWAS (plink2 --glm)
# For each source: <prefix>_for_prs.txt (SNP A1 A2 BETA P CHR BP; A1 = effect allele, BETA = log-odds),
# <prefix>_SNP.pvalue (ID P) and <prefix>_range_list (the p-value thresholds), read by 02_ct_plink.sh.
# A source whose weight file already exists, or whose GWAS is not in the working directory, is skipped.
# Run: on the UK Biobank RAP, Rscript 01_ct_weights.R (in the working directory holding the GWAS files)
suppressPackageStartupMessages(library(data.table))

p.threshold <- c("1e-8", "1e-6", "1e-4", "0.01", "0.05", "0.1", "0.5", "1")

write_weights <- function(ss, prs_file, range_file) {
  ss <- ss[!duplicated(ID) & !duplicated(ID, fromLast = TRUE)]
  fwrite(ss[, .(SNP = ID, A1, A2 = OMITTED, BETA, P, CHR, BP = POS)], prs_file, sep = " ")
  fwrite(ss[, .(ID, P)], sub("for_prs.txt$", "SNP.pvalue", prs_file), sep = " ", col.names = FALSE)
  writeLines(sprintf("%s 0 %s", p.threshold, p.threshold), range_file)
}

# ---- All of Us European GWAS ----
# A1 is the effect allele (REF in some rows, ALT in others); OMITTED is the other allele. BETA is already
# log-odds. hide-covar was used, so every row is TEST == ADD.
aou_eur_ss  <- sprintf("chr%d_eur.KSD.glm.logistic.hybrid.gz", 1:22)
aou_eur_prs <- "aou_v9_eur_ksd_for_prs.txt"
if (!file.exists(aou_eur_prs) && all(file.exists(aou_eur_ss))) {
  ss <- rbindlist(lapply(aou_eur_ss, fread,
                         select = c("#CHROM", "POS", "ID", "A1", "OMITTED", "TEST", "BETA", "P", "ERRCODE")))
  ss <- ss[TEST == "ADD" & ERRCODE %in% c(".", "") & is.finite(BETA) & P > 0 & P <= 1]
  setnames(ss, "#CHROM", "CHR")
  write_weights(ss, aou_eur_prs, "aou_v9_eur_range_list")
  rm(ss); invisible(gc())
}

# ---- UK Biobank European GWAS ----
# plink2 --glm, ADD rows only: A1 = effect allele, OMITTED = the other, OR -> log-odds.
ukb_eur_ss  <- "plink_wgs_ksd_no_ksd_gwas_add.txt.gz"
ukb_eur_prs <- "ukb_eur_ksd_for_prs.txt"
if (!file.exists(ukb_eur_prs) && file.exists(ukb_eur_ss)) {
  ss <- fread(ukb_eur_ss)
  names(ss) <- make.names(sub("^#", "X.", names(ss)))
  ss <- ss[TEST == "ADD" & ERRCODE %in% c(".", "") & is.finite(OR) & OR > 0 & P > 0 & P <= 1]
  ss[, `:=`(BETA = log(OR), CHR = X.CHROM)]
  write_weights(ss, ukb_eur_prs, "ukb_eur_range_list")
  rm(ss); invisible(gc())
}

for (f in c(aou_eur_prs, ukb_eur_prs))
  cat(f, if (file.exists(f)) "written" else "NOT WRITTEN (source GWAS missing)", "\n")
