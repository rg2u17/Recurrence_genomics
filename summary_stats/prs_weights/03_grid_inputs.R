# =============================================================================
# 03_grid_inputs.R -- inputs for the UKB-EUR PRS-CS, Cao PRS-CSx and Cao LDpred2-auto scores
# -----------------------------------------------------------------------------
# The score grid is {UKB EUR, Cao et al. 2025, new MA without the target} x {C+T, LDpred2-auto, PRS-CSx}.
# This script builds the inputs for:
#   (a) UKB EUR PRS-CSx       prscsx/ukb_eur/input_eur.txt      (SNP A1 A2 BETA SE; rsID)
#   (b) Cao PRS-CSx (--meta)  effective N for DIR_CAO/prscsx_input/ (FinnGen R8 EUR + BBJ/CKB EAS)
#   (c) Cao LDpred2-auto      upload_aou/cao2025_meta_ldpred2.txt.gz (CHR POS A1 A2 BETA SE NEFF,
#                             GRCh38), fitted on the AoU workbench in aou/notebooks/08_ldpred2_weights
# Effective N everywhere: 4 / (1/cases + 1/controls), as for the new MA.
#   UKB WGS EUR 11,344 / 468,977;  FinnGen R8 8,597 / 333,128;  BBJ 11,699 / 167,027;  CKB 2,047 / 74,398
# Cao's trans-ancestry meta (UKB + FinnGen R8 + BBJ + CKB) gives no per-cohort counts with the
# file, so its effective N is estimated from the data: for a log-odds effect,
# SE^2 ~ 4 / (n_eff * 2 * EAF * (1 - EAF)); the median over common variants (MAF >= 0.1) of the
# implied n_eff, scaled by each variant's share of the maximum N.
# Inputs: DIR_META/harmonised (ukb_wgs_eur, rsid_map), DIR_CAO/prscsx_input/hm3_all.bim, Cao Zenodo meta (DIR_SUMSTATS).
# Output (DIR_PRS): prscsx/ukb_eur/, prscsx/cao_ckb_inputs_info.tsv, upload_aou/cao2025_meta_ldpred2.txt.gz
# Run from this folder: Rscript 03_grid_inputs.R
# =============================================================================
source("config_local.R"); setwd(DIR_PRS)
suppressMessages(library(data.table))
NM  <- DIR_META; CAO <- DIR_CAO
neff <- function(cas, con) round(4 / (1 / cas + 1 / con))
dir.create("prscsx/ukb_eur", recursive = TRUE, showWarnings = FALSE); dir.create("upload_aou", showWarnings = FALSE)
rs <- fread(file.path(NM, "harmonised/rsid_map.txt.gz"))
rs <- rs[!(duplicated(rsid) | duplicated(rsid, fromLast = TRUE)) & !(duplicated(MARKERNAME) | duplicated(MARKERNAME, fromLast = TRUE))]

# ---- (a) UKB EUR, harmonised (GRCh38; MAF >= 1%) -> rsID ------------------------------
u <- fread(file.path(NM, "harmonised/ukb_wgs_eur.txt.gz"), select = c("MARKERNAME", "EA", "NEA", "BETA", "SE"))
u <- merge(u, rs, by = "MARKERNAME")[grepl("^rs", rsid)]
u <- u[!(duplicated(rsid) | duplicated(rsid, fromLast = TRUE))]
fwrite(u[, .(SNP = rsid, A1 = EA, A2 = NEA, BETA, SE)], "prscsx/ukb_eur/input_eur.txt", sep = "\t")
fwrite(data.table(pop = "EUR", file = "input_eur.txt", n_gwas = neff(11344, 468977), variants = nrow(u),
                  cases = 11344, cohorts = "ukb_wgs_eur"), "prscsx/ukb_eur/inputs_info.tsv", sep = "\t")
cat(sprintf("(a) UKB EUR PRS-CSx input: %s variants with rsID | effective N %s\n",
            format(nrow(u), big.mark = ","), format(neff(11344, 468977), big.mark = ",")))

# ---- (b) Cao PRS-CSx with CKB in the EAS input, as Cao: EAS = IVW of BBJ + CKB ----------
# (DIR_CAO/prscsx_input/eas_bbj_ckb.txt, 01_prepare_cao_sumstats.R), n_gwas = summed effective N
fwrite(data.table(pop = c("EUR", "EAS"), file = c("eur_finngen_r8.txt", "eas_bbj_ckb.txt"),
                  n_gwas = c(neff(8597, 333128), neff(11699, 167027) + neff(2047, 74398))),
       "prscsx/cao_ckb_inputs_info.tsv", sep = "\t")

# ---- (c) Cao trans-ancestry meta -> GRCh38 HapMap3 file for aou/notebooks/08_ldpred2_weights ----
cm <- fread(file.path(DIR_SUMSTATS, "cao2025_trans_metal_zenodo14790324.txt.gz"))
hm3 <- fread(file.path(CAO, "prscsx_input/hm3_all.bim"), header = FALSE, select = 2, col.names = "rsid")
cm <- cm[SNP %in% hm3$rsid & is.finite(Effect) & is.finite(StdErr) & StdErr > 0 & EAF > 0 & EAF < 1]
cm <- merge(cm, rs, by.x = "SNP", by.y = "rsid")            # GRCh38 position from the harmonised marker
cm[, c("CHR38", "POS38", "a", "b") := tstrsplit(MARKERNAME, ":", fixed = TRUE)]
cm[, `:=`(A1 = toupper(Allele1), A2 = toupper(Allele2))]
cm <- cm[(A1 == a & A2 == b) | (A1 == b & A2 == a)]        # same alleles as the GRCh38 marker
cm <- cm[as.integer(CHR38) == CHR]
maf <- pmin(cm$EAF, 1 - cm$EAF)
ne_i <- 4 / (2 * cm$EAF * (1 - cm$EAF) * cm$StdErr^2) * max(cm$N) / cm$N
NEFF_MAX <- round(median(ne_i[maf >= 0.1]))
cm[, NEFF := round(NEFF_MAX * N / max(N))]
fwrite(cm[order(as.integer(CHR38), as.integer(POS38)),
          .(CHR = as.integer(CHR38), POS = as.integer(POS38), A1, A2, BETA = Effect, SE = StdErr, NEFF)],
       "upload_aou/cao2025_meta_ldpred2.txt", sep = "\t")
system("gzip -f upload_aou/cao2025_meta_ldpred2.txt")
cat(sprintf("(c) Cao LDpred2 input: %s HapMap3 variants on GRCh38 | estimated effective N %s (max N %s)\n",
            format(nrow(cm), big.mark = ","), format(NEFF_MAX, big.mark = ","), format(max(cm$N), big.mark = ",")))
