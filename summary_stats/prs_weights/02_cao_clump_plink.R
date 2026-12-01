# =============================================================================
# 02_cao_clump_plink.R -- Cao et al. 2025 PRS-CT (C+T) weights from their published trans-ancestry meta
# -----------------------------------------------------------------------------
# Source: Cao's trans-ancestry METAL meta (Zenodo 14790324; UKB + FinnGen + BBJ + CKB). It contains UKB,
# so it is in-sample for UKB and is scored in All of Us only. Weights = Cao's METAL Effect (Allele1).
# Clumping as Cao: PLINK 1.9 --clump on the full 1000 Genomes phase 3 EAS panel (MAGMA g1000_eas, GRCh37,
# rsIDs), r2 = 0.1, 250 kb (PLINK default; Cao did not state it), p1 = p2 = 1 so every Pt in their grid
# (5e-8 ... 1) can be cut from one clumping. Variants absent from the panel are skipped by PLINK, as in Cao.
# Each weight file is also written as CHR POS A1 A0 BETA (GRCh38), the external-weight format of
# aou/notebooks/09_prs_case_control (key ext_cao_ct_p1e6 = nb13_ct_cao_full_p1e-06.txt).
# Inputs: DIR_SUMSTATS (Cao Zenodo meta, FinnGen R8 for GRCh38 positions), DIR_RESOURCES/ref_1kg_eas_full/g1000_eas.
# Output: DIR_CAO/ct_plink/cao_full_eas/ct_cao_full_p<Pt>.txt (rsid chr pos38 pos37 A1 A2 BETA P),
#         nb13_ct_cao_full_p<Pt>.txt, n_variants.csv
# Run from this folder: Rscript 02_cao_clump_plink.R
# =============================================================================
source("config_local.R"); setwd(DIR_CAO)
suppressMessages(library(data.table))
SOURCE <- "cao_full"
REF    <- file.path(DIR_RESOURCES, "ref_1kg_eas_full", "g1000_eas")
PT     <- c(5e-8, 1e-6, 1e-4, 1e-3, 0.01, 0.1, 0.2, 0.5, 1)

cf <- fread(file.path(DIR_SUMSTATS, "cao2025_trans_metal_zenodo14790324.txt.gz"))
ivw <- cf[, .(rsid = SNP, chr = as.integer(CHR), pos37 = as.integer(POS), A1 = toupper(Allele1), A2 = toupper(Allele2),
              BETA = Effect, P = as.numeric(P))][is.finite(BETA) & is.finite(P)]
# GRCh38 positions for the AoU IDs, from FinnGen R8 by rsID (every Cao variant needed both EUR cohorts)
fg <- fread(file.path(DIR_SUMSTATS, "finngen_R8_N14_CALCUKIDUR.gz"), select = c("pos", "rsids"))[rsids != ""]
fg <- fg[, .(rsid = unlist(strsplit(rsids, ",", fixed = TRUE))), by = .(pos38 = pos)][!duplicated(rsid)]
ivw <- merge(ivw, fg, by = "rsid", all.x = TRUE); rm(fg, cf)
cat(sprintf("Cao trans-ancestry METAL: %s variants (%.1f%% with a GRCh38 position)\n",
            format(nrow(ivw), big.mark = ","), 100 * mean(!is.na(ivw$pos38))))
ivw[, P_sel := P]

out_dir <- file.path("ct_plink", sprintf("%s_eas", SOURCE)); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
assoc <- file.path(out_dir, "clump_input.txt")
fwrite(ivw[, .(SNP = rsid, P = pmax(P_sel, 1e-300))], assoc, sep = "\t")
pfx <- file.path(out_dir, "clump")
st <- system2(PLINK, c("--bfile", REF, "--clump", assoc, "--clump-p1", "1", "--clump-p2", "1",
                       "--clump-r2", "0.1", "--clump-kb", "250", "--clump-snp-field", "SNP",
                       "--clump-field", "P", "--threads", "8", "--memory", "16000", "--out", pfx),
              stdout = paste0(pfx, ".stdout"), stderr = paste0(pfx, ".stdout"))
if (st != 0 || !file.exists(paste0(pfx, ".clumped"))) stop("PLINK clumping failed -- see ", pfx, ".log")
cl <- fread(paste0(pfx, ".clumped"), select = c("SNP"))
idx <- ivw[rsid %in% cl$SNP]
cat(sprintf("%s index variants from %s ranked variants (%s in the EAS panel)\n",
            format(nrow(idx), big.mark = ","), format(nrow(ivw), big.mark = ","),
            sub(".*?(\\d+) variants? .*loaded from.*", "\\1", grep("loaded from .bim", readLines(paste0(pfx, ".log")), value = TRUE)[1])))
nv <- rbindlist(lapply(PT, function(pt) {
  w <- idx[P_sel < pt, .(rsid, chr, pos38, pos37, A1, A2, BETA, P = P_sel)]
  fwrite(w, file.path(out_dir, sprintf("ct_%s_p%s.txt", SOURCE, format(pt, scientific = TRUE))), sep = "\t")
  fwrite(w[!is.na(pos38), .(CHR = chr, POS = pos38, A1, A0 = A2, BETA)],          # notebook format (GRCh38)
         file.path(out_dir, sprintf("nb13_ct_%s_p%s.txt", SOURCE, format(pt, scientific = TRUE))), sep = "\t")
  data.table(source = SOURCE, ld_ref = "1000G phase 3 EAS (full, MAGMA g1000_eas)", p_threshold = pt, n_variants = nrow(w))
}))
fwrite(nv, file.path(out_dir, "n_variants.csv"))
print(nv)
unlink(assoc)
