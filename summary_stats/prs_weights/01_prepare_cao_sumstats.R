# =============================================================================
# 01_prepare_cao_sumstats.R -- Cao et al. 2025 (Nat Commun 16:3473) replication inputs for PRS-CSx
# -----------------------------------------------------------------------------
# Puts each discovery GWAS into PRS-CSx format (SNP A1 A2 BETA SE; rsID; A1 = effect allele;
# BETA = log-odds) on the PRS-CSx 1000 Genomes HapMap3 list, and builds the EAS input as a
# fixed-effect inverse-variance meta-analysis of BBJ + CKB, as Cao did with METAL (genomic control
# on each input). Also writes a pseudo-bim of every HapMap3 variant (prscsx_input/hm3_all.bim, the
# --bim_prefix of every PRS-CSx run here), so the posterior weights cover the whole list and are
# matched to each target (AoU, UKB) at scoring time, and an rsID -> GRCh38 position map.
#   EUR: FinnGen R8 N14_CALCUKIDUR (GRCh38; effect allele = alt; rsids column)
#   EAS: BBJ urolithiasis (hum0197.v3.BBJ.Uro.v1, GRCh37) + CKB N20 (GRCh37)
# Inputs: DIR_SUMSTATS (FinnGen R8, BBJ, CKB n20.tsv), DIR_RESOURCES/ref_1kg/snpinfo_mult_1kg_hm3.
# Output: DIR_CAO/prscsx_input/ (eur_finngen_r8.txt, eas_bbj_ckb.txt, hm3_all.bim, rsid_grch38.txt, inputs_info.tsv)
# The decrypted CKB file and the files derived from it may not be redistributed (CKB terms).
# Run from this folder: Rscript 01_prepare_cao_sumstats.R
# =============================================================================
source("config_local.R"); setwd(DIR_CAO)
suppressMessages(library(data.table))
setDTthreads(8)
dir.create("prscsx_input", showWarnings = FALSE)
# Genomic control: Cao applied it to the METAL inputs, i.e. to BBJ and CKB in the EAS meta.
# FinnGen went into PRS-CS / PRS-CSx directly (not through METAL), so it is left as published.
GC_EUR <- FALSE
GC_EAS <- TRUE

hm3 <- fread(file.path(DIR_RESOURCES, "ref_1kg", "snpinfo_mult_1kg_hm3"), select = c("CHR", "SNP", "BP", "A1", "A2"))
setnames(hm3, c("chr", "rsid", "bp37", "ref_a1", "ref_a2"))
cat(sprintf("HapMap3 reference variants: %s\n", format(nrow(hm3), big.mark = ",")))
fwrite(hm3[, .(chr, rsid, 0, bp37, ref_a1, ref_a2)], "prscsx_input/hm3_all.bim",
       sep = "\t", col.names = FALSE)                       # pseudo-bim: every HapMap3 variant

lambda_gc <- function(beta, se) median((beta / se)^2, na.rm = TRUE) / qchisq(0.5, 1)

# A1/A2 against the reference alleles (either order; no strand flips -- palindromic
# A/T and C/G variants are dropped by PRS-CSx's own matching anyway)
align_ok <- function(a1, a2, r1, r2) (a1 == r1 & a2 == r2) | (a1 == r2 & a2 == r1)

# ---- EUR: FinnGen R8 ----------------------------------------------------------
fg <- fread(file.path(DIR_SUMSTATS, "finngen_R8_N14_CALCUKIDUR.gz"),
            select = c("#chrom", "pos", "ref", "alt", "rsids", "beta", "sebeta"))
setnames(fg, c("chr", "pos38", "ref", "alt", "rsids", "beta", "se"))
lam_fg <- lambda_gc(fg$beta, fg$se)                         # genome-wide, before any subsetting
fg <- fg[rsids != "" & !is.na(rsids)]
fg <- fg[, .(rsid = unlist(strsplit(rsids, ",", fixed = TRUE))), by = .(chr, pos38, ref, alt, beta, se)]
fg <- merge(fg, hm3, by = "rsid")[chr.x == chr.y & align_ok(alt, ref, ref_a1, ref_a2)]
fg <- fg[!duplicated(rsid) & is.finite(beta) & is.finite(se) & se > 0]
if (GC_EUR && lam_fg > 1) fg[, se := se * sqrt(lam_fg)]
fwrite(fg[, .(SNP = rsid, A1 = alt, A2 = ref, BETA = beta, SE = se)], "prscsx_input/eur_finngen_r8.txt", sep = "\t")
pos38 <- fg[, .(rsid, chr = chr.x, pos38)]
cat(sprintf("FinnGen R8: lambda_GC %.3f | %s HapMap3 variants written\n", lam_fg, format(nrow(fg), big.mark = ",")))

# ---- EAS: BBJ (and CKB when decrypted) ----------------------------------------
read_bbj <- function() {
  z <- file.path(DIR_SUMSTATS, "hum0197.v3.BBJ.Uro.v1.zip")
  f <- grep("auto|autosome", unzip(z, list = TRUE)$Name, value = TRUE, ignore.case = TRUE)
  f <- if (length(f)) f[1] else unzip(z, list = TRUE)$Name[1]
  d <- fread(cmd = sprintf("unzip -p '%s' '%s' | (gzip -cd 2>/dev/null || cat)", z, f))
  cat("BBJ file:", f, "| columns:", paste(names(d), collapse = " "), "\n")
  pick <- function(...) { h <- intersect(c(...), names(d)); if (!length(h)) stop("BBJ: no column among ", paste(c(...), collapse = "/")); h[1] }
  # SAIGE output: Allele2 is the effect (coded) allele; positions GRCh37
  out <- data.table(chr = as.integer(sub("^chr", "", d[[pick("CHR", "chr", "CHROM", "#CHROM")]])),
                    bp37 = as.integer(d[[pick("POS", "BP", "pos", "position")]]),
                    a_eff = toupper(d[[pick("Allele2", "ALT", "alt", "A1")]]),
                    a_oth = toupper(d[[pick("Allele1", "REF", "ref", "A2")]]),
                    beta = as.numeric(d[[pick("BETA", "beta", "Beta")]]),
                    se   = as.numeric(d[[pick("SE", "se", "sebeta", "BETA_SE")]]))
  out[is.finite(beta) & is.finite(se) & se > 0]
}
bbj <- read_bbj()
lam_bbj <- lambda_gc(bbj$beta, bbj$se)
bbj <- merge(bbj, hm3, by = c("chr", "bp37"))[align_ok(a_eff, a_oth, ref_a1, ref_a2)][!duplicated(rsid)]
if (GC_EAS && lam_bbj > 1) bbj[, se := se * sqrt(lam_bbj)]
cat(sprintf("BBJ: lambda_GC %.3f | %s HapMap3 variants\n", lam_bbj, format(nrow(bbj), big.mark = ",")))
eas_in <- list(bbj = bbj[, .(rsid, a_eff, a_oth, beta, se)])
n_eas <- 11699 + 167027

ckb_file <- list.files(DIR_SUMSTATS, pattern = "^n20\\.tsv(\\.gz)?$", full.names = TRUE)
if (length(ckb_file)) {                                     # decrypted CKB file (CKB key)
  # GWAS Catalog layout, GRCh37 positions; some rows lack an rsID, so match HapMap3 on
  # chr + GRCh37 position + alleles, as for BBJ
  ck <- fread(ckb_file[1], select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                                      "beta", "standard_error"))
  ck <- ck[, .(chr = suppressWarnings(as.integer(chromosome)), bp37 = as.integer(base_pair_location),
               a_eff = toupper(effect_allele), a_oth = toupper(other_allele),
               beta = as.numeric(beta), se = as.numeric(standard_error))][!is.na(chr) & is.finite(beta) & is.finite(se) & se > 0]
  lam_ck <- lambda_gc(ck$beta, ck$se)
  ck <- merge(ck, hm3, by = c("chr", "bp37"))[align_ok(a_eff, a_oth, ref_a1, ref_a2)][!duplicated(rsid)]
  if (GC_EAS && lam_ck > 1) ck[, se := se * sqrt(lam_ck)]
  cat(sprintf("CKB: lambda_GC %.3f | %s HapMap3 variants\n", lam_ck, format(nrow(ck), big.mark = ",")))
  eas_in$ckb <- ck[, .(rsid, a_eff, a_oth, beta, se)]
  n_eas <- n_eas + 2047 + 74398
} else cat("CKB: no decrypted n20.tsv in sumstats/ -- EAS = BBJ only (provisional)\n")

# fixed-effect IVW across the EAS inputs, effects aligned to the reference A1
ivw <- rbindlist(lapply(names(eas_in), function(k) {
  d <- merge(eas_in[[k]], hm3[, .(rsid, ref_a1, ref_a2)], by = "rsid")
  d[, b := ifelse(a_eff == ref_a1, beta, -beta)][, .(rsid, ref_a1, ref_a2, b, w = 1 / se^2, src = k)]
}))[, .(BETA = sum(b * w) / sum(w), SE = sqrt(1 / sum(w)), K = .N), by = .(rsid, ref_a1, ref_a2)]
eas_tag <- if ("ckb" %in% names(eas_in)) "bbj_ckb" else "bbj_only"
fwrite(ivw[, .(SNP = rsid, A1 = ref_a1, A2 = ref_a2, BETA, SE)], sprintf("prscsx_input/eas_%s.txt", eas_tag), sep = "\t")
cat(sprintf("EAS (%s): %s variants (%s in both inputs) | N = %s\n", eas_tag, format(nrow(ivw), big.mark = ","),
            format(sum(ivw$K > 1), big.mark = ","), format(n_eas, big.mark = ",")))

fwrite(pos38, "prscsx_input/rsid_grch38.txt", sep = "\t")      # for AoU chrN:pos:REF:ALT IDs
writeLines(c(sprintf("n_eur\t%d", 8597 + 333128), sprintf("n_eas\t%d", n_eas), sprintf("eas_tag\t%s", eas_tag),
             sprintf("lambda_finngen\t%.4f", lam_fg), sprintf("lambda_bbj\t%.4f", lam_bbj),
             sprintf("gc_eur\t%s", GC_EUR), sprintf("gc_eas\t%s", GC_EAS)), "prscsx_input/inputs_info.tsv")
cat("done -> prscsx_input/\n")
