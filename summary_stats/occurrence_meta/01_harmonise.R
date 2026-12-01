# =============================================================================
# 01_harmonise.R -- harmonise the 13 occurrence GWAS cohorts for the meta-analysis
# -----------------------------------------------------------------------------
# Cohorts: FinnGen R12 N14_CALCUKIDUR (EUR), UK Biobank WGS (EUR), BioBank Japan urolithiasis (EAS,
# GRCh37 -> GRCh38), China Kadoorie Biobank N20 (EAS, GRCh37 -> GRCh38), All of Us AFR/AMR/EAS/EUR/SAS/MID,
# Million Veteran Program EUR/AFR/HIS.
# Each cohort -> MR-MEGA's columns (MARKERNAME EA NEA EAF N BETA SE CHROMOSOME POSITION), GRCh38,
# MAF >= 1% within the cohort, BETA = log-odds. MARKERNAME = chr:pos:alleleA:alleleB with the two
# alleles in alphabetical order, so a variant has one name whichever allele a cohort reports as effect.
# No genomic control here (applied by the meta-analysis steps).
# Inputs: DIR_SUMSTATS (FinnGen, BBJ, CKB, MVP), DIR_UKB_GWAS, DIR_AOU_GWAS, liftOver chain in DIR_RESOURCES.
# Output: DIR_META/harmonised/<cohort>.txt.gz; harmonised/rsid_map.txt.gz (MARKERNAME -> rsID).
# The CKB input and everything derived from it may not be redistributed.
# Run from this folder: Rscript 01_harmonise.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages({ library(data.table); library(rtracklayer); library(GenomicRanges) })
setDTthreads(8)
dir.create("harmonised", showWarnings = FALSE)
MIN_MAF <- 0.01
CHAIN_19_38 <- file.path(DIR_RESOURCES, "hg19ToHg38.over.chain")

done <- function(name) file.exists(sprintf("harmonised/%s.txt.gz", name))   # re-runs skip finished cohorts
key <- function(chr, pos, a, b) paste(chr, pos, pmin(a, b), pmax(a, b), sep = ":")
finish <- function(d, name) {
  d <- d[chr %in% 1:22 & is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(EAF) &
           pmin(EAF, 1 - EAF) >= MIN_MAF & EA != NEA & grepl("^[ACGT]+$", EA) & grepl("^[ACGT]+$", NEA)]
  d[, MARKERNAME := key(chr, pos, EA, NEA)]
  d <- d[!(duplicated(MARKERNAME) | duplicated(MARKERNAME, fromLast = TRUE))]   # drop ambiguous duplicates
  fwrite(d[, .(MARKERNAME, EA, NEA, EAF, N, BETA, SE, CHROMOSOME = chr, POSITION = pos)],
         sprintf("harmonised/%s.txt.gz", name), sep = "\t")
  cat(sprintf("%-14s %s variants (MAF >= %.2f)\n", name, format(nrow(d), big.mark = ","), MIN_MAF))
  invisible(d)
}

# ---- FinnGen R12 (alt = effect; constant N) -------------------------------------------
if (!done("finngen_r12") || !file.exists("harmonised/rsid_map.txt.gz")) {
fg <- fread(file.path(DIR_SUMSTATS, "finngen_R12_N14_CALCUKIDUR.gz"),
            select = c("#chrom", "pos", "ref", "alt", "rsids", "beta", "sebeta", "af_alt"))
setnames(fg, c("chr", "pos", "NEA", "EA", "rsids", "BETA", "SE", "EAF"))
fg[, chr := suppressWarnings(as.integer(chr))][, N := 12999 + 486185]
fg <- finish(fg, "finngen_r12")
fwrite(fg[rsids != "", .(MARKERNAME, rsid = sub(",.*", "", rsids))], "harmonised/rsid_map.txt.gz", sep = "\t")
rm(fg); invisible(gc())
}

# ---- UK Biobank WGS (plink2 --glm; A1 = effect; OR -> log-odds) -----------------------
if (!done("ukb_wgs_eur")) {
uk <- fread(file.path(DIR_UKB_GWAS, "plink_wgs_ksd_no_ksd_gwas_add.txt.gz"))
names(uk) <- sub("^X\\.|^#", "", names(uk))
uk <- uk[TEST == "ADD" & ERRCODE %in% c(".", "")]
uk <- uk[, .(chr = suppressWarnings(as.integer(sub("^chr", "", CHROM))), pos = as.integer(POS),
             EA = toupper(A1), NEA = toupper(ifelse(A1 == ALT, REF, ALT)),
             EAF = as.numeric(A1_FREQ), N = as.numeric(OBS_CT),
             BETA = log(as.numeric(OR)), SE = as.numeric(`LOG.OR._SE`))]
finish(uk, "ukb_wgs_eur"); rm(uk); invisible(gc())
}

# ---- BioBank Japan (SAIGE; Allele2 = effect; GRCh37 -> GRCh38) ------------------------
if (!done("bbj_eas")) {
z  <- file.path(DIR_SUMSTATS, "hum0197.v3.BBJ.Uro.v1.zip")
fb <- grep("auto", unzip(z, list = TRUE)$Name, value = TRUE)[1]
bb <- fread(cmd = sprintf("unzip -p '%s' '%s' | gzip -cd", z, fb),
            select = c("CHR", "POS", "Allele1", "Allele2", "AF_Allele2", "N", "BETA", "SE"))
bb <- bb[, .(chr = suppressWarnings(as.integer(CHR)), pos37 = as.integer(POS), NEA = toupper(Allele1),
             EA = toupper(Allele2), EAF = AF_Allele2, N = as.numeric(N), BETA, SE)][!is.na(chr)]
gr <- GRanges(paste0("chr", bb$chr), IRanges(bb$pos37, width = 1)); mcols(gr)$i <- seq_len(nrow(bb))
lo <- unlist(liftOver(gr, import.chain(CHAIN_19_38)))
lo <- lo[!duplicated(mcols(lo)$i) & !(mcols(lo)$i %in% mcols(lo)$i[duplicated(mcols(lo)$i)])]   # 1-to-1 only
bb <- bb[mcols(lo)$i][, `:=`(chr = as.integer(sub("^chr", "", as.character(seqnames(lo)))), pos = start(lo))]
cat(sprintf("BBJ liftOver GRCh37 -> GRCh38: %s of %s variants mapped 1-to-1\n",
            format(length(lo), big.mark = ","), format(length(gr), big.mark = ",")))
finish(bb, "bbj_eas"); rm(bb, gr, lo); invisible(gc())
}

# ---- China Kadoorie Biobank N20 (GWAS Catalog layout; effect_allele = effect; GRCh37 -> GRCh38) --
# The decrypted CKB file and everything built from it stay within the research group (CKB terms).
# Positions are GRCh37, so liftOver as BBJ; matching is on position + alleles, so missing rsIDs do not matter.
if (!done("ckb_eas") && file.exists(file.path(DIR_SUMSTATS, "n20.tsv"))) {
ck <- fread(file.path(DIR_SUMSTATS, "n20.tsv"),
            select = c("chromosome", "base_pair_location", "other_allele", "effect_allele",
                       "effect_allele_frequency", "beta", "standard_error"))
ck <- ck[, .(chr = suppressWarnings(as.integer(chromosome)), pos37 = as.integer(base_pair_location),
             NEA = toupper(other_allele), EA = toupper(effect_allele), EAF = as.numeric(effect_allele_frequency),
             N = 2047 + 74398, BETA = as.numeric(beta), SE = as.numeric(standard_error))][!is.na(chr)]
gr <- GRanges(paste0("chr", ck$chr), IRanges(ck$pos37, width = 1)); mcols(gr)$i <- seq_len(nrow(ck))
lo <- unlist(liftOver(gr, import.chain(CHAIN_19_38)))
lo <- lo[!duplicated(mcols(lo)$i) & !(mcols(lo)$i %in% mcols(lo)$i[duplicated(mcols(lo)$i)])]   # 1-to-1 only
ck <- ck[mcols(lo)$i][, `:=`(chr = as.integer(sub("^chr", "", as.character(seqnames(lo)))), pos = start(lo))]
cat(sprintf("CKB liftOver GRCh37 -> GRCh38: %s of %s variants mapped 1-to-1\n",
            format(length(lo), big.mark = ","), format(length(gr), big.mark = ",")))
finish(ck, "ckb_eas"); rm(ck, gr, lo); invisible(gc())
}

# ---- All of Us, per ancestry --------------------------------------------------------
# plink2 --glm output, one file per chromosome, in DIR_AOU_GWAS/<ANC>/ (A1 = effect allele,
# BETA = log-odds, A1_FREQ, OBS_CT); exported by aou/notebooks/04_ksd_gwas. MAF >= 1% as for every cohort.
AOU_DIR <- DIR_AOU_GWAS
for (anc in c("AFR", "AMR", "EAS", "EUR", "SAS", "MID")) {
  name <- sprintf("aou_%s", tolower(anc)); if (done(name)) next
  # plain or gzipped; where a chromosome exists in both forms, the .gz copy is kept
  fs <- list.files(file.path(AOU_DIR, anc), pattern = sprintf("^chr([0-9]+)_%s\\.KSD\\.glm\\.logistic\\.hybrid(\\.gz)?$", tolower(anc)),
                   full.names = TRUE)
  chrs <- as.integer(sub("^chr([0-9]+)_.*$", "\\1", basename(fs)))
  o <- order(chrs, !grepl("\\.gz$", fs)); fs <- fs[o]; chrs <- chrs[o]
  fs <- fs[!duplicated(chrs)]; chrs <- chrs[!duplicated(chrs)]
  if (anyDuplicated(chrs)) stop(anc, ": more than one GWAS file for chromosome(s) ", paste(unique(chrs[duplicated(chrs)]), collapse = ","))
  if (length(setdiff(1:22, chrs))) cat(sprintf("*** %s: no file for chr %s\n", anc, paste(setdiff(1:22, chrs), collapse = ",")))
  d <- rbindlist(lapply(fs, function(f) {
    x <- fread(f, select = c("#CHROM", "POS", "REF", "ALT", "A1", "A1_FREQ", "TEST", "OBS_CT", "BETA", "SE", "ERRCODE"))
    x[TEST == "ADD" & ERRCODE %in% c(".", "")]
  }))
  d <- d[, .(chr = suppressWarnings(as.integer(sub("^chr", "", `#CHROM`))), pos = as.integer(POS), EA = toupper(A1),
             NEA = toupper(ifelse(A1 == ALT, REF, ALT)), EAF = as.numeric(A1_FREQ), N = as.numeric(OBS_CT),
             BETA = as.numeric(BETA), SE = as.numeric(SE))]
  finish(d, name); rm(d); invisible(gc())
}
# ---- Million Veteran Program (Verma et al. 2024, Science; GWAS Catalog layout; GRCh38) --
# Calculus of kidney (PheCode 594.1), SAIGE, per population (GWAS Catalog: EUR GCST90476145, AFR GCST90478566,
# HIS GCST90476144). MVP's own multi-population meta is not used (it would count MVP twice).
# standard_error is missing in every row, so SE = (ln CI_upper - ln CI_lower) / (2 * 1.96).
for (k in c("eur", "afr", "his")) {
  name <- sprintf("mvp_%s", k); if (done(name)) next
  f <- file.path(DIR_SUMSTATS, "mvp", sprintf("mvp_ksd_%s.tsv.gz", k))
  if (!file.exists(f)) { cat("MVP", k, ":", f, "not found -- skipped\n"); next }
  d <- fread(f, select = c("chromosome", "base_pair_location", "effect_allele", "other_allele", "odds_ratio",
                           "ci_upper", "ci_lower", "effect_allele_frequency", "n"), na.strings = c("#NA", "NA", ""))
  d <- d[, .(chr = suppressWarnings(as.integer(chromosome)), pos = as.integer(base_pair_location),
             EA = toupper(effect_allele), NEA = toupper(other_allele), EAF = as.numeric(effect_allele_frequency),
             N = as.numeric(n), BETA = log(as.numeric(odds_ratio)),
             SE = (log(as.numeric(ci_upper)) - log(as.numeric(ci_lower))) / (2 * qnorm(0.975)))]
  finish(d, name); rm(d); invisible(gc())
}
cat("done -> harmonised/\n")
