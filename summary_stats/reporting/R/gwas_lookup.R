# Pre-specified look-up of occurrence loci in the All of Us recurrence scan (uncorrected pooled SPARE). Per locus: the
# lead variant at Bonferroni 0.05/n, counted only if the occurrence risk allele also raises recurrence hazard. All
# loci together: sign test, and the IVW regression through the origin of recurrence log HR on occurrence log OR.
# Locus sets: primary, leave-AoU-out IVW + LDSC leads (500 kb distance clumping); secondary, 13-cohort IVW + LDSC
# FUMA loci. Inputs: DIR_META (meta files, harmonised rsID map), DIR_FUMA, DIR_AOU_GWAS (per-ancestry SPARE scans,
# pooled SPARE meta). Needs R/gwas_helpers.R. Sourced by table_occurrence_loci_in_recurrence.R and fig03_locus_miami.R.

# Harmonised rsID map (unique rsIDs), used to place FUMA's hg19 loci on GRCh38
.rs <- fread(file.path(NEWMA_DIR, "harmonised", "rsid_map.txt.gz"))
.rs <- .rs[!(duplicated(rsid) | duplicated(rsid, fromLast = TRUE))]
MHC38 <- c(28510120, 33480577)                                    # GRCh38 extended MHC

rec_meta <- read_meta("spare_pooled")                             # pooled SPARE scan = the recurrence meta
setkey(rec_meta, CHR, BP)

# FUMA look-up sets: one lead per genomic risk locus, the locus's top lead SNP (GenomicRiskLoci rsID), placed in the
# GRCh38 meta through the harmonised rsID map (.rs, unique rsIDs). A lead whose rsID is not in the map is the variant
# on the same chromosome with FUMA's p-value. FUMA excludes the MHC, so these sets do too.
.fuma_leads <- function(job, w) {
  g <- fread(file.path(FUMA_DIR, job, "GenomicRiskLoci.txt"), select = c("GenomicLocus", "rsID", "chr", "p"))
  g[, SNP := .rs$MARKERNAME[match(rsID, .rs$rsid)]]
  g[!SNP %in% w$SNP | is.na(SNP), SNP := mapply(function(ch, p) {
    k <- w[CHR == ch & abs(P / p - 1) < 1e-6, SNP]
    if (length(k) == 1) k else NA_character_ }, chr, p)]
  stopifnot(!anyNA(g$SNP), !anyDuplicated(g$SNP))
  x <- merge(g[, .(SNP, fuma_job = job, GenomicLocus, lead_rsID = rsID, p_fuma = p)], w, by = "SNP")
  stopifnot(nrow(x) == nrow(g), all(abs(x$P / x$p_fuma - 1) < 1e-6))
  x[order(P)]
}
# A FUMA job run on an earlier version of a meta no longer matches its lead p-values; that set then falls back to
# distance-clumped leads (500 kb, as the primary loci table). The source used is recorded in attr "source".
.fuma_or_clump <- function(job, w) {
  x <- tryCatch(.fuma_leads(job, w), error = function(e) NULL)
  if (!is.null(x)) return(structure(x, source = sprintf("FUMA %s", sub("FUMA_job", "job ", job))))
  message(job, " predates this meta: distance-clumped leads (500 kb) instead")
  structure(clump(w, kb = 500)[order(P)],
            source = sprintf("distance-clumped, 500 kb; FUMA %s predates the CKB rebuild", sub("FUMA_job", "job ", job)))
}

# ---- IVW + LDSC occurrence metas ----
# 13-cohort primary: per-cohort SE x sqrt(LDSC intercept), then the meta-level intercept; variants in >= 2 cohorts.
# Marker chr:pos:A:B, alleles alphabetical, BETA refers to A1. Leave-AoU-out: FinnGen R12, UK Biobank, BioBank Japan
# and MVP EUR / AFR / Hispanic, LDSC-corrected the same way.
NM_LDSC_FILE <- file.path(NEWMA_DIR, "primary", "new_meta_ivw_ldsc.txt.gz")
nm_ldsc <- .cache("meta_12cohort_ivw_ldsc", dir = dirname(NM_LDSC_FILE), src = NM_LDSC_FILE, fn = function(src) {
  z <- fread(src, select = c("MARKERNAME", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "K"), showProgress = FALSE)
  .finish(data.table(SNP = z$MARKERNAME, CHR = as.integer(z$CHR), BP = as.integer(z$BP),
                     ALS = paste(z$A1, z$A2, sep = "/"), P = as.numeric(z$P), EA = z$A1,
                     BETA = as.numeric(z$BETA), SE = as.numeric(z$SE), K = as.integer(z$K)))
})
setkey(nm_ldsc, CHR, BP)
XAOU_LDSC_FILE <- file.path(NEWMA_DIR, "leaveout_ldsc", "aou", "all_ivw.txt.gz")
xaou_ldsc <- .cache("meta_xaou_ivw_ldsc", dir = dirname(XAOU_LDSC_FILE), src = XAOU_LDSC_FILE, fn = function(src) {
  z <- fread(src, select = c("SNP", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P", "K"), showProgress = FALSE)
  ea <- toupper(z$EA); nea <- toupper(z$NEA)
  .finish(data.table(SNP = z$SNP, CHR = as.integer(z$CHR), BP = as.integer(z$POS),
                     ALS = paste(pmin(ea, nea), pmax(ea, nea), sep = "/"), P = as.numeric(z$P),
                     EA = ea, BETA = as.numeric(z$BETA), SE = as.numeric(z$SE), K = as.integer(z$K)))
})
setkey(xaou_ldsc, CHR, BP)
# primary look-up set: leave-AoU-out IVW + LDSC leads, distance-clumped 500 kb apart as in the primary loci table;
# it has no FUMA job
xaou_ldsc_leads <- clump(xaou_ldsc, kb = 500)[order(P)]
# secondary: the 13-cohort IVW + LDSC loci, FUMA's when the job matches the current meta, else distance-clumped
NM_LDSC_JOB <- "FUMA_job790327"
nm_ldsc_fuma <- .fuma_or_clump(NM_LDSC_JOB, nm_ldsc)
NM_LDSC_SRC <- attr(nm_ldsc_fuma, "source")
cat(sprintf("IVW + LDSC: leave-AoU-out %s variants, %d loci (500 kb) | 13-cohort %d loci (%s)\n",
            fmt_n(nrow(xaou_ldsc)), nrow(xaou_ldsc_leads), nrow(nm_ldsc_fuma), NM_LDSC_SRC))

# Occurrence side of a locus set: risk allele and |effect| of the lead.
.keys <- c("CHR", "BP", "ALS")
.undup <- function(d) d[!(duplicated(d, by = .keys) | duplicated(d, by = .keys, fromLast = TRUE))]
.occ_set <- function(leads, w) {
  x <- merge(leads[, .(CHR, BP, ALS, P_occ = P)],
             .undup(w[, .(CHR, BP, ALS, EA_occ = EA, B_occ = BETA)]), by = .keys, all.x = TRUE)
  a <- tstrsplit(x$ALS, "/", fixed = TRUE)
  x[, RISK := fifelse(B_occ > 0, EA_occ, fifelse(EA_occ == a[[1]], a[[2]], a[[1]]))]
  x[, B_occ := abs(B_occ)][]
}
OCC_SETS <- list(
  "leave-AoU-out IVW + LDSC (primary)" = .occ_set(xaou_ldsc_leads, xaou_ldsc),
  "13-cohort IVW + LDSC (secondary)" = .occ_set(nm_ldsc_fuma, nm_ldsc))

# Recurrence side: the four per-ancestry SPARE scans at every lead position, read once and kept. The effect is
# SPARE's log_HR_approx (and its SE): its Beta column is a score-scale effect, about a quarter of the log HR, which
# gives the same z but not a hazard ratio. The effect is that of REF -- the SNP column is chr:pos:REF:ALT and A1 is
# ALT, but the effect allele is REF. Checked below on chr16 EUR against the pooled meta.
.pos <- unique(rbindlist(lapply(OCC_SETS, function(s) s[, .(CHR, BP)])))
.src <- unlist(lapply(AOU_SPARE_ANC, function(a)
  .chr_files(file.path(AOU_DIR, paste0(a, "_SPARE"), sprintf("spare_chr%d.txt", CHROMS)))))
REC_ANC_F <- file.path(CACHE, "spare_anc_at_newma_leads.rds")
.key <- paste(READER_VERSION, "logHR", format(max(file.mtime(.src))), paste(.pos$CHR, .pos$BP, sep = ":", collapse = ","))
.read_spare <- function(a, ch, bp = NULL) {
  z <- fread(.chr_files(file.path(AOU_DIR, paste0(a, "_SPARE"), sprintf("spare_chr%d.txt", ch))),
             select = c("BP", "SNP", "log_HR_approx", "log_HR_approx_SE"), showProgress = FALSE)
  if (!is.null(bp)) z <- z[BP %in% bp]
  id <- tstrsplit(z$SNP, ":", fixed = TRUE)
  z[, .(ancestry = a, CHR = as.integer(ch), BP = as.integer(BP), AL = .al(id[[3]], id[[4]]),
        BETA = as.numeric(log_HR_approx), SE = as.numeric(log_HR_approx_SE))]
}
if (.is_current(REC_ANC_F, .key)) REC_ANC <- readRDS(REC_ANC_F) else {
  .d <- rbindlist(lapply(AOU_SPARE_ANC, function(a) rbindlist(lapply(sort(unique(.pos$CHR)), function(ch)
          .read_spare(a, ch, .pos[CHR == ch, BP])))))
  .e <- merge(.read_spare("EUR", 16L)[abs(BETA / SE) > 3],
              rec_meta[CHR == 16L, .(BP, AL, BETA_meta = fifelse(EA == tstrsplit(AL, ">", fixed = TRUE)[[1]], BETA, -BETA))],
              by = c("BP", "AL"))   # meta beta re-oriented to REF, the per-ancestry SPARE effect allele
  REC_ANC <- list(data = .d, chk_n = nrow(.e), chk_agree = mean(sign(.e$BETA) == sign(.e$BETA_meta)))
  saveRDS(REC_ANC, REC_ANC_F); .stamp(REC_ANC_F, .key)
}
cat(sprintf("SPARE effect orientation check (chr16 EUR, |z| > 3): %d variants, sign agreement with the pooled meta (REF-oriented here) %.1f%%\n",
            REC_ANC$chk_n, 100 * REC_ANC$chk_agree))
# A mismatch would flip every recurrence direction below.
stopifnot(REC_ANC$chk_n >= 100, REC_ANC$chk_agree > 0.9)

# Fixed-effect pool across ancestries. A variant with two records in one ancestry (same position and REF>ALT) cannot
# be resolved, so it is dropped.
.ra <- REC_ANC$data[is.finite(BETA) & is.finite(SE) & SE > 0]
.ra <- .ra[!(duplicated(.ra, by = c("ancestry", "CHR", "BP", "AL")) |
             duplicated(.ra, by = c("ancestry", "CHR", "BP", "AL"), fromLast = TRUE))]
rec_pool <- .ra[, .(B_REF = sum(BETA / SE^2) / sum(1 / SE^2), SE_rec = sqrt(1 / sum(1 / SE^2)),
                    n_anc = .N), by = .(CHR, BP, AL)][, ALS := .al_sorted(AL)]
rec_pool <- .undup(rec_pool)
rec_p <- .undup(rec_meta[, .(CHR, BP, ALS = .al_sorted(AL), P_rec = P)])

.rec_lookup <- function(s, label) {
  x <- merge(merge(s, rec_pool, by = .keys, all.x = TRUE), rec_p, by = .keys, all.x = TRUE)
  ref <- tstrsplit(x$AL, ">", fixed = TRUE)[[1]]
  x[, B_rec := fifelse(RISK == ref, B_REF, -B_REF)]     # recurrence log HR per occurrence risk allele
  x[, `:=`(set = label, threshold = 0.05 / .N,
           testable = is.finite(B_occ) & is.finite(B_rec) & !is.na(P_rec))]
  x[, same_dir := testable & B_rec > 0]
  # what the occurrence risk allele does to recurrence: higher or lower hazard
  x[, rec_risk := fifelse(!testable, NA_character_, fifelse(B_rec > 0, "higher", "lower"))]
  x[, shared := testable & same_dir & P_rec < threshold]
  x[order(P_occ)]
}
NEWMA_REC <- rbindlist(Map(.rec_lookup, OCC_SETS, names(OCC_SETS)))

# Weighted test: IVW regression through the origin of B_rec on B_occ, weights B_occ^2 / SE_rec^2; SE scaled by
# sqrt(residual dispersion) when it exceeds 1.
.ivw_test <- function(t) {
  t <- t[testable == TRUE]
  w   <- t$B_occ^2 / t$SE_rec^2
  b   <- sum(t$B_occ * t$B_rec / t$SE_rec^2) / sum(w)
  phi <- sum((t$B_rec - b * t$B_occ)^2 / t$SE_rec^2) / (nrow(t) - 1)
  se  <- sqrt(1 / sum(w)) * max(1, sqrt(phi))
  data.table(loci = nrow(t), slope = b, se = se, lo = b - 1.96 * se, hi = b + 1.96 * se,
             p_weighted = 2 * pnorm(-abs(b / se)), dispersion = phi,
             same_dir = sum(t$same_dir), p_sign = binom.test(sum(t$same_dir), nrow(t))$p.value,
             bonferroni_hits = sum(t$shared))
}
NEWMA_REC_TEST <- NEWMA_REC[, c(list(looked_up = .N), .ivw_test(.SD)), by = set]
NEWMA_REC_TEST[, HR_per_doubled_odds := exp(slope * log(2))]
# Sensitivity: without the UMOD locus, so the weighted test is not carried by a single locus.
NEWMA_REC_NOUMOD <- NEWMA_REC[!(CHR == CHR16$CHR & abs(BP - CHR16$BP) < LOCUS_KB * 1000),
                              c(list(looked_up = .N), .ivw_test(.SD)), by = set]
