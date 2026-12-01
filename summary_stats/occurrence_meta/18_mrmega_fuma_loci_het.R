# =============================================================================
# 18_mrmega_fuma_loci_het.R -- heterogeneity at the FUMA genomic risk loci of the MR-MEGA sensitivity analysis
# -----------------------------------------------------------------------------
# FUMA SNP2GENE job MRMEGA_JOB = the 13-cohort MR-MEGA on LDSC-corrected inputs (17_fuma_mrmega_ldsc.R;
# 1000G Phase 3 ALL; r2 0.6 / 0.1; loci merged within 250 kb; MHC excluded). For each FUMA locus lead:
#   - matched to primary/new_meta_ivw_ldsc.txt.gz by chromosome and p (FUMA p == P_mrmega, relative difference < 1e-6)
#   - I2 and Cochran's Q across the cohorts carrying it, from the LDSC-corrected cohort inputs (ldsc_gc/inputs)
#   - MR-MEGA's ancestry-correlated and residual heterogeneity p (from the meta)
#   - label: the primary labelled Manhattan's name within 250 kb of the locus span (13_manhattan_fuma_style.R,
#     primary FUMA job IVW_JOB); otherwise FUMA's nearest gene of the lead (ANNOVAR), flagged
#   - overlap with the primary IVW + LDSC FUMA loci (job IVW_JOB; hg19 spans overlap)
# Output (DIR_META): sensitivity/mrmega_fuma790545_loci_heterogeneity.csv (read by 19_mrmega_het_table.R).
# Run from this folder: MRMEGA_JOB=<id> IVW_JOB=<id> Rscript 18_mrmega_fuma_loci_het.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table)); setDTthreads(8)
FUMA <- DIR_FUMA
JOB <- Sys.getenv("MRMEGA_JOB", "790545"); IVW_JOB <- Sys.getenv("IVW_JOB", "790327")
S2G <- file.path(FUMA, paste0("FUMA_job", JOB)); stopifnot(dir.exists(S2G))
loci <- fread(file.path(S2G, "GenomicRiskLoci.txt"))
cat(sprintf("FUMA job %s: %d genomic risk loci\n", JOB, nrow(loci)))

# ---- 1. leads matched to the meta ----
d <- fread(cmd = "gzcat primary/new_meta_ivw_ldsc.txt.gz",
           select = c("MARKERNAME", "rsid", "CHR", "BP", "A1", "A2", "K", "P", "P_mrmega", "P_anc_het", "P_res_het"))
d <- d[is.finite(P_mrmega) & P_mrmega < 5e-8]   # every FUMA lead is genome-wide significant
# match on chromosome + p (FUMA's rsID can differ from the meta's); rsID breaks ties between variants with equal p
L <- loci[, .(locus = GenomicLocus, fuma_rsid = rsID, chr, pos_hg19 = pos, p_fuma = p, start_hg19 = start, end_hg19 = end,
              nIndSigSNPs, nLeadSNPs)]
L <- rbindlist(lapply(seq_len(nrow(L)), function(i) {
  z <- d[CHR == L$chr[i] & abs(P_mrmega / L$p_fuma[i] - 1) < 1e-6]
  if (nrow(z) > 1) z <- z[order(rsid != L$fuma_rsid[i])][1]
  if (!nrow(z)) return(cbind(L[i], d[0][1]))
  cbind(L[i], z) }), fill = TRUE)
stopifnot(!anyDuplicated(L$locus), nrow(L) == nrow(loci), all(!is.na(L$MARKERNAME)))
cat(sprintf("every FUMA lead matched to the meta by chromosome and P_mrmega (rsID differs at %d)\n", sum(L$rsid != L$fuma_rsid, na.rm = TRUE)))
rm(d); invisible(gc())

# ---- 2. I2 and Cochran's Q from the LDSC-corrected cohort inputs ----
ids <- tempfile(); writeLines(L$MARKERNAME, ids)
AWK <- sprintf("awk 'NR==FNR{k[$1];next} ($1 in k)' '%s' -", ids)
coh <- rbindlist(lapply(list.files("ldsc_gc/inputs", pattern = "txt.gz$", full.names = TRUE), function(f) {
  z <- fread(cmd = sprintf("gzip -dc '%s' | %s || true", f, AWK), header = FALSE,
             col.names = c("MARKERNAME", "EA", "NEA", "EAF", "N", "BETA", "SE", "CHROMOSOME", "POSITION"))
  if (!nrow(z)) return(NULL); a1 <- tstrsplit(z$MARKERNAME, ":", fixed = TRUE)[[3]]
  z[, .(MARKERNAME, cohort = sub(".txt.gz", "", basename(f)), beta = fifelse(EA != a1, -BETA, BETA), se = SE)] }))
het <- coh[, { w <- 1 / se^2; b <- sum(w * beta) / sum(w); Q <- sum(w * (beta - b)^2); df <- .N - 1
  .(k = .N, Q_p = if (df > 0) pchisq(Q, df, lower.tail = FALSE) else NA_real_, I2 = if (df > 0) max(0, (Q - df) / Q) else NA_real_) },
  by = MARKERNAME]
L <- het[L, on = "MARKERNAME"]; stopifnot(all(L$k == L$K))

# ---- 3. labels: primary Manhattan name, else FUMA nearest gene ----
m <- fread("plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv")[!is.na(label) & label != ""]
# GRCh38 span of each MR-MEGA locus from its candidate SNPs (snps.txt is hg19; use the meta's GRCh38 BP of the lead
# +/- the hg19 half-widths, which is exact enough for a 250 kb window match)
L[, `:=`(lo38 = BP - (pos_hg19 - start_hg19), hi38 = BP + (end_hg19 - pos_hg19))]
L[, manhattan_label := vapply(seq_len(.N), function(i) {
  z <- m[CHR == L$CHR[i] & hi + 250000 >= L$lo38[i] & lo - 250000 <= L$hi38[i]]
  if (!nrow(z)) return(NA_character_)
  paste(unique(z[order(abs(BP - L$BP[i]))]$label), collapse = "/") }, "")]
snps <- fread(file.path(S2G, "snps.txt"), select = c("rsID", "nearestGene"))
L[, fuma_nearest_gene := snps$nearestGene[match(fuma_rsid, snps$rsID)]]
L[, label := fifelse(is.na(manhattan_label), sub(":.*", "", fuma_nearest_gene), manhattan_label)]
L[, label_source := fifelse(is.na(manhattan_label), "FUMA nearest gene", "primary Manhattan")]

# ---- 4. overlap with the primary IVW + LDSC FUMA loci ----
iv <- fread(file.path(FUMA, paste0("FUMA_job", IVW_JOB), "GenomicRiskLoci.txt"))
L[, ivw_locus := vapply(seq_len(.N), function(i) {
  z <- iv[chr == L$chr[i] & start <= L$end_hg19[i] & end >= L$start_hg19[i]]
  if (nrow(z)) paste(z$GenomicLocus, collapse = ";") else NA_character_ }, "")]

B <- 0.05 / nrow(L)
cat(sprintf(paste0("Bonferroni 0.05/%d = %.3g | median I2 %.0f%% (IQR %.0f-%.0f) | I2 > 50%%: %d | Q p < B: %d | ",
                   "anc p < B: %d | res p < B: %d | any of the three: %d | overlap an IVW locus: %d of %d (IVW loci: %d)\n"),
            nrow(L), B, 100 * median(L$I2), 100 * quantile(L$I2, .25), 100 * quantile(L$I2, .75), sum(L$I2 > .5),
            sum(L$Q_p < B), sum(L$P_anc_het < B), sum(L$P_res_het < B),
            sum(L$Q_p < B | L$P_anc_het < B | L$P_res_het < B), sum(!is.na(L$ivw_locus)), nrow(L), nrow(iv)))
setcolorder(L, c("locus", "rsid", "MARKERNAME", "CHR", "BP", "label", "label_source", "K", "k", "I2", "Q_p",
                 "P_anc_het", "P_res_het", "P_mrmega", "P", "ivw_locus"))
fwrite(L[order(locus)], "sensitivity/mrmega_fuma790545_loci_heterogeneity.csv")
print(L[Q_p < B | P_anc_het < B | P_res_het < B][order(CHR, BP),
        .(locus, rsid, CHR, BP, label, label_source, K, I2 = round(100 * I2), Q_p = signif(Q_p, 2), anc = signif(P_anc_het, 2),
          res = signif(P_res_het, 2), P_mrmega = signif(P_mrmega, 2), P_ivw = signif(P, 2), ivw_locus)])
cat("wrote sensitivity/mrmega_fuma790545_loci_heterogeneity.csv\n")
