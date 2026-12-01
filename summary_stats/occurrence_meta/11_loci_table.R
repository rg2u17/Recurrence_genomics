# =============================================================================
# 11_loci_table.R -- supplementary loci table for the PRIMARY occurrence GWAS (IVW, LDSC intercept)
# -----------------------------------------------------------------------------
# One row per lead variant (lead variants > 500 kb apart; primary/loci_primary.csv), with:
#   * the primary IVW result (effect allele = A1 of MARKERNAME) as beta and OR (95% CI);
#   * EAF (N-weighted over the cohorts carrying the variant), N, cohort count and per-cohort direction;
#   * cohort heterogeneity (Cochran's Q p, I2) from the LDSC-corrected cohort inputs the primary used;
#   * MR-MEGA (LDSC-corrected inputs, no output GC): association p, ancestry-correlated and residual
#     heterogeneity p; a lead MR-MEGA could not test (too few cohorts) is "not testable";
#   * the lead's p and recovery (GW variant within 500 kb) in each sensitivity analysis (09);
#   * nearest protein-coding gene (Ensembl v86, +/- 500 kb; chr16 = UMOD, MHC = MHC) and known/novel:
#     a Cao 2025 lead, Lovegrove 2025 signal or GWAS Catalog kidney-stone SNP within 250 kb, or a gene on
#     the known list (NM_KNOWN); NM_NOVEL labels stay novel.
# Needs the FUMA SNP2GENE job of the primary GWAS in DIR_FUMA (env JOB, folder name; its GWAS Catalog file).
# Outputs (DIR_META): primary/supp_table_occurrence_loci.csv (the table), primary/supp_table_occurrence_loci_by_cohort.csv
#          (long: lead x cohort beta/SE/EAF/N), primary/supp_table_occurrence_loci_dictionary.csv
# Run from this folder: Rscript 11_loci_table.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
source(file.path(OM_DIR, "R", "report_helpers.R"))   # settings, gene lookup, published loci, label lists
.rs <- fread(file.path(NEWMA_DIR, "harmonised", "rsid_map.txt.gz"))
.rs <- .rs[!(duplicated(rsid) | duplicated(rsid, fromLast = TRUE))]
pub <- .pub_ksd_loci(file.path(FUMA_DIR, Sys.getenv("JOB", "FUMA_job790327")))   # GWAS Catalog file of the primary IVW GWAS FUMA job

loci <- fread("primary/loci_primary.csv")[order(CHR, BP)]
loci[, locus := .I]
ids <- tempfile(); writeLines(loci$MARKERNAME, ids)   # extract the leads rather than load the full file
# exact match on column 1 (MARKERNAME) with awk
AWK_IDS <- "awk 'NR==FNR{k[$1];next} ($1 in k)' '%s' -"
full <- fread(cmd = sprintf("gzip -dc primary/new_meta_ivw_ldsc.txt.gz | %s", sprintf(AWK_IDS, ids)), header = FALSE,
              col.names = c("MARKERNAME", "rsid", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N", "K",
                            "P_mrmega", "P_anc_het", "P_res_het"))[MARKERNAME %in% loci$MARKERNAME]
stopifnot(nrow(full) == nrow(loci))
loci <- full[loci[, .(MARKERNAME, locus)], on = "MARKERNAME"]

# ---- per-cohort results at each lead (LDSC-corrected inputs, aligned to A1) ----------------------
COHORTS <- c(aou_afr = "AoU AFR", aou_amr = "AoU AMR", aou_eas = "AoU EAS", aou_eur = "AoU EUR",
             aou_mid = "AoU MID", aou_sas = "AoU SAS", bbj_eas = "BBJ", ckb_eas = "CKB", finngen_r12 = "FinnGen",
             mvp_afr = "MVP AFR", mvp_eur = "MVP EUR", mvp_his = "MVP HIS", ukb_wgs_eur = "UKB")
coh <- rbindlist(lapply(names(COHORTS), function(k) {
  f <- file.path("ldsc_gc", "inputs", paste0(k, ".txt.gz"))
  d <- fread(cmd = sprintf("gzip -dc '%s' | %s || true", f, sprintf(AWK_IDS, ids)), header = FALSE,
             col.names = c("MARKERNAME", "EA", "NEA", "EAF", "N", "BETA", "SE", "CHROMOSOME", "POSITION"))
  if (!nrow(d)) return(NULL)
  d <- d[MARKERNAME %in% loci$MARKERNAME]
  a1 <- tstrsplit(d$MARKERNAME, ":", fixed = TRUE)[[3]]
  d[, `:=`(flip = EA != a1)]
  d[, .(MARKERNAME, cohort = COHORTS[[k]], beta = fifelse(flip, -BETA, BETA), se = SE,
        eaf = fifelse(flip, 1 - EAF, EAF), n = N)]
}))
coh[, cohort := factor(cohort, levels = COHORTS)]
het <- coh[, {
  w <- 1 / se^2; b <- sum(w * beta) / sum(w); Q <- sum(w * (beta - b)^2); df <- .N - 1
  .(eaf = sum(eaf * n) / sum(n), n_check = sum(n), k_check = .N,
    q_p = if (df > 0) pchisq(Q, df, lower.tail = FALSE) else NA_real_,
    i2 = if (df > 0) max(0, (Q - df) / Q) else NA_real_,
    direction = paste(vapply(COHORTS, function(cn) {
      x <- beta[cohort == cn]; if (!length(x)) "?" else if (x > 0) "+" else "-" }, ""), collapse = ""))
}, by = MARKERNAME]
loci <- het[loci, on = "MARKERNAME"]
stopifnot(all(loci$k_check == loci$K))

# ---- sensitivity analyses (09_sensitivity_occurrence.R; same lead variants) ---------------------
sens <- fread("sensitivity/occurrence_primary_loci_by_analysis.csv")
S <- c(S1_ivw_lambda = "ivw_lambdagc", S2_mrmega_ldsc = "mrmega_ldsc", S3_mrmega_lambda = "mrmega_lambdagc",
       S4_leave_aou_out = "leave_aou_out", S5_leave_ukb_out = "leave_ukb_out")
sx <- sens[, c("SNP", paste0("p_", names(S)), paste0("recovered_", names(S))), with = FALSE]
setnames(sx, c("MARKERNAME", paste0("p_", S), paste0("gw_within_500kb_", S)))
loci <- sx[loci, on = "MARKERNAME"]

# ---- gene, known / novel --------------------------------------------------------------------------
loci[, nearest_gene := mapply(.nearest, CHR, BP)]
loci[is.na(nearest_gene), nearest_gene := sprintf("chr%d:%.1fM", CHR, BP / 1e6)]
loci[CHR == CHR16$CHR & abs(BP - CHR16$BP) < 5e5, nearest_gene := "UMOD"]
loci[CHR == 6 & BP >= MHC38[1] & BP <= MHC38[2], nearest_gene := "MHC"]
loci[, known_by := .known_by(nearest_gene, CHR, BP, NM_KNOWN, NM_NOVEL, pub, kb = 250)]
loci[, nearest_published := mapply(function(c, b) {
  p <- pub[CHR == c][, d := abs(BP - b)][order(d)]
  if (!nrow(p) || p$d[1] > 1e6) NA_character_ else sprintf("%s (%s; %d kb)", p$rsid[1], p$source[1], round(p$d[1] / 1e3))
}, CHR, BP)]

# ---- assemble ---------------------------------------------------------------------------------------
NT <- nrow(loci); z <- qnorm(0.975)
sig3 <- function(x) ifelse(is.na(x), NA_character_, formatC(x, digits = 3, format = "g"))
mm_tested <- !is.na(loci$P_mrmega)
out <- loci[, .(
  locus, rsid, chr = CHR, pos_grch38 = BP, variant_id = MARKERNAME, nearest_gene,
  status = fifelse(is.na(known_by), "novel", "known"), known_by, nearest_published_ksd_snp = nearest_published,
  effect_allele = A1, other_allele = A2, eaf = round(eaf, 4),
  beta = round(BETA, 4), se = round(SE, 4),
  or = round(exp(BETA), 3), or_lower = round(exp(BETA - z * SE), 3), or_upper = round(exp(BETA + z * SE), 3),
  or_95ci = sprintf("%.2f (%.2f-%.2f)", exp(BETA), exp(BETA - z * SE), exp(BETA + z * SE)),
  p = sig3(P), n = N, n_cohorts = K, direction,
  i2_pct = round(100 * i2), het_q_p = sig3(q_p), cohort_het = fifelse(!is.na(i2) & i2 > 0.5, "I2 > 50%", ""),
  mrmega_p = fifelse(mm_tested, sig3(P_mrmega), "not testable"),
  mrmega_ancestry_het_p = fifelse(mm_tested, sig3(P_anc_het), "not testable"),
  mrmega_residual_het_p = fifelse(mm_tested, sig3(P_res_het), "not testable"),
  ancestry_het = fifelse(mm_tested & P_anc_het < 0.05 / NT, sprintf("p < 0.05/%d", NT), ""),
  p_ivw_lambdagc = sig3(p_ivw_lambdagc), gw_ivw_lambdagc = gw_within_500kb_ivw_lambdagc,
  p_mrmega_ldsc = sig3(p_mrmega_ldsc), gw_mrmega_ldsc = gw_within_500kb_mrmega_ldsc,
  p_mrmega_lambdagc = sig3(p_mrmega_lambdagc), gw_mrmega_lambdagc = gw_within_500kb_mrmega_lambdagc,
  p_leave_aou_out = sig3(p_leave_aou_out), gw_leave_aou_out = gw_within_500kb_leave_aou_out,
  p_leave_ukb_out = sig3(p_leave_ukb_out), gw_leave_ukb_out = gw_within_500kb_leave_ukb_out)]
out[is.na(rsid), rsid := ""]; out[is.na(known_by), known_by := ""]; out[is.na(nearest_published_ksd_snp), nearest_published_ksd_snp := ""]
fwrite(out, "primary/supp_table_occurrence_loci.csv", na = "")

coh_out <- coh[loci[, .(MARKERNAME, locus, rsid, nearest_gene)], on = "MARKERNAME"][order(locus, cohort)][
  , .(locus, rsid, nearest_gene, variant_id = MARKERNAME, cohort, beta = round(beta, 4), se = round(se, 4),
      or = round(exp(beta), 3), eaf = round(eaf, 4), n)]
fwrite(coh_out, "primary/supp_table_occurrence_loci_by_cohort.csv", na = "")

dict <- data.table(column = names(out), description = c(
  "Locus number (ordered by chromosome and position)", "rsID of the lead variant (blank: none in the map)",
  "Chromosome", "Position (GRCh38)", "Variant ID chr:pos:A1:A2", "Nearest protein-coding gene within 500 kb (Ensembl v86); UMOD and MHC by convention",
  "known / novel (provisional until the IVW FUMA job)", "Why known: a listed known gene, or the published source within 250 kb",
  "Nearest published kidney-stone SNP within 1 Mb (Cao 2025 or GWAS Catalog), with distance",
  "Effect allele", "Other allele", "Effect allele frequency, N-weighted over cohorts carrying the variant",
  "IVW log odds ratio per effect allele (LDSC-corrected)", "Standard error (per-cohort and meta-level LDSC intercept applied)",
  "Odds ratio", "OR lower 95% CI", "OR upper 95% CI", "OR (95% CI) formatted",
  "IVW p (primary)", "Total N (cases + controls) over cohorts carrying the variant", "Number of cohorts carrying the variant",
  sprintf("Direction of effect per cohort (+, -, ? = absent), order: %s", paste(COHORTS, collapse = ", ")),
  "I2 across cohorts (%), LDSC-corrected cohort inputs", "Cochran's Q p", "Flag: I2 > 50%",
  "MR-MEGA association p (LDSC-corrected inputs, no output GC); not testable = present in too few cohorts",
  "MR-MEGA ancestry-correlated heterogeneity p", "MR-MEGA residual heterogeneity p",
  sprintf("Flag: ancestry-correlated heterogeneity p < 0.05/%d", NT),
  "Lead p, IVW with lambda GC", "GW-significant variant within 500 kb, IVW lambda GC",
  "Lead p, MR-MEGA LDSC", "GW-significant variant within 500 kb, MR-MEGA LDSC",
  "Lead p, MR-MEGA lambda GC in and out (earlier primary)", "GW-significant variant within 500 kb, MR-MEGA lambda GC",
  "Lead p, IVW LDSC leaving AoU out", "GW-significant variant within 500 kb, leave AoU out",
  "Lead p, IVW LDSC leaving UK Biobank out", "GW-significant variant within 500 kb, leave UKB out"))
fwrite(dict, "primary/supp_table_occurrence_loci_dictionary.csv")

cat(sprintf("%d loci | known %d, novel %d | I2 > 50%%: %d | MR-MEGA not testable: %d | ancestry het p < 0.05/%d: %d | residual het p < 0.05/%d: %d\n",
            NT, sum(out$status == "known"), sum(out$status == "novel"), sum(out$cohort_het != ""),
            sum(!mm_tested), NT, sum(out$ancestry_het != ""), NT, sum(mm_tested & loci$P_res_het < 0.05 / NT)))
print(out[ancestry_het != "", .(locus, rsid, nearest_gene, or_95ci, p, i2_pct, mrmega_ancestry_het_p, direction)])
