# Recurrence look-up table: each suggestive locus of the All of Us recurrence scan (pooled SPARE, p < 1e-5, distance-
# clumped +/- 250 kb), scored on the number of suggestive variants in its window, nominal significance in each
# per-ancestry SPARE scan, a monogenic stone-disease gene in the window, and the lead's p-value in the All of Us and
# UK Biobank occurrence scans (Bonferroni 0.05/n over the loci). Inputs: DIR_AOU_GWAS (pooled, per-ancestry SPARE and
# occurrence MR-MEGA), DIR_UKB_GWAS/plink_wgs_ksd_no_ksd_gwas.txt, reference/stone_genes_monogenic.csv.
# Output: DIR_FIGURES/gwas/spare_suggestive_loci.csv. Run from summary_stats/reporting/: Rscript table_spare_suggestive_loci.R
source("R/gwas_helpers.R")

SCANS <- list()
SCANS[["UKB | occurrence | EUR"]] <- read_ukb()
SCANS[["AoU | occurrence | meta"]] <- read_meta("ksd")
for (a in AOU_SPARE_ANC) SCANS[[sprintf("AoU | recurrence | %s", a)]] <- read_spare_anc(a)
SCANS[["AoU | recurrence | meta"]] <- read_meta("spare_pooled")   # pooled SPARE = the recurrence meta
SCANS <- Filter(Negate(is.null), SCANS)
# Keyed on (CHR, BP): the look-ups subset these tables repeatedly, and a key turns each subset into a binary search.
invisible(lapply(SCANS, function(d) setkey(d, CHR, BP)))
rec <- SCANS[["AoU | recurrence | meta"]]

# Curated panel of monogenic (inherited) stone-disease genes: disorder, gene, inheritance, phenotype MIM, Genomics
# England RAG rating. Monogenic only -- it contains no common-variant GWAS loci by design.
MONO <- fread(file.path(REF_DIR, "stone_genes_monogenic.csv"),
              colClasses = "character")
MONO_GENES  <- sort(unique(MONO$gene))
MONO_RATING <- tapply(MONO$gel_rating, MONO$gene, function(x) paste(unique(x), collapse = "/"))

sp_meta <- rec
if (!is.null(sp_meta)) {
  SUGG <- clump(sp_meta, P_SUGG)
  anc_sp <- setNames(lapply(AOU_SPARE_ANC, function(a) SCANS[[sprintf("AoU | recurrence | %s", a)]]),
                     AOU_SPARE_ANC)
  occ_aou <- SCANS[["AoU | occurrence | meta"]]; occ_ukb <- SCANS[["UKB | occurrence | EUR"]]
  # The lead variant itself -- same position, same REF>ALT. Not a window
  # minimum: the minimum of ~1-2k p-values is below 0.05 almost everywhere.
  .lead_p <- function(d, r) {
    if (is.null(d)) return(NA_real_)
    e <- d[.(r$CHR, r$BP), on = .(CHR, BP), nomatch = NULL][AL == r$AL]
    if (nrow(e) == 1) e$P else NA_real_     # absent, or duplicated and ambiguous
  }
  OCC_BONF <- 0.05 / nrow(SUGG)

  sugg <- rbindlist(lapply(seq_len(nrow(SUGG)), function(i) {
    r <- SUGG[i]; lo <- r$BP - LOCUS_KB*1000; hi <- r$BP + LOCUS_KB*1000
    w  <- sp_meta[CHR == r$CHR & BP >= lo & BP <= hi]
    ap <- vapply(anc_sp, .lead_p, numeric(1), r = r)
    gl <- genes_window(r$CHR, lo, hi, r$BP)
    hit <- intersect(gl, MONO_GENES)
    c(list(CHR = r$CHR, BP = r$BP, AL = r$AL, spare_P = r$P,
           n_sugg = sum(w$P < P_SUGG), n_anc_05 = sum(ap < 0.05, na.rm = TRUE)),
      as.list(setNames(ap, paste0("P_", names(ap)))),
      list(aou_occ_P = .lead_p(occ_aou, r), ukb_occ_P = .lead_p(occ_ukb, r),
           genes = paste(head(gl, 4), collapse = ","), n_genes = length(gl),
           mono_gene = if (length(hit)) paste(sprintf("%s (%s)", hit, MONO_RATING[hit]), collapse = ", ") else "",
           known = length(hit) > 0))
  }))
  setorder(sugg, spare_P)
  fwrite(sugg, file.path(OUT, "spare_suggestive_loci.csv"))
  cat(sprintf("%d independent loci at p < %.0e (%d genome-wide)\n",
              nrow(sugg), P_SUGG, sum(sugg$spare_P < P_SIG)))
  cat(sprintf("  singletons (n_sugg = 1)            : %d\n", sum(sugg$n_sugg == 1)))
  cat(sprintf("  nominal (p<0.05) in >=3 ancestries : %d\n", sum(sugg$n_anc_05 >= 3)))
  cat(sprintf("  containing a monogenic stone gene  : %d (panel of %d genes; all genes in each window checked)\n",
              sum(sugg$known), length(MONO_GENES)))
  cat(sprintf("  lead assoc. with occurrence p<%.1e: AoU %d, UKB %d (absent from UKB: %d)\n",
              OCC_BONF, sum(sugg$aou_occ_P < OCC_BONF, na.rm = TRUE),
              sum(sugg$ukb_occ_P < OCC_BONF, na.rm = TRUE), sum(is.na(sugg$ukb_occ_P))))
}
