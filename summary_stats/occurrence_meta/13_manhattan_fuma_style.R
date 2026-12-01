# =============================================================================
# 13_manhattan_fuma_style.R -- gene-labelled Manhattan of the PRIMARY occurrence GWAS (IVW, LDSC):
# one label per FUMA genomic risk locus, known = black / novel = green, inset QQ with lambda and the
# LDSC intercept, second inset IVW vs MR-MEGA.
# -----------------------------------------------------------------------------
# Plotting helpers and the hand-curated label lists come from R/report_helpers.R.
#   JOB = FUMA SNP2GENE folder in DIR_FUMA (default FUMA_job783288, the 12-cohort MR-MEGA job).
#     With 783288 its hand relabels (by that job's locus numbers) apply directly (interim figure).
#     With the IVW job (FUMA on fuma/new_meta_ivw_ldsc_fuma_grch38_6col.txt.gz), each relabel is carried
#     to the overlapping locus of the new job; the relabel file, the known/novel lists and the
#     published-locus rule (Lovegrove 2025, Cao 2025, GWAS Catalog; 250 kb) apply.
#   Needs the FUMA job folders FUMA_job783288 and FUMA_job786559 (earlier jobs whose locus numbers the
#   hand relabels refer to) besides JOB.
# Output (DIR_META): plots/primary_ivw_ldsc_12cohort_fuma_manhattan.png (+ _qq.png, + _fuma_manhattan.csv)
# Run from this folder: JOB=FUMA_job<NNNNNN> Rscript 13_manhattan_fuma_style.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
HERE <- getwd()
source(file.path(OM_DIR, "R", "report_helpers.R"))   # settings, Manhattan helpers, label lists
OUT <- file.path(HERE, "plots")

# Harmonised rsID map (unique rsIDs), used to place FUMA loci on GRCh38
.rs <- fread(file.path(NEWMA_DIR, "harmonised", "rsid_map.txt.gz"))
.rs <- .rs[!(duplicated(rsid) | duplicated(rsid, fromLast = TRUE))]

JOB <- Sys.getenv("JOB", "FUMA_job783288")
job <- file.path(FUMA_DIR, JOB); stopifnot(dir.exists(job))
interim <- JOB == "FUMA_job783288"
# A new job numbers its loci differently: each hand relabel of job 783288 is carried to the new
# locus that overlaps the old one (else the new lead within 250 kb on the same chromosome). The
# extra labels are peaks given by position, so they carry over as they are.
port_relabels <- function(job, from = "FUMA_job783288", labs = NM_RELABEL) {
  old <- .fuma_loci38(file.path(FUMA_DIR, from)); new <- .fuma_loci38(job)
  r <- data.table(old_locus = as.integer(names(labs)), label = unname(labs))[
    old, on = .(old_locus = GenomicLocus), nomatch = 0]
  r[, new_locus := sapply(seq_len(.N), function(i) {
    rl <- lo[i]; rh <- hi[i]; z <- new[CHR == r$CHR[i] & lo <= rh + 1 & hi >= rl - 1]
    if (!nrow(z)) z <- new[CHR == r$CHR[i] & abs(BP - r$BP[i]) < 250000]
    if (!nrow(z)) NA_integer_ else z[order(abs(BP - r$BP[i]))]$GenomicLocus[1] })]
  r[new, new_auto := i.fuma_nearest, on = .(new_locus = GenomicLocus)]
  cat(sprintf("Relabels carried from %s:\n", from)); print(r[, .(old_locus, new_locus, new_auto, label)])
  r <- r[!is.na(new_locus)]
  setNames(r$label, r$new_locus)
}
relabel <- if (interim) NM_RELABEL else port_relabels(job)
extra   <- NM_EXTRA
if (!interim) {
  # Names fixed by hand at loci whose lead differs between jobs (locus numbers of job 786559), carried by position
  # to later jobs; NA = unlabelled.
  R559 <- c("14" = "PTGS2", "83" = "FAM120A", "106" = "RNASEH2C", "150" = "INTS2",
            "24" = "ARPC2", "30" = "SETD2", "26" = NA)
  if (JOB != "FUMA_job786559") R559 <- port_relabels(job, "FUMA_job786559", R559)
  relabel[names(R559)] <- unname(R559)
  # Hand-placed peaks: FAM118A labelled; HCRTR2 (6:55.17 Mb, single peak near the threshold) unlabelled
  extra <- rbind(extra, data.table(CHR = c(22L, 6L), BP = c(45327815L, 55168400L),
                                   label = c("FAM118A", NA_character_))[, `:=`(lo = BP, hi = BP)])
  # The chr3:14.6 Mb peak (RHBDF1P1*) is unlabelled.
  extra[CHR == 3L & BP == 14602311L, label := NA_character_]

  # Published names: a labelled locus within MH_SET$known_kb of a published kidney-stone signal takes
  # that study's gene name -- Lovegrove 2025 first, then Cao 2025, then the GWAS Catalog's reported
  # gene; several signals of the chosen study in the window are joined with "/", nearest first.
  # By position, so it survives FUMA renumbering its loci. Unlabelled-on-purpose loci stay unlabelled.
  # Exception: the chr3:48.6 Mb locus keeps SETD2 (Lovegrove: COL7A1).
  pub <- .pub_ksd_loci(job)
  pub[, gene := gsub("\\*", "", gene)]
  pub[source == "Lovegrove 2025" & gene == "WNT5AA", gene := "WNT5A"]   # typos in their table
  pub[source == "Lovegrove 2025" & gene == "PHKD1", gene := "PKHD1"]
  pub[, tier := fifelse(source == "Lovegrove 2025", 1L, fifelse(source == "Cao 2025", 2L, 3L))]
  pub[tier == 3L, gene := sub("[,;/ ].*", "", trimws(gene))]
  pub <- pub[!is.na(gene) & nzchar(gene) & !gene %in% c("NR", "intergenic", "Intergenic")]
  pub_name <- function(c, b) {
    z <- pub[pub$CHR == c & abs(pub$BP - b) <= MH_SET$known_kb * 1000]
    if (!nrow(z)) return(NA_character_)
    z <- z[z$tier == min(z$tier)]; z <- z[order(abs(z$BP - b))]
    paste(unique(z$gene), collapse = "/")
  }
  keep_own <- function(c, b) c == 3L && abs(b - 48.6e6) < 2e5
  loc <- .fuma_loci38(job)
  for (i in seq_len(nrow(loc))) {
    k <- as.character(loc$GenomicLocus[i])
    if (k %in% names(relabel) && is.na(relabel[[k]])) next
    if (keep_own(loc$CHR[i], loc$BP[i])) next
    nm <- pub_name(loc$CHR[i], loc$BP[i]); if (!is.na(nm)) relabel[k] <- nm
  }
  for (i in which(!is.na(extra$label))) {
    nm <- pub_name(extra$CHR[i], extra$BP[i]); if (!is.na(nm)) set(extra, i, "label", nm)
  }
}
# The IVW figure has many labelled loci, so it is drawn larger: 15 x 8.5 in (A3 landscape),
# same text size and style.
SIZE <- if (interim) MH_SET else modifyList(MH_SET, list(width = 15, height = 8.5))

d <- fread(file.path(HERE, "primary", "new_meta_ivw_ldsc.txt.gz"), select = c("CHR", "BP", "P"))[
  is.finite(P) & P > 0 & CHR %in% 1:22]
lam <- lambda_gc(d$P)
cat(sprintf("%s variants | lambda %.3f | FUMA job %s (%s)\n", fmt_n(nrow(d)), lam, JOB,
            if (interim) "interim: MR-MEGA job labels" else "IVW job"))
# QQ inset: lambda_GC plus the meta-level LDSC intercept (07_primary_ivw_ldsc.R) that the plotted
# p-values are already corrected for, so lambda is read as polygenicity, not confounding.
ps <- fread(file.path(HERE, "primary", "primary_summary.csv"))
lam_lab <- c(sprintf('lambda[GC] == "%.3f"', lam),
             sprintf('"LDSC intercept" == "%.3f (corrected)"', ps$meta_intercept))   # SE in the legend: too wide for the inset
cat("QQ inset:", lam_lab, sep = "\n  ")
# A hand-placed label is dropped when its peak is not genome-wide significant in this scan, or when a
# FUMA locus of this job within 250 kb already carries the same name. MHC kept.
if (!interim) {
  .loc <- .fuma_loci38(job)
  .loc[, final := fifelse(as.character(GenomicLocus) %in% names(relabel), relabel[as.character(GenomicLocus)], fuma_nearest)]
  .drop <- vapply(seq_len(nrow(extra)), function(i) {
    if (is.na(extra$label[i]) || (extra$CHR[i] == 6L && extra$BP[i] == 32619290L)) return(FALSE)
    z <- d[CHR == extra$CHR[i] & BP >= extra$lo[i] & BP <= extra$hi[i]]
    if (!nrow(z) || min(z$P) >= 5e-8) return(TRUE)
    any(.loc$CHR == extra$CHR[i] & abs(.loc$BP - extra$BP[i]) <= 250000 & .loc$final %in% extra$label[i])
  }, TRUE)
  if (any(.drop)) { cat("hand-placed labels dropped:\n"); print(extra[.drop]) }
  extra <- extra[!.drop]
}
IM <- .ivw_mrmega_data()   # cached in primary/ivw_vs_mrmega_binned.rds
fuma_manhattan(d, job, "primary_ivw_ldsc_12cohort", PAL$NEWMA, relabel = relabel, extra = extra,
               known = NM_KNOWN, novel = NM_NOVEL, lambda = lam_lab, qq_inset = TRUE, s = SIZE,
               # second inset: IVW vs MR-MEGA -log10 p, both on the per-cohort LDSC correction
               inset2 = .ivw_mrmega_plot(IM, inset = TRUE),
               inset2_key = sprintf("ivw-mrmega-1|%d|%.6f", IM$stats$n, IM$stats$intercept))
