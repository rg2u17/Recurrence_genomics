# coloc.abf (single causal variant per trait) in the SLC30A10 region (rs4846607 +/- 250 kb, GRCh38; the window of
# the UMOD follow-up and of the MR and SuSiE steps): every pair among serum calcium, whole-blood manganese, stone
# occurrence (EUR cohorts and the leave-AoU-out meta) and stone recurrence (AoU pooled and EUR SPARE). Default priors (p12 = 1e-5) plus
# p12 = 5e-6 as a sensitivity. Variants matched on position + allele set; coloc uses beta and varbeta.
# Inputs (DIR_SLC): data_ours/ region files (00_extract_region.sh), data_public/GCST90468065.region.tsv,
# data_public/manganese.region.std.tsv (04_prep_manganese.py).
# Output: DIR_SLC/results/slc30a10_coloc_abf.csv.  Run from this folder: Rscript 08_coloc_abf_slc30a10.R
source("../config_local.R"); CODE_DIR <- getwd(); setwd(DIR_SLC)
suppressMessages({ library(data.table); library(coloc) })
LEAD <- 219919846L
key <- function(bp, a, b) paste(bp, pmin(a, b), pmax(a, b), sep = ":")
rd_occ <- function(f) { d <- fread(f); d[, .(key = key(POSITION, EA, NEA), bp = POSITION, beta = BETA, se = SE, maf = pmin(EAF, 1 - EAF), N)] }
TR <- list(
  calcium     = { d <- fread("data_public/GCST90468065.region.tsv")
                  list(d = d[, .(key = key(base_pair_location, effect_allele, other_allele), bp = base_pair_location, beta, se = standard_error,
                                 maf = pmin(effect_allele_frequency, 1 - effect_allele_frequency), N = n)], type = "quant",
                       label = "Serum calcium (UKB, Loya 2025)") },
  occ_ukb     = list(d = rd_occ("data_ours/occ_ukb_wgs_eur.region.tsv"), type = "cc", s = 0.03, label = "Occurrence, UKB WGS EUR"),
  occ_mvp     = list(d = rd_occ("data_ours/occ_mvp_eur.region.tsv"), type = "cc", s = 0.05, label = "Occurrence, MVP EUR"),
  occ_finngen = list(d = rd_occ("data_ours/occ_finngen_r12.region.tsv"), type = "cc", s = 0.03, label = "Occurrence, FinnGen R12"),
  occ_meta    = { d <- fread("data_ours/meta_occ_xaou_ivw_ldsc.region.tsv")
                  list(d = d[, .(key = key(POS, EA, NEA), bp = POS, beta = BETA, se = SE, maf = NA_real_, N)], type = "cc", s = 0.04,
                       label = "Occurrence, leave-AoU-out meta") },
  rec_pooled  = { d <- fread("data_ours/aou_spare_pooled_export.region.tsv")
                  list(d = d[, .(key = key(position, ref, alt), bp = position, beta, se, maf = pmin(eaf, 1 - eaf), N)], type = "cc", s = 0.49,
                       label = "Recurrence, AoU pooled SPARE") },
  rec_eur     = { d <- fread("data_ours/aou_spare_EUR.region.tsv")
                  list(d = d[, .(key = key(BP, A1, A2), bp = BP, beta = -log_HR_approx, se = log_HR_approx_SE, maf = pmin(MAF, 1 - MAF), N = 9000)],
                       type = "cc", s = 0.49, label = "Recurrence, AoU EUR SPARE") })
mn <- "data_public/manganese.region.std.tsv"       # written by 04_prep_manganese.py, if present
if (file.exists(mn)) { d <- fread(mn); TR$manganese <- list(d = d[, .(key = key(bp, ea, oa), bp, beta, se, maf = pmin(eaf, 1 - eaf), N)], type = "quant", label = d$label[1]) }
for (n in names(TR)) TR[[n]]$d <- unique(TR[[n]]$d[is.finite(beta) & is.finite(se) & se > 0 & abs(bp - LEAD) <= 250000L], by = "key")
ds <- function(t, keys) {
  d <- t$d[match(keys, key)]
  o <- list(beta = d$beta, varbeta = d$se^2, snp = keys, type = t$type, position = d$bp)
  if (t$type == "cc") o$s <- t$s else { o$N <- median(d$N, na.rm = TRUE); o$MAF <- d$maf }
  if (t$type == "quant" && anyNA(o$MAF)) o$sdY <- 1
  o
}
prs <- combn(names(TR), 2, simplify = FALSE)
prs <- Filter(function(p) !(all(grepl("^occ_", p)) || all(grepl("^rec_", p))), prs)
res <- rbindlist(lapply(prs, function(p) {
  keys <- intersect(TR[[p[1]]]$d$key, TR[[p[2]]]$d$key)
  rbindlist(lapply(c(1e-5, 5e-6), function(p12) {
    r <- suppressMessages(coloc.abf(ds(TR[[p[1]]], keys), ds(TR[[p[2]]], keys), p12 = p12))
    s <- r$summary; top <- r$results[which.max(r$results$SNP.PP.H4), ]
    data.table(trait1 = p[1], trait2 = p[2], p12, nsnps = s[["nsnps"]], H0 = s[["PP.H0.abf"]], H1 = s[["PP.H1.abf"]],
               H2 = s[["PP.H2.abf"]], H3 = s[["PP.H3.abf"]], H4 = s[["PP.H4.abf"]], top_shared = top$snp,
               top_PP = top$SNP.PP.H4, rs4846607_PP = r$results$SNP.PP.H4[grepl(paste0("^", LEAD, ":"), r$results$snp)][1])
  }))
}))
res[, H4_over_H3H4 := H4 / (H3 + H4)]
fwrite(res, "results/slc30a10_coloc_abf.csv")
print(res[p12 == 1e-5, .(trait1, trait2, nsnps, H3 = round(H3, 3), H4 = round(H4, 3), H4rel = round(H4_over_H3H4, 3), top_shared,
                         top_PP = round(top_PP, 3), rs4846607_PP = round(rs4846607_PP, 3))])
