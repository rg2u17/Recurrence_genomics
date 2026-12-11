# SuSiE-RSS fine-mapping and coloc.susie in the SLC30A10 region (rs4846607 +/- 250 kb, GRCh38), as the UMOD
# follow-up (../umod/08_rs77924615_followup.Rmd).
# LD: UK Biobank (PolyFun, ~337k British; 05_prep_ukb_ld_polyfun.py -> data_public/ukb_ld/) for the
# occurrence cohorts, the occurrence meta, serum calcium and manganese. For the AoU recurrence scans,
# in-sample AoU LD from aou/notebooks/16_slc30a10 section 3 (data_ours/slc30a10_ld_{eur,pooled}.*) when present,
# otherwise UKB LD (flagged in the output). LD shrunk by the estimated mismatch lambda; L = 5, coverage 0.95, min |r| purity 0.5; the residual variance is not
# estimated (summary statistics); kriging_rss flags allele/LD mismatches (|z| outliers).
# Outputs: DIR_SLC/results/slc30a10_susie_cs.csv, slc30a10_susie_kriging.csv, slc30a10_coloc_susie.csv
# Run from this folder: Rscript 09_susie_slc30a10.R
source("../config_local.R"); CODE_DIR <- getwd(); setwd(DIR_SLC)
suppressPackageStartupMessages({ library(data.table); library(susieR); library(coloc) })
LEAD <- 219919846L; WIN <- 250000L
key <- function(bp, a, b) paste(bp, pmin(a, b), pmax(a, b), sep = ":")
inwin <- function(d) d[abs(bp - LEAD) <= WIN]

read_ld <- function(stem) {
  pv <- fread(paste0(stem, ".pvar"), skip = "#CHROM"); setnames(pv, 1:5, c("chr", "bp", "id", "ref", "alt"))
  M <- matrix(readBin(paste0(stem, ".ld.bin"), "numeric", n = nrow(pv)^2, size = 4), nrow(pv), nrow(pv))
  tab <- pv[, .(key = key(bp, ref, alt), bp, alt, id)]
  ok <- !tab$key %in% tab$key[duplicated(tab$key)] & is.finite(diag(M))
  list(tab = tab[ok], M = M[ok, ok], stem = basename(stem))
}
LD <- list(ukb = read_ld("data_public/ukb_ld/ukb_ld_slc30a10_region"))
for (s in c("eur", "pooled")) if (file.exists(sprintf("data_ours/slc30a10_ld_%s.ld.bin", s))) LD[[paste0("aou_", s)]] <- read_ld(sprintf("data_ours/slc30a10_ld_%s", s))

rd_occ <- function(f) { d <- fread(f); inwin(d[, .(key = key(POSITION, EA, NEA), bp = POSITION, ea = EA, z = BETA / SE, se = SE, N)]) }
TR <- list(
  calcium = list(ld = "ukb", type = "quant", d = { d <- fread("data_public/GCST90468065.region.tsv")
    inwin(d[, .(key = key(base_pair_location, effect_allele, other_allele), bp = base_pair_location, ea = effect_allele, z = beta / standard_error, se = standard_error, N = n)]) }),
  # manganese: only variants in all three cohorts (METAL direction without "?"), so every z has the
  # same N; HUNT-only variants (n ~2.8k) mixed with the full meta break SuSiE-RSS
  manganese = list(ld = "ukb", type = "quant", d = { d <- fread("data_public/manganese.region.std.tsv")[!grepl("?", direction, fixed = TRUE)]
    inwin(d[, .(key = key(bp, ea, oa), bp, ea, z = beta / se, se, N)]) }),
  occ_meta = list(ld = "ukb", type = "cc", d = { d <- fread("data_ours/meta_occ_xaou_ivw_ldsc.region.tsv"); inwin(d[, .(key = key(POS, EA, NEA), bp = POS, ea = EA, z = BETA / SE, se = SE, N)]) }),
  occ_ukb = list(ld = "ukb", type = "cc", d = rd_occ("data_ours/occ_ukb_wgs_eur.region.tsv")),
  occ_mvp = list(ld = "ukb", type = "cc", d = rd_occ("data_ours/occ_mvp_eur.region.tsv")),
  occ_finngen = list(ld = "ukb", type = "cc", d = rd_occ("data_ours/occ_finngen_r12.region.tsv")),
  rec_pooled = list(ld = if ("aou_pooled" %in% names(LD)) "aou_pooled" else "ukb", type = "cc",
    d = { d <- fread("data_ours/aou_spare_pooled_export.region.tsv"); inwin(d[, .(key = key(position, ref, alt), bp = position, ea = alt, z = beta / se, se, N = 14906)]) }),
  rec_eur = list(ld = if ("aou_eur" %in% names(LD)) "aou_eur" else "ukb", type = "cc",
    d = { d <- fread("data_ours/aou_spare_EUR.region.tsv"); inwin(d[, .(key = key(BP, A1, A2), bp = BP, ea = A1, z = -log_HR_approx / log_HR_approx_SE, se = log_HR_approx_SE, N = 9000)]) }))

fits <- list(); cs_rows <- list(); kr_rows <- list()
for (t in names(TR)) {
  L0 <- LD[[TR[[t]]$ld]]; d <- unique(TR[[t]]$d[is.finite(z)], by = "key")
  d <- merge(L0$tab, d[, !"bp"], by = "key")[order(bp)]
  d[, zz := ifelse(ea == alt, z, -z)]
  R <- L0$M[match(d$key, L0$tab$key), match(d$key, L0$tab$key)]
  n <- median(d$N, na.rm = TRUE)
  kr <- tryCatch(kriging_rss(d$zz, R, n = n)$conditional_dist, error = function(e) NULL)
  if (!is.null(kr)) kr_rows[[t]] <- data.table(trait = t, ld = L0$stem, n_var = nrow(d), n_outlier = sum(kr$logLR > 2 & abs(kr$z) > 2),
                                              top_outliers = paste(head(d$bp[order(-kr$logLR)][kr$logLR[order(-kr$logLR)] > 2], 5), collapse = ";"))
  # LD mismatch: lambda (Zou et al. 2022) estimated from the z-scores, LD shrunk to (1 - lambda) R + lambda I,
  # as the UMOD follow-up (L = 5)
  lam <- tryCatch(estimate_s_rss(d$zz, R, n = n), error = function(e) NA_real_)
  Rs <- if (is.finite(lam)) (1 - lam) * R + lam * diag(nrow(R)) else R
  if (!is.null(kr_rows[[t]])) kr_rows[[t]][, lambda := lam]
  f <- tryCatch(susie_rss(z = d$zz, R = Rs, n = n, L = 5, coverage = 0.95, min_abs_corr = 0.5,
                          estimate_residual_variance = FALSE, max_iter = 500), error = function(e) e)
  if (inherits(f, "error")) { cat(t, "SuSiE failed:", conditionMessage(f), "\n"); next }
  f$snp <- d$key; names(f$pip) <- d$key; colnames(f$alpha) <- d$key; colnames(f$lbf_variable) <- d$key
  fits[[t]] <- f
  cs <- f$sets$cs
  if (length(cs)) for (k in names(cs)) {
    i <- cs[[k]]; top <- i[which.max(f$pip[i])]
    cs_rows[[length(cs_rows) + 1]] <- data.table(trait = t, ld = L0$stem, cs = k, size = length(i),
      purity_min_abs_r = f$sets$purity[k, "min.abs.corr"], lead_bp = d$bp[top], lead_id = d$id[top], lead_pip = f$pip[top],
      lead_z = d$zz[top], lambda = lam, contains_rs4846607 = LEAD %in% d$bp[i], pip_rs4846607 = if (LEAD %in% d$bp[i]) f$pip[d$bp == LEAD][1] else NA_real_,
      contains_rs6541114 = 219900937L %in% d$bp[i], contains_rs2795312 = 219956015L %in% d$bp[i],
      members = paste(d$bp[i][order(-f$pip[i])][1:min(15, length(i))], collapse = ";"))
  }
  else cs_rows[[length(cs_rows) + 1]] <- data.table(trait = t, ld = L0$stem, cs = "none")
}
cs_tab <- rbindlist(cs_rows, fill = TRUE); fwrite(cs_tab, "results/slc30a10_susie_cs.csv")
fwrite(rbindlist(kr_rows), "results/slc30a10_susie_kriging.csv")
print(cs_tab[, .(trait, ld, cs, size, purity = round(purity_min_abs_r, 2), lead_bp, lead_id, lead_pip = round(lead_pip, 3),
                 has_rs4846607 = contains_rs4846607, pip_rs4846607 = round(pip_rs4846607, 3), has_Mn_lead = contains_rs6541114,
                 has_rs2795312 = contains_rs2795312)])
print(rbindlist(kr_rows))

# coloc.susie for every pair of traits with credible sets (stone x exposure, occurrence x recurrence)
prs <- combn(names(fits), 2, simplify = FALSE)
prs <- Filter(function(p) !(all(grepl("^occ_", p)) || all(grepl("^rec_", p))), prs)
co <- rbindlist(lapply(prs, function(p) {
  a <- fits[[p[1]]]; b <- fits[[p[2]]]
  if (!length(a$sets$cs) || !length(b$sets$cs)) return(NULL)
  r <- tryCatch(coloc.susie(a, b), error = function(e) NULL)
  if (is.null(r) || is.null(r$summary)) return(NULL)
  s <- as.data.table(r$summary); s[, `:=`(trait1 = p[1], trait2 = p[2])]
  s
}), fill = TRUE)
fwrite(co, "results/slc30a10_coloc_susie.csv")
if (nrow(co)) print(co[, .(trait1, trait2, idx1, idx2, hit1, hit2, H3 = round(PP.H3.abf, 3), H4 = round(PP.H4.abf, 3))])
