# Systematic competing-signal search at SLC30A10 from the GWAS Catalog, mirroring the UMOD framework
# (../umod/08_rs77924615_followup.Rmd, chunk competing_signals).
# 1. Genome-wide significant Catalog associations in the window for the listed trait groups
#    (13_parse_gwas_catalog_region.py) are assigned to a SuSiE credible set if r2 >= 0.8 with any member
#    (UK Biobank LD; credible sets of every trait in results/slc30a10_susie_cs.csv).
# 2. Catalog variants captured by no credible set are clumped at r2 > 0.1 (most significant first); each
#    clump lead is a further competing signal ("GWAS Catalog only").
# 3. Every competing signal (credible-set leads not containing rs4846607, the listed regional variants
#    and the Catalog-only leads) is tested against rs4846607 as at UMOD: r2 > 0.1 -> joint conditional
#    analysis of the summary statistics (z of rs4846607 given all of them); r2 <= 0.1 -> direct comparison
#    of marginal z. Each trait uses its own LD (UK Biobank; in-sample AoU LD for the recurrence scans).
# Outputs: DIR_SLC/results/slc30a10_gwas_catalog_assigned.csv, slc30a10_competing_signals.csv,
#          slc30a10_conditional_joint.csv
# Run from this folder: Rscript 14_catalog_competing_slc30a10.R
src <- readLines("09_susie_slc30a10.R")
eval(parse(text = src[1:(grep("^fits <- list\\(\\)", src) - 1)]))      # LD, TR, key(), LEAD; also setwd(DIR_SLC)
U <- LD$ukb; ui <- function(ids) match(ids, U$tab$id)
r2u <- function(a, b) U$M[a, b, drop = FALSE]^2
lead_u <- which(U$tab$bp == LEAD)[1]

# ---- 1. credible sets (members by position -> UKB rows) ---------------------------------------
cs <- fread("results/slc30a10_susie_cs.csv")
cs[, name := sprintf("%s %s (%s)", trait, cs, lead_id)]
sets <- lapply(strsplit(cs$members, ";"), function(v) { i <- match(as.integer(v), U$tab$bp); i[!is.na(i)] })
names(sets) <- cs$name

cat_gw <- fread("data_public/gwas_catalog_slc30a10_region/associations_gw.tsv")
cat_v <- cat_gw[, .(p = min(p), traits = paste(sort(unique(unlist(strsplit(trait_group, "; ")))), collapse = "; "),
                    n_assoc = .N, n_papers = uniqueN(pubmed_id),
                    reported = paste(head(unique(reported_trait), 4), collapse = " | ")), by = .(id = rsid)]
cat_v[, i := ui(id)]
cat_v <- cat_v[!is.na(i)]
best <- t(vapply(cat_v$i, function(k) vapply(sets, function(s) if (length(s)) max(r2u(k, s)) else 0, 0), numeric(length(sets))))
cat_v[, `:=`(set = ifelse(apply(best, 1, max) >= 0.8, names(sets)[max.col(best, "first")], NA_character_),
             r2_set = apply(best, 1, max), r2_rs4846607 = r2u(i, lead_u)[, 1])]
setorder(cat_v, p)
left <- cat_v[is.na(set), i]; extra <- integer()
while (length(left)) { l <- left[1]; extra <- c(extra, l); left <- left[r2u(l, left)[1, ] <= 0.1] }
if (length(extra)) cat_v[is.na(set), clump := U$tab$id[extra][vapply(i, function(k) which(r2u(k, extra)[1, ] > 0.1)[1], 1L)]]
fwrite(cat_v[, .(id, bp = U$tab$bp[i], p, traits, n_assoc, n_papers, reported, set, r2_set, r2_rs4846607,
                 clump = if ("clump" %in% names(cat_v)) clump else NA_character_)],
       "results/slc30a10_gwas_catalog_assigned.csv")

# ---- 2. competing signals ----------------------------------------------------------------------
own <- cs$contains_rs4846607 %in% TRUE | vapply(sets, function(s) lead_u %in% s, logical(1))
cs_leads <- cs[!own & ld == "ukb_ld_slc30a10_region", .(signal = lead_id, i = ui(lead_id), source = paste("SuSiE credible set:", name))]
PRESPEC <- c("rs6541114", "rs1776029", "rs2795312", "rs5030754", "rs72740985", "rs3011", "rs12080020")
pre <- data.table(signal = PRESPEC, i = ui(PRESPEC), source = "Prespecified regional variant")
newc <- data.table(signal = U$tab$id[extra], i = extra, source = rep("GWAS Catalog only", length(extra)))
signals <- unique(rbind(cs_leads, pre, newc)[!is.na(i)], by = "i")
signals[, `:=`(bp = U$tab$bp[i], dist_kb = (U$tab$bp[i] - LEAD) / 1000, r2 = r2u(i, lead_u)[, 1])]
# r2 >= 0.8 with rs4846607 = the same signal (a proxy), not a competing one (conditioning rs4846607 on its own
# proxies would remove it by construction)
signals[, approach := fcase(r2 >= 0.8, "proxy of rs4846607 (same signal)", r2 > 0.1, "joint conditional", default = "direct comparison")]
fwrite(signals, "results/slc30a10_competing_signals.csv")

# ---- 3. joint conditional z of rs4846607 in each trait (its own LD) -----------------------------
# The test conditions on the Catalog-only signals with r2 > 0.1 (the listed regional variants and the credible-set
# leads have pairwise joint models: aou/notebooks/16_slc30a10 section 2b and 11_joint_two_signals.R). Sensitivity,
# as at UMOD: each Catalog-only lead replaced in turn by every other member of its clump that is in the trait.
clump_members <- if ("clump" %in% names(cat_v)) split(cat_v[!is.na(clump), i], cat_v[!is.na(clump), clump]) else list()
zcond <- function(zv, R, t, C) {
  if (!length(C)) return(zv[t])
  b <- solve(R[C, C, drop = FALSE], R[C, t]); (zv[t] - sum(b * zv[C])) / sqrt(1 - sum(R[t, C] * b))
}
# Share of rs4846607's genotype variance explained by the conditioning variants (R_tC R_CC^-1 R_Ct); it puts the conditional
# z on the allele scale as in GCTA-COJO (Yang et al. 2012): SE_cond = SE_marg / sqrt(1 - s), beta_cond = z_cond * SE_cond
shr <- function(R, t, C) if (!length(C)) 0 else sum(R[t, C] * solve(R[C, C, drop = FALSE], R[C, t]))
joint <- rbindlist(lapply(names(TR), function(t) {
  L0 <- LD[[TR[[t]]$ld]]; d <- unique(TR[[t]]$d[is.finite(z)], by = "key")
  d <- merge(L0$tab, d[, !"bp"], by = "key")[order(bp)]
  d[, zz := ifelse(ea == alt, z, -z)]
  lk <- which(d$bp == LEAD)[1]
  if (is.na(lk)) return(data.table(trait = t, ld = L0$stem, z_rs4846607 = NA_real_))
  sig_k <- match(signals$bp, d$bp)                       # signal rows in this trait (by position)
  R <- L0$M[match(d$key, L0$tab$key), match(d$key, L0$tab$key)]
  r2l <- ifelse(is.na(sig_k), NA_real_, R[cbind(lk, ifelse(is.na(sig_k), lk, sig_k))]^2)
  use_new <- !is.na(sig_k) & r2l > 0.1 & r2l < 0.8 & signals$source == "GWAS Catalog only"
  hi_new <- sig_k[use_new]
  alt <- unlist(lapply(which(use_new), function(s) {
    mem <- setdiff(clump_members[[signals$signal[s]]], signals$i[s])
    kk <- match(U$tab$bp[mem], d$bp); kk <- kk[!is.na(kk)]
    vapply(kk, function(k) zcond(d$zz, R, lk, unique(c(setdiff(hi_new, sig_k[s]), k))), 0)
  }))
  lo <- which(!is.na(sig_k) & r2l <= 0.1)
  s_new <- shr(R, lk, unique(hi_new))
  data.table(trait = t, ld = L0$stem, z_rs4846607 = d$zz[lk],
             z_cond_catalog_only = zcond(d$zz, R, lk, unique(hi_new)),
             alt_rs4846607 = d$alt[lk], se_rs4846607 = d$se[lk], s_cond = s_new,
             beta_rs4846607 = d$zz[lk] * d$se[lk],                               # per LD-panel alt allele
             se_cond_catalog_only = d$se[lk] / sqrt(1 - s_new),
             z_cond_min = if (length(alt)) min(c(alt, zcond(d$zz, R, lk, unique(hi_new)))) else NA_real_,
             z_cond_max = if (length(alt)) max(c(alt, zcond(d$zz, R, lk, unique(hi_new)))) else NA_real_,
             catalog_only_conditioned = paste(signals$signal[use_new], collapse = ", "),
             direct_catalog_only = paste(sprintf("%s z = %.1f (r2 %.2f)", signals$signal[lo][signals$source[lo] == "GWAS Catalog only"],
                                                 d$zz[sig_k[lo]][signals$source[lo] == "GWAS Catalog only"], r2l[lo][signals$source[lo] == "GWAS Catalog only"]), collapse = "; "),
             missing = paste(signals$signal[is.na(sig_k)], collapse = ", "))
}), fill = TRUE)
joint[, p_cond_catalog_only := 2 * pnorm(-abs(z_cond_catalog_only))]
joint[, beta_cond_catalog_only := z_cond_catalog_only * se_cond_catalog_only]   # per LD-panel alt allele
fwrite(joint, "results/slc30a10_conditional_joint.csv")

options(width = 220)
cat(sprintf("\nCatalog: %d variants (p < 5e-8, prespecified traits) in the UKB panel; %d captured by a credible set; %d Catalog-only clumps\n",
            nrow(cat_v), sum(!is.na(cat_v$set)), length(extra)))
print(cat_v[, .N, by = .(set = ifelse(is.na(set), paste("none -> clump", clump), set))][order(-N)])
print(signals[, .(signal, source = substr(source, 1, 60), bp, dist_kb = round(dist_kb, 1), r2 = round(r2, 2), approach)])
print(joint[, .(trait, ld, z = round(z_rs4846607, 2), z_cond = round(z_cond_catalog_only, 2), range = sprintf("%.2f to %.2f", z_cond_min, z_cond_max),
                catalog_only_conditioned)])
print(joint[, .(trait, direct_catalog_only)])
print(cat_v[order(p), .(id, bp = U$tab$bp[i], p = signif(p, 2), traits, set, r2_rs4846607 = round(r2_rs4846607, 2), clump, reported = substr(reported, 1, 70))])
