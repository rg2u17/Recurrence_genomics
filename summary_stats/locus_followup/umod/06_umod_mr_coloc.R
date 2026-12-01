# =============================================================================
# rs77924615 (chr16:20381010 G>A, GRCh38): cis-MR with uromodulin and
# colocalisation of kidney-stone occurrence / recurrence with uromodulin and eGFR
# -----------------------------------------------------------------------------
# Inputs (all aggregate, region chr16:19,881,010-20,881,010, GRCh38):
#   data_ours/aou_spare_<ANC>.region.tsv   AoU v9 SPARE recurrence GWAS (per ancestry)
#   data_ours/occ_<cohort>.region.tsv       occurrence GWAS used in the new meta
#   data_public/GCST90471009.region.tsv     plasma UMOD, UKB Olink, EUR n=47,745 (public GWAS Catalog sumstats, Loya et al. Nat Genet 2025, PMID 39789286, CC0)
#   data_public/GCST90129631.region.tsv     serum uromodulin, antibody assay (Li 2022)
#   data_public/GCST90129632.region.tsv     serum uromodulin, aptamer assay (Li 2022)
#   data_public/GCST90103634.region.tsv     eGFRcrea, Stanzick 2021, EUR n~1.0M
# Outputs: results/umod_mr_wald.csv, results/umod_coloc.csv, results/umod_region_leads.csv (the Rmd
# rewrites all three with its fuller trait set). Its readers and TRAITS list (everything above the
# "lead variants" section) are also read by 10_umod_hyprcoloc.R.
# Run from this folder:  Rscript 06_umod_mr_coloc.R
#
# Allele orientation: everything is put on "per copy of A" at 20381010 for MR;
# coloc only uses |z| so it just needs matched variants (position + allele set).
# SPARE files: A1 is the ALT allele but MAF/log_HR_approx refer to the OTHER
# allele (MAF 0.79 for A, whose EUR frequency is ~0.20), so their sign is flipped.
# =============================================================================
suppressMessages({ library(data.table); library(coloc) })
source("../config_local.R"); CODE_DIR <- getwd(); setwd(DIR_UMOD)
dir.create("results", showWarnings = FALSE)
LEAD_BP <- 20381010L
LO <- LEAD_BP - 250000L; HI <- LEAD_BP + 250000L      # +/- 250 kb for coloc.abf

key <- function(bp, a, b) paste(bp, pmin(a, b), pmax(a, b), sep = ":")

# ---- readers: each returns key, bp, ea, beta (per ea), se, eaf, N -------------
rd_spare <- function(anc) {
  d <- fread(sprintf("data_ours/aou_spare_%s.region.tsv", anc))
  # A2 is the counted allele (see header note): beta per A1 = -log_HR_approx
  d[, .(key = key(BP, A1, A2), bp = BP, ea = A1, beta = -log_HR_approx,
        se = log_HR_approx_SE, eaf = 1 - MAF, N = NA_real_)]
}
rd_occ <- function(cohort) {
  d <- fread(sprintf("data_ours/occ_%s.region.tsv", cohort))
  d[, .(key = key(POSITION, EA, NEA), bp = POSITION, ea = EA, beta = BETA, se = SE,
        eaf = EAF, N = N)]
}
GWAS_SSF <- c("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta",
              "standard_error", "effect_allele_frequency", "p_value")
rd_pub <- function(id, n) {
  d <- fread(sprintf("data_public/%s.region.tsv", id), header = FALSE)
  if (is.character(d$V1) && d$V1[1] == "chromosome") d <- d[-1]  # header row, if present
  setnames(d, 1:8, GWAS_SSF)
  d <- d[, lapply(.SD, type.convert, as.is = TRUE), .SDcols = 1:8]
  d[, .(key = key(base_pair_location, effect_allele, other_allele), bp = base_pair_location,
        ea = effect_allele, beta = beta, se = standard_error, eaf = effect_allele_frequency,
        N = n)]
}
rd_egfr <- function() {
  f <- "data_public/GCST90103634.region.tsv"
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  ncol_n <- intersect(c("n", "N", "sample_size"), names(d))
  d[, .(key = key(base_pair_location, effect_allele, other_allele), bp = base_pair_location,
        ea = effect_allele, beta = beta, se = standard_error,
        eaf = effect_allele_frequency,
        N = if (length(ncol_n)) as.numeric(get(ncol_n[1])) else 1004040)]
}

TRAITS <- list(
  rec_aou_eur  = list(d = rd_spare("EUR"), type = "cc", s = 0.4, N = 9000,
                      label = "Recurrence, AoU EUR (SPARE)"),
  rec_aou_amr  = list(d = rd_spare("AMR"), type = "cc", s = 0.4, N = 3000,
                      label = "Recurrence, AoU AMR (SPARE)"),
  occ_ukb_wgs  = list(d = rd_occ("ukb_wgs_eur"), type = "cc", s = 0.03,
                      label = "Occurrence, UKB WGS EUR"),
  occ_mvp_eur  = list(d = rd_occ("mvp_eur"), type = "cc", s = 0.05,
                      label = "Occurrence, MVP EUR"),
  occ_finngen  = list(d = rd_occ("finngen_r12"), type = "cc", s = 0.03,
                      label = "Occurrence, FinnGen R12"),
  occ_aou_eur  = list(d = rd_occ("aou_eur"), type = "cc", s = 0.05,
                      label = "Occurrence, AoU EUR"),
  umod_plasma  = list(d = rd_pub("GCST90471009", 47745), type = "quant",
                      label = "Plasma uromodulin (UK Biobank)"),
  umod_serum_ab = list(d = rd_pub("GCST90129631", 13956), type = "quant",
                       label = "Serum uromodulin, antibody (CHS, GCKD, KORA, LURIC, ORIGIN)"),
  umod_serum_apt = list(d = rd_pub("GCST90129632", 18070), type = "quant",
                        label = "Serum uromodulin, aptamer (ARIC, Fenland)"),
  egfr         = list(d = rd_egfr(), type = "quant", label = "eGFR (CKDGen + UK Biobank)"))
TRAITS <- Filter(function(t) !is.null(t$d), TRAITS)
for (nm in names(TRAITS)) {
  d <- TRAITS[[nm]]$d[is.finite(beta) & is.finite(se) & se > 0 & is.finite(eaf)]
  TRAITS[[nm]]$d <- d[!duplicated(key) & !key %in% key[duplicated(key)]]
}

# ---- lead variants per trait (is rs77924615 the top?) ------------------------
leads <- rbindlist(lapply(names(TRAITS), function(nm) {
  d <- copy(TRAITS[[nm]]$d)[, z2 := (beta / se)^2][order(-z2)]
  r <- d[bp == LEAD_BP]
  data.table(trait = TRAITS[[nm]]$label, n_variants = nrow(d), top_bp = d$bp[1],
             top_z = sqrt(d$z2[1]), rs77924615_z = if (nrow(r)) sqrt(r$z2[1]) else NA,
             rs77924615_rank = if (nrow(r)) which(d$bp == LEAD_BP)[1] else NA)
}))
fwrite(leads, "results/umod_region_leads.csv"); print(leads)

# ---- 1. cis-MR (Wald ratio) at rs77924615 ------------------------------------
at_lead <- function(nm) {
  d <- TRAITS[[nm]]$d[bp == LEAD_BP & key == key(LEAD_BP, "A", "G")]
  if (!nrow(d)) return(NULL)
  sgn <- ifelse(d$ea == "A", 1, -1)
  data.table(trait = nm, beta_A = sgn * d$beta, se = d$se)
}
# extra outcome estimates from the AoU individual-level Cox models (aou/notebooks/15_umod.ipynb, WGS-genotyped
# stone cohort); log HR per A with SE from the 95% CI
cell256 <- data.table(
  trait = c("rec_aou_eur_pwp_eau", "rec_aou_all_pwp_eau", "rec_aou_eur_any"),
  label = c("Recurrence, AoU EUR (per-event Cox, EAU-adj.)",
            "Recurrence, AoU all ancestries (per-event Cox, EAU-adj.)",
            "Recurrence, AoU EUR (any-event Cox)"),
  # 15_umod section 2, uncapped intervals
  hr = c(1.06637137901114, 1.08101823701986, 1.09744675383726),
  lo = c(1.01444651813617, 1.03608115256382, 1.01501062374769),
  hi = c(1.12095403517516, 1.1279043401936, 1.1865781001001))[
  , `:=`(beta_A = log(hr), se = (log(hi) - log(lo)) / (2 * 1.96))]

exposures <- intersect(c("umod_plasma", "umod_serum_ab"), names(TRAITS))
outcomes  <- rbind(
  rbindlist(lapply(c("rec_aou_eur", "rec_aou_amr", "occ_ukb_wgs", "occ_mvp_eur",
                     "occ_finngen", "occ_aou_eur"), function(nm)
    at_lead(nm)[, label := TRAITS[[nm]]$label])),
  cell256[, .(trait, beta_A, se, label)])
# urine uromodulin (Joseph 2022 JASN, n=29,315; per A, from the paper -- not re-derived)
mr <- rbindlist(lapply(exposures, function(ex) {
  x <- at_lead(ex)
  outcomes[, .(exposure = TRAITS[[ex]]$label, outcome = label, bx = x$beta_A, sx = x$se,
               by = beta_A, sy = se)]
}))
mr[, `:=`(
  # per 1-unit (SD) GENETICALLY LOWER uromodulin: theta = by / -bx
  theta = by / -bx,
  se_theta = sqrt(sy^2 / bx^2 + by^2 * sx^2 / bx^4))]   # second-order delta
mr[, `:=`(ratio = exp(theta), lo = exp(theta - 1.96 * se_theta),
          hi = exp(theta + 1.96 * se_theta), p = 2 * pnorm(-abs(theta / se_theta)))]
fwrite(mr, "results/umod_mr_wald.csv")
cat("\n--- cis-MR: OR/HR per 1 SD genetically LOWER uromodulin (instrument rs77924615) ---\n")
print(mr[, .(exposure, outcome, est = sprintf("%.3f (%.3f-%.3f)", ratio, lo, hi),
             p = signif(p, 2))])

# ---- 2. colocalisation (coloc.abf, single causal variant) --------------------
cdat <- function(nm, keys) {
  t <- TRAITS[[nm]]; d <- t$d[match(keys, t$d$key)]
  maf <- pmin(d$eaf, 1 - d$eaf)
  out <- list(beta = d$beta, varbeta = d$se^2, snp = d$key, position = d$bp,
              MAF = maf, type = t$type)
  if (t$type == "cc") { out$s <- t$s; out$N <- if (!is.null(t$N)) t$N else max(d$N, na.rm = TRUE) }
  else out$N <- max(d$N, na.rm = TRUE)
  out
}
PAIRS <- list(c("rec_aou_eur", "umod_plasma"), c("rec_aou_eur", "umod_serum_ab"),
              c("rec_aou_eur", "egfr"), c("rec_aou_eur", "occ_ukb_wgs"),
              c("rec_aou_eur", "occ_mvp_eur"), c("rec_aou_eur", "occ_finngen"),
              c("occ_ukb_wgs", "umod_plasma"), c("occ_mvp_eur", "umod_plasma"),
              c("occ_finngen", "umod_plasma"), c("occ_ukb_wgs", "egfr"),
              c("occ_mvp_eur", "egfr"), c("umod_plasma", "egfr"))
PAIRS <- Filter(function(p) all(p %in% names(TRAITS)), PAIRS)
co <- rbindlist(lapply(PAIRS, function(p) {
  # +/- 250 kb (LO-HI), as every other regional analysis
  k <- intersect(TRAITS[[p[1]]]$d[bp >= LO & bp <= HI, key], TRAITS[[p[2]]]$d[bp >= LO & bp <= HI, key])
  k <- k[is.finite(cdat(p[1], k)$MAF) & cdat(p[1], k)$MAF > 0.005 &
         cdat(p[2], k)$MAF > 0.005]
  rbindlist(lapply(c(1e-5, 5e-6), function(p12) {
    r <- suppressWarnings(suppressMessages(
      coloc.abf(cdat(p[1], k), cdat(p[2], k), p12 = p12)))
    s <- r$summary; res <- as.data.table(r$results)
    top <- res[order(-SNP.PP.H4)][1]
    data.table(trait1 = TRAITS[[p[1]]]$label, trait2 = TRAITS[[p[2]]]$label, p12 = p12,
               nsnps = s[["nsnps"]], H0 = s[["PP.H0.abf"]], H1 = s[["PP.H1.abf"]],
               H2 = s[["PP.H2.abf"]], H3 = s[["PP.H3.abf"]], H4 = s[["PP.H4.abf"]],
               top_shared = top$snp, top_shared_PP = top$SNP.PP.H4,
               rs77924615_PP_H4 = res[snp == key(LEAD_BP, "A", "G"), SNP.PP.H4][1])
  }))
}))
fwrite(co, "results/umod_coloc.csv")
cat("\n--- coloc.abf ---\n")
print(co[, .(trait1, trait2, p12, nsnps, H3 = round(H3, 3), H4 = round(H4, 3), top_shared,
             top_PP = round(top_shared_PP, 3), rs779_PP = round(rs77924615_PP_H4, 3))])
