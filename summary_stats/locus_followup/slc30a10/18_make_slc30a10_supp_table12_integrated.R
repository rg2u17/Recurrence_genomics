# Supplementary Table 12: effect estimates (Part 12a, sections 1-7), fine-mapping and colocalisation (Part 12b: credible sets,
# coloc.susie, coloc.abf, HyPrColoc) at rs4846607 (SLC30A10), as one integrated table and the split tables 12a-12f. Every
# estimate plotted by 17_make_slc30a10_figures.R is read from the same files with the same filters; recomputes nothing.
# Effect allele G (risk; GRCh38 1:219919846, REF G, ALT A) unless a row says otherwise. Flips: AoU files (data_ours/) count A
# (HR -> 1/HR, beta -> -beta, CI ends swapped); GTEx NES is per ALT (A); Loya 2025 calcium and PheWAS beta_alt are per A. Not
# flipped: genotype contrasts (AA reference), SPARE log-HR (per G), the summary-level joint model (alt = G), MR (per SD exposure),
# Delta-C and posteriors; other variants keep their named allele; rare-variant rows are carrier vs non-carrier.
# No AoU counts are printed: group sizes are checked (>= 20) but never written, and an estimate from a smaller group is shown
# as "not shown (n < 20)".
# Inputs (below DIR_SLC): data_ours/ aggregate outputs of aou/notebooks/16_slc30a10.ipynb and the SPARE region files; results/
# of steps 07-15 and ../shared/mr_power.R; results/slc30a10_phewas_3snps_all.csv and slc30a10_allbyall_gene_burden.csv
# (prepared inputs, see README); data_public/GCST90468065.region.tsv; SPARE_LOOKUP.
# Outputs (DIR_SLC): slc30a10_supp_table12_integrated.{csv,docx}, slc30a10_supp_table12{a,b,c,d,e,f}.docx (pandoc; python3 sets
# 9-pt table text, merges the section rows and sets A4 landscape).
# Run from this folder: Rscript 18_make_slc30a10_supp_table12_integrated.R
suppressMessages(library(data.table))
source("../config_local.R"); setwd(DIR_SLC)                  # PANDOC, SPARE_LOOKUP
stopifnot(dir.exists("data_ours"), dir.exists("results"), dir.exists("data_public"))
OUT_CSV <- "slc30a10_supp_table12_integrated.csv"; OUT_DOCX <- "slc30a10_supp_table12_integrated.docx"
LEAD <- 219919846L
MIN_CELL <- 20L; SUPP <- "not shown (n < 20)"

# ---- formatting ------------------------------------------------------------------------------------------------
MINUS <- "−"; EN <- "–"
sup <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴", "5" = "⁵",
         "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹", "-" = "⁻")
neg <- function(s) gsub("-", MINUS, s, fixed = TRUE)
pfmt1 <- function(x) {
  if (is.null(x) || is.na(x)) return(EN)
  if (x >= 0.001) { s <- signif(x, 2); return(sprintf(paste0("%.", max(0, 1 - floor(log10(s))), "f"), s)) }
  e <- floor(log10(x)); m <- round(x / 10^e, 1); if (m >= 10) { m <- m / 10; e <- e + 1 }
  paste0(sprintf("%.1f", m), " × 10", paste(sup[strsplit(as.character(e), "")[[1]]], collapse = ""))
}
pfmt <- function(p) vapply(as.numeric(p), pfmt1, "")
num <- function(x, kind) {
  if (kind == "ratio") return(sprintf(if (abs(x) >= 10) "%.1f" else "%.2f", x))
  if (kind == "sd")    return(sprintf("%.3f", x))
  if (kind %in% c("nes", "mcf", "z")) return(sprintf("%.2f", x))
  if (kind == "dc")    return(if (x != 0 && abs(x) < 0.001) formatC(signif(x, 1), format = "fg") else sprintf("%.3f", x))
  stop(kind)
}
num0 <- num; num <- function(x, kind) { s <- num0(x, kind); if (grepl("^-0\\.0*$", s)) sub("^-", "", s) else s }   # no "-0.000"
ci <- function(est, lo, hi, kind) {
  if (kind == "ratio" && abs(est) >= 10) { f1 <- function(v) sprintf("%.1f", v); e <- f1(est); l <- f1(lo); h <- f1(hi) }
  else { e <- num(est, kind); l <- num(lo, kind); h <- num(hi, kind) }
  neg(if (lo < 0 || hi < 0) sprintf("%s (%s to %s)", e, l, h) else sprintf("%s (%s%s%s)", e, l, EN, h))
}
pp <- function(x) if (is.na(x)) EN else if (x >= 0.9995) ">0.999" else if (x > 0.99) sprintf("%.3f", x) else if (x < 0.01) "<0.01" else sprintf("%.2f", x)
okn <- function(...) { x <- c(...); length(x) > 0 && all(!is.na(x)) && all(x >= MIN_CELL) }
one <- function(d) { stopifnot(nrow(d) == 1); d }
flipHR <- function(hr, lo, hi) list(est = 1 / hr, lo = 1 / hi, hi = 1 / lo)
flipB  <- function(b, lo, hi) list(est = -b, lo = -hi, hi = -lo)
POPL <- c("All ancestries (ancestry-adjusted)" = "Trans-ancestry", "All ancestries" = "Trans-ancestry",
          "EUR (primary)" = "EUR", EUR = "EUR", AFR = "AFR", AMR = "AMR", EAS = "EAS", SAS = "SAS", MID = "MID")

# ---- row store (Part 12a) ---------------------------------------------------------------------------------------
R <- list(); DUP <- list(); SUPPRESSED <- list()
add <- function(section, analysis, outcome, pop, coding, type, est, lo, hi, p, kind, source, flip = "none",
                note = "", est_txt = NULL, ok = TRUE, fig = "") {
  if (!ok) SUPPRESSED[[length(SUPPRESSED) + 1]] <<- sprintf("%s | %s | %s | %s", section, analysis, pop, coding)
  R[[length(R) + 1]] <<- data.table(section, analysis, outcome, population = pop, coding, type,
    estimate = if (!ok) SUPP else if (!is.null(est_txt)) est_txt else if (!is.finite(est)) EN else ci(est, lo, hi, kind),
    p_txt = if (!ok || is.na(p)) EN else pfmt(p),
    est = if (ok) est else NA_real_, lo = if (ok) lo else NA_real_, hi = if (ok) hi else NA_real_,
    p = if (ok) as.numeric(p) else NA_real_, flip, source, note, figure = fig, suppressed = !ok)
}
dup <- function(what, a, b) DUP[[length(DUP) + 1]] <<- data.table(what, kept = a, dropped = b, same = identical(a, b))

# ---- 1. Expression and published associations ----
S1 <- "1. Expression and published associations"
# GTEx v10 single-tissue values from the GTEx portal API v2 (dyneqtl, ENSG00000196660.11, chr1_219919846_G_A_b38), per A (ALT)
gtex <- data.table(tissue = c("terminal ileum", "transverse colon", "liver"),
                   nes = c(-0.1538734748946361, -0.10875260114989993, 0.06943132852925511),
                   se  = c(0.053583679299008855, 0.030560397122399, 0.03114996362109876),
                   p   = c(0.004616226759945699, 0.0004166672461286908, 0.02689836630170739))
for (i in seq_len(nrow(gtex))) with(gtex[i], add(S1, "eQTL (GTEx v10, single tissue)", paste0("SLC30A10 expression, ", tissue),
  "GTEx v10", "Per copy of G", "NES", -nes, -nes - qnorm(0.975) * se, -nes + qnorm(0.975) * se, p, "nes",
  "GTEx portal API v2 dyneqtl", "NES per A -> per G", "gtex"))
loya <- one(fread("data_public/GCST90468065.region.tsv")[rsid == "rs4846607"])
stopifnot(loya$effect_allele == "A", loya$other_allele == "G")
with(loya, add(S1, "Published GWAS", "Serum calcium", "UK Biobank, EUR (Loya 2025)", "Per copy of G", "β (SD)",
  -beta, -beta - qnorm(0.975) * standard_error, -beta + qnorm(0.975) * standard_error, p_value, "sd",
  "data_public/GCST90468065.region.tsv", "beta per A -> per G", "pub,ukbca"))
phw <- fread("results/slc30a10_phewas_3snps_all.csv")[snp == "rs4846607"]
ph <- function(src, code) one(phw[source == src & phenocode == code])
phq <- function(sec, an, src, code, outc, pop, note) { x <- ph(src, code)
  add(sec, an, outc, pop, "Per copy of G", "β (SD)", -x$beta_alt, -x$beta_alt - qnorm(0.975) * x$se, -x$beta_alt + qnorm(0.975) * x$se,
      x$p, "sd", "results/slc30a10_phewas_3snps_all.csv", "beta per A -> per G", note) }
phb <- function(sec, an, src, code, outc, pop, note) { x <- ph(src, code)
  add(sec, an, outc, pop, "Per copy of G", "OR", exp(-x$beta_alt), exp(-x$beta_alt - qnorm(0.975) * x$se), exp(-x$beta_alt + qnorm(0.975) * x$se),
      x$p, "ratio", "results/slc30a10_phewas_3snps_all.csv", "log-OR per A -> per G", note) }
phq(S1, "Published PheWAS", "bbj", "Ca",  "Serum calcium", "BioBank Japan", "pub")
phq(S1, "Published PheWAS", "bbj", "ALP", "Alkaline phosphatase", "BioBank Japan", "pub,alp")
phb(S1, "Published PheWAS", "finngen_r12", "N14_CALCUKIDUR", "Calculus of kidney and ureter", "FinnGen R12", "pub")
phb(S1, "Published PheWAS", "ukb_topmed", "594", "Urinary calculus (PheCode 594)", "UK Biobank (TOPMed-imputed PheWeb)", "pub")
phb(S1, "Published PheWAS", "bbj", "Urolithiasis", "Urolithiasis", "BioBank Japan", "pub")

# ---- 2. Stone recurrence in All of Us ----
S2 <- "2. Stone recurrence in All of Us"
PWP <- "Cox, per-event stratified, EAU-adjusted"
cm <- fread("data_ours/slc30a10_conditional_models_aou.csv")[model == PWP]
cm1 <- cm[pair == "rs4846607 + rs6541114" & term == "rs4846607"]
for (pop in c("All ancestries (ancestry-adjusted)", "EUR (primary)", "AFR", "AMR")) {
  x <- one(cm1[population == pop & fit == "alone"]); f <- flipHR(x$hr, x$lo, x$hi)
  add(S2, "PWP, additive", "Recurrence", POPL[[pop]], "Per copy of G", "HR", f$est, f$lo, f$hi, x$p, "ratio",
      "data_ours/slc30a10_conditional_models_aou.csv (pair rs4846607 + rs6541114, alone)", "HR per A -> per G",
      if (grepl("^All", pop)) "pwp,anc" else "pwp", fig = "5b-C (built, not drawn); 5b-C 'Alone' (EUR)")
}
# codominant, by ancestry (figure 5b panel B: SAS, MID and fixed-effect meta not drawn; EAS has no estimate)
gba <- fread("data_ours/slc30a10_genotype_by_ancestry_aou.csv")
for (pop in c("All ancestries (ancestry-adjusted)", "EUR", "AFR", "AMR", "EAS", "MID", "SAS")) for (cmp in c("AG vs AA", "GG vs AA")) {
  x <- one(gba[population == pop & comparison == cmp])
  ok <- okn(x$participants_ref, x$participants_geno, x$events_geno) && is.finite(x$hr)
  add(S2, "PWP, codominant", "Recurrence", POPL[[pop]], cmp, "HR", x$hr, x$lo, x$hi, x$p, "ratio",
      "data_ours/slc30a10_genotype_by_ancestry_aou.csv", "none (AA reference)",
      if (grepl("^All", pop)) "pwp,anc,geno" else "pwp,geno", ok = ok, fig = if (ok) "5b-B" else "")
}
for (cmp in c("AG vs AA", "GG vs AA")) { x <- one(gba[population == "Fixed-effect meta" & comparison == cmp])
  add(S2, "PWP, codominant", "Recurrence", "Fixed-effect meta (AFR, AMR, EUR)", cmp, "HR", x$hr, x$lo, x$hi, x$p, "ratio",
      "data_ours/slc30a10_genotype_by_ancestry_aou.csv (Fixed-effect meta)", "none (AA reference)", "pwp,geno,femeta") }
FEQ <- gba[population == "Fixed-effect meta", setNames(Q_p, comparison)]
# SPARE GWAS look-up: pooled from the GWAS report look-up; per-ancestry from the region files (figure 1 panel A data)
sp <- one(fread(SPARE_LOOKUP)[CHR == 1 & BP == LEAD & set == "leave-AoU-out IVW + LDSC (primary)"])
stopifnot(sp$RISK == "G", sp$rec_risk == "higher", sp$B_rec > 0)
add(S2, "SPARE GWAS look-up", "Recurrence", "Trans-ancestry (pooled scan)", "Per copy of G", "HR", exp(sp$B_rec),
    exp(sp$B_rec - qnorm(0.975) * sp$SE_rec), exp(sp$B_rec + qnorm(0.975) * sp$SE_rec), sp$P_rec, "ratio",
    "PRS/PRS/ksd_gwas_report/newma_occ_loci_in_recurrence.csv", "none (B_rec per G)", "spare")
spr <- function(k) one(fread(sprintf("data_ours/aou_spare_%s.region.tsv", k))[BP == LEAD])
x <- spr("POOLED"); stopifnot(x$A2 == "G")
dup("SPARE pooled: report look-up (kept) vs region file (figure pA, dropped)",
    ci(exp(sp$B_rec), exp(sp$B_rec - 1.96 * sp$SE_rec), exp(sp$B_rec + 1.96 * sp$SE_rec), "ratio"),
    ci(exp(x$log_HR_approx), exp(x$log_HR_approx - 1.96 * x$log_HR_approx_SE), exp(x$log_HR_approx + 1.96 * x$log_HR_approx_SE), "ratio"))
for (k in c("EUR", "AFR", "AMR", "EAS")) { x <- spr(k); stopifnot(x$A2 == "G")
  add(S2, "SPARE GWAS look-up", "Recurrence", k, "Per copy of G", "HR", exp(x$log_HR_approx),
      exp(x$log_HR_approx - qnorm(0.975) * x$log_HR_approx_SE), exp(x$log_HR_approx + qnorm(0.975) * x$log_HR_approx_SE),
      x$pSPA, "ratio", sprintf("data_ours/aou_spare_%s.region.tsv", k), "none (log_HR_approx per A2 = G)", "spareanc") }
# mean cumulative recurrences by genotype, trans-ancestry (figure 5b panel A: slc30a10_mcf_all_aou.csv, time <= 5)
mcf <- fread("data_ours/slc30a10_mcf_all_aou.csv")
stopifnot(setequal(unique(mcf$copies_G), 0:2))       # 16_slc30a10 writes a genotype group only if >= 20 participants and recurrences
GT <- c(`2` = "GG (2 copies of G)", `1` = "AG (1 copy of G)", `0` = "AA (0 copies of G)")
mcf_at <- function(d, g, t) d[copies_G == as.integer(g) & time <= t][which.max(time)]
for (g in names(GT)) for (t in 1:5) { r <- mcf_at(mcf, g, t)
  add(S2, "Mean cumulative recurrences", sprintf("Recurrences by %d year%s", t, if (t > 1) "s" else ""), "Trans-ancestry",
      GT[[g]], "MCF", r$est, r$lo, r$hi, NA, "mcf", "data_ours/slc30a10_mcf_all_aou.csv", "none (by genotype)", "mcf", fig = "5b-A") }
mcfe <- fread("data_ours/slc30a10_mcf_aou.csv")

# ---- 3. Adjustment for calcium and other regional signals; conditional and joint models ----
S3 <- "3. Adjustment for calcium and other regional signals; conditional and joint models"
car <- fread("data_ours/slc30a10_calcium_adjusted_recurrence_aou.csv")[model == "Cox, per-event stratified"]
for (pop in c("All ancestries (ancestry-adjusted)", "EUR (primary)")) {
  d <- car[population == pop]; ok <- okn(d$participants, d$events)
  a1 <- one(d[calcium == "Serum calcium (mg/dL)" & fit == "rs4846607 alone"])
  a2 <- one(d[calcium == "Albumin-adjusted calcium (mg/dL)" & fit == "rs4846607 alone"])
  stopifnot(isTRUE(all.equal(a1$hr, a2$hr)))         # same participants for both calcium measures
  f <- flipHR(a1$hr, a1$lo, a1$hi)
  add(S3, "PWP, calcium sub-sample", "Recurrence", POPL[[pop]], "Per copy of G; no calcium term", "HR", f$est, f$lo, f$hi, a1$p,
      "ratio", "data_ours/slc30a10_calcium_adjusted_recurrence_aou.csv (rs4846607 alone)", "HR per A -> per G", "ca", ok = ok)
  for (ca in c("Serum calcium (mg/dL)", "Albumin-adjusted calcium (mg/dL)")) {
    cl <- if (grepl("^Albumin", ca)) "albumin-adjusted calcium" else "serum calcium"
    x <- one(d[calcium == ca & fit == "+ calcium" & term == "rs4846607"]); f <- flipHR(x$hr, x$lo, x$hi)
    add(S3, "PWP, calcium sub-sample", "Recurrence", POPL[[pop]], paste0("Per copy of G; + median ", cl), "HR", f$est, f$lo, f$hi, x$p,
        "ratio", "data_ours/slc30a10_calcium_adjusted_recurrence_aou.csv (+ calcium)", "HR per A -> per G", "ca", ok = ok)
    x <- one(d[calcium == ca & fit == "+ calcium" & term == "calcium (per 1 mg/dL)"])
    add(S3, "PWP, calcium sub-sample", "Recurrence", POPL[[pop]], paste0("Per 1 mg/dL ", cl, " (jointly with rs4846607)"), "HR",
        x$hr, x$lo, x$hi, x$p, "ratio", "data_ours/slc30a10_calcium_adjusted_recurrence_aou.csv (calcium term)", "none", "ca", ok = ok)
  }
}
# individual-level joint models (figure 5b panel C plots the EUR rs4846607-G rows)
SEC <- c(rs6541114 = "rs6541114-T (manganese lead)", rs2795312 = "rs2795312-T (EPRS1 kidney eQTL)",
         rs5030754 = "rs5030754-T (EPRS1, second occurrence signal)", rs72740985 = "rs72740985-C (219.94 Mb)")
alone_range <- list()
for (s2 in names(SEC)) for (pop in c("All ancestries (ancestry-adjusted)", "EUR (primary)")) {
  d <- cm[pair == paste("rs4846607 +", s2) & population == pop]
  x <- one(d[fit == "alone" & term == "rs4846607"]); alone_range[[length(alone_range) + 1]] <- 1 / x$hr
  x <- one(d[fit == "joint" & term == "rs4846607"]); f <- flipHR(x$hr, x$lo, x$hi)
  add(S3, "PWP, joint (individual level)", "Recurrence", POPL[[pop]], paste0("Per copy of G; jointly with ", sub(" \\(.*", "", SEC[[s2]])),
      "HR", f$est, f$lo, f$hi, x$p, "ratio", "data_ours/slc30a10_conditional_models_aou.csv (joint)", "HR per A -> per G",
      if (grepl("^All", pop)) "pwp,anc,cond" else "pwp,cond", fig = if (grepl("^EUR", pop)) "5b-C" else "")
  x <- one(d[fit == "joint" & term == s2])
  add(S3, "PWP, joint (individual level)", "Recurrence", POPL[[pop]], paste0("Per copy of ", SEC[[s2]], "; jointly with rs4846607"),
      "HR", x$hr, x$lo, x$hi, x$p, "ratio", "data_ours/slc30a10_conditional_models_aou.csv (joint, other variant)", "none (own allele)",
      if (grepl("^All", pop)) "pwp,anc,cond" else "pwp,cond")
}
mm <- fread("data_ours/slc30a10_conditional_multi_aou.csv")[set == "rs4846607 + rs6541114 + rs2795312 + rs5030754" & model == PWP & fit == "joint"]
for (pop in c("All ancestries (ancestry-adjusted)", "EUR (primary)")) for (tm in c("rs4846607", names(SEC)[1:3])) {
  x <- one(mm[population == pop & term == tm])
  if (tm == "rs4846607") { f <- flipHR(x$hr, x$lo, x$hi); cod <- "Per copy of G; jointly with rs6541114, rs2795312 and rs5030754"; fl <- "HR per A -> per G" }
  else { f <- list(est = x$hr, lo = x$lo, hi = x$hi); cod <- paste0("Per copy of ", sub(" \\(.*", "", SEC[[tm]]), "; four-variant joint model"); fl <- "none (own allele)" }
  add(S3, "PWP, joint (individual level)", "Recurrence", POPL[[pop]], cod, "HR", f$est, f$lo, f$hi, x$p, "ratio",
      "data_ours/slc30a10_conditional_multi_aou.csv (four-variant joint)", fl,
      if (grepl("^All", pop)) "pwp,anc,cond" else "pwp,cond", fig = if (tm == "rs4846607" && grepl("^EUR", pop)) "5b-C" else "")
}
# summary-level joint model with the manganese lead (UK Biobank LD)
jt <- fread("results/slc30a10_joint_two_signals_ukb.csv")
x <- one(jt[trait == "manganese" & variant == "rs4846607"]); stopifnot(x$alt == "G")
add(S3, "Joint model (summary statistics)", "Whole-blood manganese", "EUR (Moksnes 2024)", "Per copy of G; jointly with rs6541114",
    "β (SD)", x$joint_beta, x$joint_beta - qnorm(0.975) * x$joint_se, x$joint_beta + qnorm(0.975) * x$joint_se, x$joint_p, "sd",
    "results/slc30a10_joint_two_signals_ukb.csv", "none (alt = G)", "sumjoint")
x <- one(jt[trait == "calcium" & variant != "rs4846607"]); stopifnot(x$alt == "T")
add(S3, "Joint model (summary statistics)", "Serum calcium", "UK Biobank, EUR (Loya 2025)", "Per copy of rs6541114-T; jointly with rs4846607",
    "β (SD)", x$joint_beta, x$joint_beta - qnorm(0.975) * x$joint_se, x$joint_beta + qnorm(0.975) * x$joint_se, x$joint_p, "sd",
    "results/slc30a10_joint_two_signals_ukb.csv", "none (per rs6541114-T)", "sumjoint")
# GWAS Catalog-only signal (rs2647462, heel BMD) conditioned out: |z| of rs4846607 before and after
cj <- fread("results/slc30a10_conditional_joint.csv")
CJ <- c(calcium = "Serum calcium (UK Biobank)", occ_meta = "Occurrence, leave-AoU-out meta-analysis", occ_mvp = "Occurrence, MVP EUR",
        occ_ukb = "Occurrence, UK Biobank WGS EUR", occ_finngen = "Occurrence, FinnGen R12", rec_eur = "Recurrence, AoU EUR SPARE")
# conditional OR/HR/beta on the GCTA-COJO scale; beta and SE are per LD-panel alt allele (14_catalog_competing_slc30a10.R),
# flipped to per G. Occurrence = OR, SPARE recurrence = HR, calcium = beta (SD).
CJT <- c(calcium = "β (SD)", occ_meta = "OR", occ_mvp = "OR", occ_ukb = "OR", occ_finngen = "OR", rec_eur = "HR")
for (tr in names(CJ)) { x <- one(cj[trait == tr]); stopifnot(x$catalog_only_conditioned == "rs2647462", x$alt_rs4846607 %in% c("A", "G"))
  sg <- if (x$alt_rs4846607 == "G") 1 else -1; q <- qnorm(0.975)
  bm <- sg * x$beta_rs4846607; sm <- x$se_rs4846607; bc <- sg * x$beta_cond_catalog_only; sc <- x$se_cond_catalog_only
  ratio <- CJT[[tr]] != "β (SD)"; f <- if (ratio) exp else identity; kd <- if (ratio) "ratio" else "sd"
  add(S3, "Conditional on rs2647462 (summary statistics)", CJ[[tr]], "EUR", "Per copy of G; marginal → conditional on rs2647462", CJT[[tr]],
      f(bc), f(bc - q * sc), f(bc + q * sc), x$p_cond_catalog_only, kd, "results/slc30a10_conditional_joint.csv",
      sprintf("per %s -> per G", x$alt_rs4846607), "catalog",
      est_txt = sprintf("%s → %s", ci(f(bm), f(bm - q * sm), f(bm + q * sm), kd), ci(f(bc), f(bc - q * sc), f(bc + q * sc), kd))) }

# ---- 4. Biochemistry, all AoU WGS participants ----
S4 <- "4. Biochemistry across all All of Us WGS participants"
LABS <- c("Serum calcium (mg/dL)" = "Serum calcium", "Albumin-adjusted calcium (mg/dL)" = "Albumin-adjusted calcium",
          "Ionised calcium (mmol/L)" = "Ionised calcium", "Albumin (g/dL)" = "Albumin", "Intact PTH (pg/mL)" = "Intact PTH",
          "25-hydroxyvitamin D (ng/mL)" = "25-hydroxyvitamin D", "1,25-dihydroxyvitamin D (pg/mL)" = "1,25-dihydroxyvitamin D",
          "Phosphate (mg/dL)" = "Phosphate", "Alkaline phosphatase (U/L)" = "Alkaline phosphatase",
          "Bone alkaline phosphatase, activity (U/L)" = "Bone alkaline phosphatase, activity",
          "Bone alkaline phosphatase, mass (ug/L)" = "Bone alkaline phosphatase, mass", "eGFR (mL/min/1.73m2)" = "eGFR",
          "24-h urine calcium (mg/24 h)" = "24-h urine calcium", "24-h urine oxalate (mg/24 h)" = "24-h urine oxalate",
          "24-h urine citrate (mg/24 h)" = "24-h urine citrate", "24-h urine sodium (mmol/24 h)" = "24-h urine sodium",
          "24-h urine urate (mg/24 h)" = "24-h urine urate", "24-h urine volume (mL)" = "24-h urine volume",
          "Spot urine calcium (mg/dL)" = "Spot urine calcium", "Spot urine calcium/creatinine (mg/mg)" = "Spot urine calcium/creatinine")
FIG_LABS <- c("Serum calcium (mg/dL)", "Albumin-adjusted calcium (mg/dL)", "Ionised calcium (mmol/L)", "Intact PTH (pg/mL)",
              "25-hydroxyvitamin D (ng/mL)", "1,25-dihydroxyvitamin D (pg/mL)", "Phosphate (mg/dL)", "Alkaline phosphatase (U/L)",
              "eGFR (mL/min/1.73m2)", "24-h urine calcium (mg/24 h)", "Spot urine calcium/creatinine (mg/mg)")   # figure 5b panel D
lb <- fread("data_ours/slc30a10_labs_by_genotype_aou.csv")[snp == "rs4846607" & allele == "A" & sample == "All WGS participants" &
        scale == "SD (inverse-normal)"]
stopifnot(setequal(unique(lb$analyte), names(LABS)))
for (a in names(LABS)) for (pop in c("All ancestries (ancestry-adjusted)", "EUR (primary)")) {
  x <- one(lb[analyte == a & population == pop]); f <- flipB(x$beta, x$lo, x$hi)
  add(S4, "Linear regression, additive", LABS[[a]], POPL[[pop]], "Per copy of G", "β (SD)", f$est, f$lo, f$hi, x$p, "sd",
      "data_ours/slc30a10_labs_by_genotype_aou.csv", "beta per A -> per G",
      paste(c("lab", if (a == "Alkaline phosphatase (U/L)") "alp", if (grepl("^1,25", a) && grepl("^EUR", pop)) "d125",
              if (grepl("urine", a)) "urine"), collapse = ","),
      ok = okn(x$n) && is.finite(x$beta), fig = if (a %in% FIG_LABS) "5b-D" else "")
}
# joint with the manganese lead (figure 5b panel E: albumin-adjusted calcium, PTH, ALP, eGFR; serum calcium also in the file)
JL <- c("Serum calcium (mg/dL)", "Albumin-adjusted calcium (mg/dL)", "Intact PTH (pg/mL)", "Alkaline phosphatase (U/L)", "eGFR (mL/min/1.73m2)")
jl <- fread("data_ours/slc30a10_labs_joint_aou.csv")[sample == "All WGS participants" & scale == "SD (inverse-normal)" & pair == "rs4846607 + rs6541114"]
for (a in JL) for (pop in c("All ancestries (ancestry-adjusted)", "EUR (primary)")) {
  d <- jl[analyte == a & population == pop]; ok <- okn(d$n)
  x <- one(d[snp == "rs4846607" & model == "alone"]); y <- one(lb[analyte == a & population == pop])
  dup(sprintf("rs4846607-G alone, %s, %s: per-allele row (kept) vs joint-file alone (figure 5b-E, dropped)", LABS[[a]], POPL[[pop]]),
      ci(-y$beta, -y$hi, -y$lo, "sd"), ci(-x$beta, -x$hi, -x$lo, "sd"))
  x <- one(d[snp == "rs4846607" & model == "joint"]); f <- flipB(x$beta, x$lo, x$hi)
  add(S4, "Linear regression, joint with rs6541114", LABS[[a]], POPL[[pop]], "Per copy of G; jointly with rs6541114", "β (SD)",
      f$est, f$lo, f$hi, x$p, "sd", "data_ours/slc30a10_labs_joint_aou.csv (joint)", "beta per A -> per G", "lab,labjoint", ok = ok,
      fig = if (a != "Serum calcium (mg/dL)") "5b-E" else "")
  for (fit in c("alone", "joint")) { x <- one(d[snp == "rs6541114" & model == fit])
    add(S4, "Linear regression, joint with rs6541114", LABS[[a]], POPL[[pop]],
        if (fit == "alone") "Per copy of rs6541114-T; alone" else "Per copy of rs6541114-T; jointly with rs4846607", "β (SD)",
        x$beta, x$lo, x$hi, x$p, "sd", sprintf("data_ours/slc30a10_labs_joint_aou.csv (%s)", fit), "none (per rs6541114-T)", "lab,labjoint",
        ok = ok, fig = if (a != "Serum calcium (mg/dL)") "5b-E" else "") }
}

# ---- 5. Other phenotypes (published PheWAS) and rare SLC30A10 variants (AoU) ----
S5 <- "5. Other phenotypes and rare SLC30A10 variants"
phb(S5, "Published PheWAS", "finngen_r12", "M13_OSTEOPOROSIS", "Osteoporosis", "FinnGen R12", "pub,phewas")
phb(S5, "Published PheWAS", "finngen_r12", "ST19_FRACT_FEMUR", "Fracture of femur", "FinnGen R12", "pub,phewas")
phb(S5, "Published PheWAS", "ukb_saige", "743.9", "Osteopenia or other disorder of bone and cartilage (PheCode 743.9)",
    "UK Biobank (SAIGE PheWeb)", "pub,phewas")
PVS <- c("SLC30A10, all qualifying variants" = "Rare damaging SLC30A10 variants", "Thr95Ile (rs188273166)" = "Thr95Ile (rs188273166)")
pvo <- fread("data_ours/slc30a10_pv_occurrence_aou.csv"); pvr <- fread("data_ours/slc30a10_pv_recurrence_aou.csv")[model == PWP]
pvl <- fread("data_ours/slc30a10_pv_labs_aou.csv")[scale == "SD (inverse-normal)"]
PVL <- c("Serum calcium (mg/dL)" = "Serum calcium", "Albumin-adjusted calcium (mg/dL)" = "Albumin-adjusted calcium",
         "Intact PTH (pg/mL)" = "Intact PTH", "ALT (U/L) [positive control]" = "ALT (positive control)",
         "AST (U/L) [positive control]" = "AST (positive control)", "Haemoglobin (g/dL) [positive control]" = "Haemoglobin (positive control)")
for (s in names(PVS)) {
  for (pop in c("All ancestries (ancestry-adjusted)", "EUR (primary)")) {
    x <- pvo[set == s & population == pop]; stopifnot(nrow(x) == 1)
    add(S5, PVS[[s]], "Stone occurrence (logistic)", POPL[[pop]], "Carrier vs non-carrier", "OR", x$or, x$lo, x$hi, x$p, "ratio",
        "data_ours/slc30a10_pv_occurrence_aou.csv", "none (carrier)", "pv", ok = is.finite(x$or))
  }
  for (pop in c("All ancestries (ancestry-adjusted)", "EUR (primary)")) {
    x <- pvr[set == s & population == pop]
    add(S5, PVS[[s]], "Recurrence (PWP)", POPL[[pop]], "Carrier vs non-carrier", "HR",
        if (nrow(x)) x$hr else NA, if (nrow(x)) x$lo else NA, if (nrow(x)) x$hi else NA, if (nrow(x)) x$p else NA, "ratio",
        "data_ours/slc30a10_pv_recurrence_aou.csv", "none (carrier)", "pv,pwp", ok = nrow(x) == 1 && is.finite(x$hr))
  }
  for (a in names(PVL)) {
    if (s != "SLC30A10, all qualifying variants" && !grepl("positive control", a)) next
    for (pop in c("All ancestries (ancestry-adjusted)", "EUR (primary)")) {
      x <- one(pvl[set == s & population == pop & analyte == a])
      add(S5, PVS[[s]], PVL[[a]], POPL[[pop]], "Carrier vs non-carrier", "β (SD)", x$beta, x$lo, x$hi, x$p, "sd",
          "data_ours/slc30a10_pv_labs_aou.csv", "none (carrier)", if (grepl("positive", a)) "pv,pvctrl" else "pv,lab",
          ok = okn(x$n) && is.finite(x$beta))
    }
  }
}

# ---- 6. Prognostic value in All of Us ----
S6 <- "6. Prognostic value in All of Us"
fm <- fread("data_ours/slc30a10_four_model_reclass_aou.csv")[comparison == "Null + EAU + PRS vs Null + EAU"]   # 'PRS' = rs4846607 here
pm <- fread("data_ours/slc30a10_prs_model_set_reclass_aou.csv")[prs == "Updated MA (LDpred2-auto)" &
        comparison == "Null + EAU + PRS + rs4846607 vs Null + EAU + PRS"]
for (pn in c("All ancestries", "EUR", "AFR", "AMR")) {
  x <- one(fm[panel == pn]); add(S6, "ΔC, rs4846607 added", "Recurrence", POPL[[pn]], "Over EAU high risk", "ΔC",
    x$dC_pwp, x$dC_pwp_lo, x$dC_pwp_hi, NA, "dc", "data_ours/slc30a10_four_model_reclass_aou.csv", "none (direction-free)", "dc")
  x <- one(pm[panel == pn]); add(S6, "ΔC, rs4846607 added", "Recurrence", POPL[[pn]], "Over EAU high risk + PRS", "ΔC",
    x$dC_pwp, x$dC_pwp_lo, x$dC_pwp_hi, NA, "dc", "data_ours/slc30a10_prs_model_set_reclass_aou.csv", "none (direction-free)", "dc,prs")
}
wald <- fread("data_ours/slc30a10_four_model_wald_aou.csv")[comparison == "Null + EAU + rs4846607 vs Null + EAU"]

# ---- 7. Mendelian randomisation (EUR outcomes; per 1 SD higher exposure) ----
S7 <- "7. Mendelian randomisation"
MRO <- c("Recurrence, AoU EUR SPARE" = "Recurrence, AoU EUR (SPARE)", "Occurrence, MVP EUR" = "Occurrence, MVP EUR",
         "Occurrence, UKB WGS EUR" = "Occurrence, UK Biobank WGS EUR", "Occurrence, FinnGen R12" = "Occurrence, FinnGen R12",
         "Occurrence, AoU EUR" = "Occurrence, AoU EUR")
EXL <- c(calcium = "serum calcium", manganese = "whole-blood manganese")
for (ex in names(EXL)) for (ld in c("ukb", "1000g")) {
  mr <- fread(sprintf("results/slc30a10_cis_mr_%s_%s.csv", ex, ld))[primary == TRUE]
  for (o in names(MRO)) { x <- one(mr[outcome == o])
    add(S7, sprintf("cis-MR, %s (%s)", EXL[[ex]], if (ld == "ukb") "primary" else "sensitivity: 1000 Genomes LD"), MRO[[o]], "EUR",
        sprintf("Per 1 SD higher %s; %d instrument%s", EXL[[ex]], x$n_var, if (x$n_var == 1) "" else "s"),
        if (grepl("^Rec", o)) "HR" else "OR", x$ratio, x$lo, x$hi, x$p, "ratio",
        sprintf("results/slc30a10_cis_mr_%s_%s.csv (primary)", ex, ld), "none (per SD exposure)",
        paste(c("mr", if (ld == "1000g") "mr1000g", if (ex == "calcium" && grepl("UKB", o)) "ukbca"), collapse = ","),
        fig = if (ld == "ukb") "5b-F" else "")
  }
  if ((ex == "calcium" && ld == "1000g") || (ex == "manganese" && ld == "ukb")) {      # the calcium UKB-LD file has no CLR row
    x <- one(fread(sprintf("results/slc30a10_cis_mr_%s_%s.csv", ex, ld))[grepl("^CLR", method) & outcome == "Recurrence, AoU EUR SPARE"])
    b <- as.numeric(regmatches(x$het, gregexpr("[0-9.]+", x$het))[[1]])
    add(S7, sprintf("cis-MR, %s (sensitivity: CLR, %s LD)", EXL[[ex]], if (ld == "ukb") "UK Biobank" else "1000 Genomes"),
        MRO[["Recurrence, AoU EUR SPARE"]], "EUR", sprintf("Per 1 SD higher %s; conditional instrument set", EXL[[ex]]),
        "HR, 95% CI only", NA, b[1], b[2], NA, "ratio", sprintf("results/slc30a10_cis_mr_%s_%s.csv (CLR)", ex, ld),
        "none (per SD exposure)", "mr,clr", est_txt = paste0("CI ", num(b[1], "ratio"), EN, num(b[2], "ratio")))
  }
}
cw <- fread("results/slc30a10_joint_two_signals_ukb.csv")
CW <- c(occ_meta = "Occurrence, leave-AoU-out meta-analysis", occ_mvp = "Occurrence, MVP EUR", occ_ukb = "Occurrence, UK Biobank WGS EUR",
        occ_finngen = "Occurrence, FinnGen R12", rec_pooled = "Recurrence, AoU pooled (SPARE)", rec_eur = "Recurrence, AoU EUR (SPARE)")
for (tr in names(CW)) { x <- one(cw[trait == tr & variant != "rs4846607"])
  add(S7, "Manganese lead, rs4846607 held fixed (conditional Wald ratio)", CW[[tr]], if (tr == "rec_pooled") "Trans-ancestry" else "EUR",
      "Per 1 SD higher whole-blood manganese", if (grepl("^occ", tr)) "OR" else "HR", x$cond_wald_ratio, x$cond_wald_lo, x$cond_wald_hi,
      x$cond_wald_p, "ratio", "results/slc30a10_joint_two_signals_ukb.csv", "none (per SD exposure)", "sumjoint,cwald",
      fig = if (tr %in% c("occ_mvp", "occ_ukb", "occ_finngen", "rec_eur")) "5b-F" else "") }
lw <- fread("results/slc30a10_lead_wald_calcium.csv")
STO <- c("Recurrence, AoU pooled SPARE (primary recurrence GWAS)" = "Recurrence, AoU pooled (SPARE)", MRO)
for (o in names(STO)) { x <- one(lw[outcome == o])
  add(S7, "Steiger test, serum calcium (rs4846607 alone)", STO[[o]], if (grepl("pooled", o)) "Trans-ancestry" else "EUR",
      "Calcium → stone direction", "Steiger z", x$steiger_z, NA, NA, NA, "z", "results/slc30a10_lead_wald_calcium.csv",
      "none", "steiger", est_txt = neg(num(x$steiger_z, "z"))) }
pw <- fread("results/slc30a10_mr_power.csv")
for (ex in c("Serum calcium", "Whole-blood manganese")) for (o in names(MRO)) {
  x <- one(pw[grepl(paste0("^", ex), exposure) & outcome == o])
  add(S7, sprintf("Post hoc power, %s", tolower(ex)), MRO[[o]], "EUR", sprintf("Per 1 SD %s; 80%% power, two-sided α 0.05", tolower(ex)),
      sprintf("Minimum detectable %s", x$scale), NA, NA, NA, NA, "ratio", "results/slc30a10_mr_power.csv", "none", "power",
      est_txt = sprintf("≥ %s or ≤ %s", num(x$detectable_above, "ratio"), num(x$detectable_below, "ratio"))) }

tab <- rbindlist(R)
stopifnot(!anyNA(tab$estimate))

# ---- Part 12b. Fine-mapping and colocalisation ----
rs_map <- unique(fread("data_public/GCST90468065.region.tsv")[grepl("^rs", rsid), .(bp = base_pair_location, rsid)], by = "bp")
KNOWN <- c(`219919846` = "rs4846607", `219900937` = "rs6541114", `219912111` = "rs3011", `219925394` = "rs12080020",
           `219909237` = "rs1891562", `219983387` = "rs5030754", `219899807` = "rs11282751", `219866412` = "1:220039754_TG_T")
vlab <- function(bp) vapply(as.integer(bp), function(b) {
  k <- KNOWN[as.character(b)]; if (!is.na(k)) return(unname(k))
  r <- rs_map[bp == b, rsid]; if (length(r)) r[1] else sprintf("chr1:%s", format(b, big.mark = ","))
}, "")
TL <- c(calcium = "Serum calcium (UK Biobank)", manganese = "Whole-blood manganese", occ_ukb = "Occurrence, UK Biobank WGS EUR",
        occ_mvp = "Occurrence, MVP EUR", occ_finngen = "Occurrence, FinnGen R12", occ_meta = "Occurrence, leave-AoU-out meta-analysis",
        rec_pooled = "Recurrence, AoU pooled (SPARE)", rec_eur = "Recurrence, AoU EUR (SPARE)")
pct <- function(x) ifelse(x < 0.005, "<1%", sprintf("%.0f%%", 100 * x))
# ---- A. credible sets ----
cs <- fread("results/slc30a10_susie_cs.csv"); cs_none <- cs[cs == "none", trait]
A <- cs[cs != "none"][order(match(trait, names(TL)), cs)]
tabA <- A[, .(c1 = TL[trait], c2 = cs, c3 = as.character(size), c4 = vlab(lead_bp), c5 = vapply(lead_pip, pp, ""),
              c6 = sprintf("%.2f", purity_min_abs_r),
              c7 = ifelse(contains_rs4846607, sprintf("Yes (PIP %s)", vapply(pip_rs4846607, function(v) pp(v), "")), "No"),
              c8 = ifelse(contains_rs6541114, "Yes", "No"))]
krig <- fread("results/slc30a10_susie_kriging.csv"); stopifnot(all(krig$n_outlier == 0))
# ---- B. coloc.susie ----
cos <- fread("results/slc30a10_coloc_susie.csv")
n_tested <- nrow(cos); n_nopost <- cos[is.na(PP.H4.abf), .N]
cos[, `:=`(bp1 = as.integer(sub(":.*", "", hit1)), bp2 = as.integer(sub(":.*", "", hit2)))]
B <- cos[!is.na(PP.H4.abf) & PP.H4.abf >= 0.5][order(-PP.H4.abf)]
tabB <- B[, .(c1 = TL[trait1], c2 = vlab(bp1), c3 = TL[trait2], c4 = vlab(bp2), c5 = vapply(PP.H3.abf, pp, ""), c6 = vapply(PP.H4.abf, pp, ""))]
cmeta <- one(cos[trait1 == "calcium" & trait2 == "occ_meta" & bp2 == LEAD])
# ---- C. coloc.abf ----
abf <- fread("results/slc30a10_coloc_abf.csv")
C <- dcast(abf, trait1 + trait2 + nsnps ~ p12, value.var = c("H3", "H4"))
top <- abf[p12 == 1e-5, .(trait1, trait2, top_shared, top_PP)]
C <- top[C, on = c("trait1", "trait2")]
setnames(C, c("H3_1e-05", "H4_1e-05", "H3_5e-06", "H4_5e-06"), c("H3a", "H4a", "H3b", "H4b"))
C[, grp := fifelse(trait1 == "calcium" & trait2 != "manganese" , "Serum calcium with stone occurrence and recurrence",
          fifelse(trait1 == "manganese" | trait2 == "manganese", "Whole-blood manganese with serum calcium and stones",
                  "Stone occurrence with stone recurrence"))]
GORD <- c("Serum calcium with stone occurrence and recurrence", "Whole-blood manganese with serum calcium and stones",
          "Stone occurrence with stone recurrence")
C[, o2 := match(trait2, names(TL))][, o1 := match(trait1, names(TL))]
C <- C[order(match(grp, GORD), o2, o1)]
stopifnot(nrow(C) == 21)
tabC <- C[, .(grp, c1 = TL[trait1], c2 = TL[trait2], c3 = format(nsnps, big.mark = ","), c4 = vapply(H3a, pp, ""), c5 = vapply(H4a, pp, ""),
              c6 = vapply(H3b, pp, ""), c7 = vapply(H4b, pp, ""),
              c8 = sprintf("%s (%s)", vlab(as.integer(sub(":.*", "", top_shared))), vapply(top_PP, pp, "")))]
# ---- D. HyPrColoc ----
hy <- fread("results/slc30a10_hyprcoloc.csv"); hg <- fread("results/slc30a10_hyprcoloc_grid.csv")
HLAB <- c(rec_pooled = "recurrence (AoU pooled)", rec_eur = "recurrence (AoU EUR)", occ_meta = "occurrence (meta-analysis)",
          occ_ukb = "occurrence (UK Biobank)", occ_mvp = "occurrence (MVP)", occ_finngen = "occurrence (FinnGen)",
          calcium = "serum calcium", manganese = "whole-blood manganese")
SETTR <- list(main = c("rec_pooled", "occ_meta", "calcium", "manganese"),
              cohorts = c("rec_eur", "occ_ukb", "occ_mvp", "occ_finngen", "calcium", "manganese"))
stab <- function(set, codes) { prs <- combn(codes, 2, simplify = FALSE)
  min(vapply(prs, function(p) hg[trait_set == set & ((trait1 == p[1] & trait2 == p[2]) | (trait1 == p[2] & trait2 == p[1])), share_clustered][1], 0)) }
D <- hy[traits != "None"]
D[, codes := lapply(strsplit(traits, ",\\s*"), trimws)]
D[, members := vapply(codes, function(cd) paste(HLAB[cd], collapse = ", "), "")]
D[, stable := mapply(function(s, cd) stab(s, cd), trait_set, codes)]
D[, out := mapply(function(s, st) { inc <- unlist(D[trait_set == s & setting == st, codes]); paste(HLAB[setdiff(SETTR[[s]], inc)], collapse = ", ") },
                  trait_set, setting)]
D[, cand := vlab(as.integer(sub(":.*", "", candidate_snp)))]
tabD <- D[, .(c1 = fifelse(trait_set == "main", "Main", "Cohort"),
              c2 = fifelse(setting == "primary", "Default (prior.c 0.02)", "p12 = 10⁻⁵ (matches coloc.abf)"),
              c3 = members, c4 = sprintf("%s (%s); rs4846607 %s", cand, pct(posterior_explained_by_snp), pct(posterior_explained_by_lead)),
              c5 = vapply(posterior_prob, pp, ""), c6 = sprintf("%d/25", round(25 * stable)), c7 = out)]
nvar <- unique(hy[, .(trait_set, n_variants)])
# two-trait HyPrColoc at p12 = 1e-5 beside coloc.abf PP.H4 (pairs coloc.abf also ran)
hpp <- unique(fread("results/slc30a10_hyprcoloc_pairs.csv")[!is.na(coloc_abf_H4)], by = c("trait1", "trait2"))[, d := hyprcoloc_posterior - coloc_abf_H4]
hp_big <- hpp[abs(d) > 0.05]
hp_txt <- sprintf("Two-trait HyPrColoc (p12 = 10\u207b\u2075) agreed with coloc.abf PP.H4 within 0.05 for %d of %d pairs; the others: %s.",
                  nrow(hpp) - nrow(hp_big), nrow(hpp),
                  paste(hp_big[, sprintf("%s \u00d7 %s %s vs %s", HLAB[trait1], HLAB[trait2], sprintf("%.2f", hyprcoloc_posterior), sprintf("%.2f", coloc_abf_H4))], collapse = "; "))

# ---- Footnotes (Part 12a): letters in order of first use ----
m5 <- function(d, g) { r <- d[copies_G == g & time <= 5][which.max(time)]; sprintf("%.2f", r$est) }
NB <- function(pn) one(wald[panel == pn])
jl_alp <- fread("data_ours/slc30a10_labs_joint_aou.csv")[analyte == "Alkaline phosphatase (U/L)" & sample == "All WGS participants" &
           scale == "SD (inverse-normal)" & pair == "rs4846607 + rs6541114" & model == "joint" & population == "All ancestries (ancestry-adjusted)"]
j46 <- one(jl_alp[snp == "rs4846607"]); j65 <- one(jl_alp[snp == "rs6541114"])
d125t <- one(lb[analyte == "1,25-dihydroxyvitamin D (pg/mL)" & population == "All ancestries (ancestry-adjusted)"])
d125a <- one(fread("data_ours/slc30a10_labs_by_genotype_aou.csv")[snp == "rs4846607" & sample == "All WGS participants" &
         scale == "SD (inverse-normal)" & population == "AMR" & analyte == "1,25-dihydroxyvitamin D (pg/mL)"])
ar <- range(unlist(alone_range))
aba <- fread("results/slc30a10_allbyall_gene_burden.csv", select = "pvalue", showProgress = FALSE)
NOTES <- c(
  gtex = "GTEx v10 normalised effect size (NES), reported for the ALT allele (A) and flipped to G; 95% CI from the GTEx standard error. Nominal look-ups (GTEx portal API v2); none reaches GTEx eGene significance.",
  pub = "Published effects for the A allele (Loya 2025 summary statistics; FinnGen R12, UK Biobank and BioBank Japan PheWebs) flipped to G; binary traits as OR = exp(−log-OR per A).",
  ukbca = "The serum calcium GWAS (Loya et al., 2025) is UK Biobank and overlaps the UK Biobank occurrence sample.",
  alp = sprintf("In joint models with the manganese lead (all AoU WGS participants, trans-ancestry; section 4), alkaline phosphatase was attributed mainly to rs6541114: rs4846607 per G %s, p %s; rs6541114 per T %s, p %s.",
              neg(sprintf("%.3f", -j46$beta)), pfmt(j46$p), neg(sprintf("%.3f", j65$beta)), pfmt(j65$p)),
  pwp = "Prentice–Williams–Peterson (PWP) gap-time Cox model stratified by event number (Breslow ties), robust standard errors clustered on participant, every recurrence over the whole follow-up (uncapped intervals, as the SPARE GWAS); adjusted for EAU high-risk status (updated at each stone) and, in trans-ancestry models, genetic ancestry group. Not adjusted for age, sex or principal components. HRs per copy of G are the inverse of the per-A estimates in the 16_slc30a10 outputs.",
  anc = "Trans-ancestry = all AoU stone formers with WGS (all genetic ancestry groups), adjusted for predicted genetic ancestry group.",
  geno = "Codominant model: AG and GG each vs AA (two copies of the protective allele), so both read for the risk allele G. A genotype group was fitted only with at least 20 participants and 20 recurrences, and the AA reference likewise; EAS, MID and SAS did not meet this and are not shown (no counts given). Figure 5b panel B shows trans-ancestry, EUR, AFR and AMR.",
  femeta = sprintf("Inverse-variance fixed-effect meta-analysis of the AFR, AMR and EUR codominant estimates (heterogeneity Q p: AG vs AA %s; GG vs AA %s). Not drawn in figure 5b.",
                   pfmt(FEQ[["AG vs AA"]]), pfmt(FEQ[["GG vs AA"]])),
  spare = "Look-up of rs4846607 in the pooled (trans-ancestry) SPARE recurrent-event GWAS of AoU stone formers; HR = exp(β) from the summary statistics, β already in the risk-allele (G) direction.",
  spareanc = "Ancestry-specific SPARE recurrent-event GWAS (AoU) at rs4846607; HR = exp(log-HR approximation per G), Wald 95% CI, p from the saddle-point approximation. Built but not drawn in figure 5b.",
  mcf = sprintf("Nelson–Aalen mean cumulative function (MCF) of recurrences from the index stone (counting-process intervals, uncapped), by rs4846607 genotype, all genetic ancestries pooled; value of the step function at 1–5 years; 95%% CI from the robust (participant-clustered) standard error on the log scale. Descriptive: not adjusted for ancestry or any covariate. European ancestry at 5 years: GG %s, AG %s, AA %s. Means, not counts.",
                m5(mcfe, 2), m5(mcfe, 1), m5(mcfe, 0)),
  ca = "Stone formers with both a total and an albumin-adjusted serum calcium median; the PWP model with the person's median calcium (per 1 mg/dL) added, and genetic ancestry group in trans-ancestry; NOT EAU-adjusted. Same participants with and without calcium. The median spans the whole record, so this checks whether the HR moves; it is not a mediation analysis.",
  cond = sprintf("rs4846607 fitted jointly with each other regional signal, or with rs6541114, rs2795312 and rs5030754 together (the EPRS1 kidney-eQTL variant and the second occurrence credible set), on the participants with complete genotypes for all variants in the model; fitted only with at least 20 carriers of each counted allele and 20 recurrences. rs4846607 alone in these pair samples: HR per G %s–%s. Other variants per the allele named. Figure 5b panel C draws the EUR rs4846607-G rows.",
                 sprintf("%.2f", ar[1]), sprintf("%.2f", ar[2])),
  sumjoint = "Joint estimates from marginal summary statistics and UK Biobank LD (PolyFun matrices; Yang et al., 2012). Manganese lead rs6541114 (T); where an outcome GWAS lacked it, the strongest manganese variant present was used (rs1776029 for the meta-analysis, FinnGen and EUR recurrence; 1:219905486 for UK Biobank).",
  catalog = "GWAS Catalog sweep (±250 kb; calcium axis, manganese/blood, kidney function, stones, bone; p < 5 × 10⁻⁸): the one Catalog-only signal in LD with rs4846607, rs2647462 (heel bone mineral density; r² 0.11), conditioned out with UK Biobank LD (AoU in-sample LD for recurrence). Each cell gives the marginal estimate (published summary statistics) → the estimate conditional on rs2647462 (GCTA-COJO approach; Yang et al., 2012); p is for rs4846607 after conditioning. The SPARE HR is approximated from the score statistic. In pooled recurrence rs2647462 has r² 0.09 and was compared directly (|z| 2.2 vs 3.87), not conditioned.",
  lab = "All unrelated, QC-passed AoU WGS participants with EHR data: per-person median of each lab (inpatient, emergency and age < 18 measurements excluded), rank-based inverse-normal transformed within each fitted sample (SD units); linear regression on allele dosage adjusted for age at the census, sex and genetic principal components 1–10, plus genetic ancestry group in trans-ancestry. Fitted only with at least 100 participants; the three 16_slc30a10 variants (rs4846607, rs3011, rs6541114) are fitted on the same people. 20 analytes were tested (Bonferroni threshold p < 0.0025).",
  urine = "24-h and spot urines are ordered selectively (mostly in stone formers): exploratory.",
  d125 = sprintf("1,25-dihydroxyvitamin D in EUR is unconfirmed: trans-ancestry %s SD (p %s) and AMR %s SD (p %s, opposite direction).",
                 ci(-d125t$beta, -d125t$hi, -d125t$lo, "sd"), pfmt(d125t$p), ci(-d125a$beta, -d125a$hi, -d125a$lo, "sd"), pfmt(d125a$p)),
  labjoint = "rs4846607 and rs6541114 fitted alone and together on the same participants (complete genotypes for both). rs4846607 alone is the additive row above (identical sample and model). Figure 5b panel E draws albumin-adjusted calcium, PTH, alkaline phosphatase and eGFR.",
  phewas = "Nominal associations from the PheWebs (about 5,600 tests per variant); none reaches p < 10⁻⁵. No association with manganese phenotypes (parkinsonism, dystonia, liver disease, polycythaemia, haemoglobin).",
  pv = sprintf("Carriers of rare (AF < 0.01) predicted-damaging SLC30A10 variants (CADD ≥ 20, or ClinVar pathogenic/likely pathogenic; all in the exome callset, so the exome-only set gives identical results) and of Thr95Ile (rs188273166), vs non-carriers. Occurrence and labs: unrelated, QC-passed WGS participants with EHR data, logistic or linear regression adjusted for age, sex and PC1–10 (+ ancestry group); recurrence: PWP gap-time model, EAU-adjusted. A model was fitted only if every carrier × outcome cell had at least 20 people; Thr95Ile recurrence did not meet this. Public AoU All by All SLC30A10 gene-burden tests (CDR v8; %s tests): none reached Bonferroni significance (smallest p %s, not a stone, calcium or bone-turnover phenotype).",
               format(nrow(aba), big.mark = ","), pfmt(min(aba$pvalue, na.rm = TRUE))),
  pvctrl = "Positive control: Thr95Ile raises ALT, AST and haematocrit in published data (Ward 2021; Seidelin 2022).",
  dc = sprintf("Difference in Harrell's C for the PWP model (pairs within event number; 5-fold cross-validated linear predictors, 200 participant-bootstrap CI) with versus without rs4846607 dosage (standardised within ancestry); Null model = age at first stone, sex, PC1–10 (+ ancestry group). rs4846607 was discovered in the same AoU stone formers, so these are upper bounds. Wald test for rs4846607 over EAU: trans-ancestry p %s, EUR p %s.",
               pfmt(NB("All ancestries")$p), pfmt(NB("EUR")$p)),
  prs = "PRS = the Updated MA (leave-AoU-out meta-analysis, newma_xaou) LDpred2-auto score applied to the full AoU cohort, not the train/test score.",
  mr = "Two-sample cis-MR: instruments from the exposure GWAS (serum calcium, UK Biobank, Loya et al., 2025, standardised; whole-blood manganese, HUNT, MoBa and PIVUS, Moksnes et al., 2024, rank inverse-normal transformed) within ±250 kb, LD-pruned at r² ≤ 0.1, random-effects inverse-variance weighted estimate with the LD matrix (primary: UK Biobank PolyFun LD, about 337,000 British-ancestry participants). European-ancestry outcomes to match the LD reference; recurrence = AoU EUR SPARE GWAS. Instrument counts are numbers of variants.",
  mr1000g = "Sensitivity: the same analysis with 1000 Genomes high-coverage EUR LD (503 people).",
  clr = "Conditional likelihood ratio (CLR) test on the conditional (COJO-style) instrument set; weak-instrument robust; gives a confidence interval only.",
  cwald = "Conditional Wald ratio: joint effect of the manganese lead on stones divided by its joint effect on manganese, i.e. genetically higher manganese with the rs4846607 haplotype held fixed. Figure 5b panel F draws the EUR recurrence, MVP, UK Biobank and FinnGen rows.",
  steiger = "Steiger z for rs4846607 as the only calcium instrument (calcium on the liability scale of the stone trait); a negative z means the variant explains more variance in the stone trait than in serum calcium, so serum calcium cannot be the main pathway.",
  power = "Post hoc: the smallest per-SD effect detectable with 80% power at two-sided α 0.05, given the variance in the exposure explained by the primary instrument set and the outcome sample size.")
used <- unique(unlist(strsplit(tab$note[tab$note != ""], ",")))
stopifnot(all(used %in% names(NOTES)))
LETS <- c(letters, paste0(letters, letters)); stopifnot(length(used) <= length(LETS))
new <- setNames(LETS[seq_along(used)], used)
tab[, note_letters := vapply(strsplit(note, ","), function(k) if (!length(k)) "" else paste(new[k], collapse = ","), "")]
NOTES_A <- setNames(NOTES[used], new[used])

# ---- CSV (long; Part 12a rows with numeric columns; Part 12b rows in generic columns with a header row per table) ----
csvA <- tab[, .(part = "12a", subtable = "", section, row_type = "estimate", col1 = analysis, col2 = outcome, col3 = population,
                col4 = coding, col5 = type, col6 = estimate, col7 = p_txt, col8 = "", footnotes = note_letters,
                est, lo, hi, p, flip, source, figure, suppressed)]
hdr <- function(sub, cols) data.table(part = "12b", subtable = sub, section = "", row_type = "header",
                                     col1 = cols[1], col2 = cols[2], col3 = cols[3], col4 = cols[4], col5 = cols[5],
                                     col6 = cols[6], col7 = if (length(cols) > 6) cols[7] else "", col8 = if (length(cols) > 7) cols[8] else "")
b12 <- function(sub, sec, d, src) { d <- copy(d); for (k in paste0("c", 1:8)) if (!k %in% names(d)) d[[k]] <- ""
  d[, .(part = "12b", subtable = sub, section = sec, row_type = "estimate", col1 = c1, col2 = c2, col3 = c3, col4 = c4, col5 = c5,
        col6 = c6, col7 = c7, col8 = c8, source = src)] }
HA <- c("Trait", "Credible set", "Variants", "Lead variant", "Lead PIP", "Purity (minimum absolute r)", "Contains rs4846607", "Contains rs6541114")
HB <- c("Trait 1", "Credible set (lead)", "Trait 2", "Credible set (lead)", "PP.H3", "PP.H4")
HC <- c("Trait 1", "Trait 2", "Variants", "PP.H3 (p12 = 10⁻⁵)", "PP.H4 (p12 = 10⁻⁵)", "PP.H3 (p12 = 5 × 10⁻⁶)",
        "PP.H4 (p12 = 5 × 10⁻⁶)", "Top shared variant (posterior)")
HD <- c("Trait set", "Prior", "Traits in the cluster", "Candidate variant (share of posterior)", "Posterior", "Stable in (of 25 settings)",
        "Not in any cluster")
csvB <- rbindlist(list(
  hdr("A. Credible sets", HA), b12("A. Credible sets", "", tabA, "results/slc30a10_susie_cs.csv"),
  hdr("B. coloc.susie", HB), b12("B. coloc.susie", "", tabB, "results/slc30a10_coloc_susie.csv"),
  hdr("C. coloc.abf", HC), b12("C. coloc.abf", "", tabC[, -"grp"], "results/slc30a10_coloc_abf.csv")[, section := tabC$grp],
  hdr("D. HyPrColoc", HD), b12("D. HyPrColoc", "", tabD, "results/slc30a10_hyprcoloc.csv; results/slc30a10_hyprcoloc_grid.csv")), fill = TRUE)
out_csv <- rbind(csvA, csvB, fill = TRUE)
# no AoU counts in any printed column (instrument / variant counts are not participant counts)
stopifnot(!any(grepl("\\bn\\s*=|\\bN\\s*=|participants?\\s*[0-9]|events?\\s*[0-9]|cases?\\s*[0-9]|carriers?\\s*[0-9]|recurrences\\s+in",
                     unlist(out_csv[, paste0("col", 1:8), with = FALSE]), ignore.case = TRUE)))
# GWAS Catalog accessions only in the provenance (source) column, never in displayed text
stopifnot(!any(grepl("GCST", unlist(out_csv[, c(paste0("col", 1:8), "section", "subtable"), with = FALSE]))))
fwrite(out_csv, OUT_CSV, bom = TRUE)

# ---- Report: rows, duplicates and suppressed cells ----
cat("\nPart 12a rows per section:\n"); print(tab[, .(rows = .N, suppressed = sum(suppressed), figure_plotted = sum(figure != "")), by = section])
cat(sprintf("Part 12b: A %d credible sets | B %d of %d coloc.susie pairs shown (%d returned no posterior) | C %d coloc.abf pairs | D %d HyPrColoc clusters\n",
            nrow(tabA), nrow(tabB), n_tested, n_nopost, nrow(tabC), nrow(tabD)))
cat("\nDuplicates merged (kept vs dropped):\n"); print(rbindlist(DUP))
cat("\nSuppressed cells (n < 20; counts not shown):\n"); for (s in SUPPRESSED) cat("  ", s, "\n")

# ---- Word document: pandoc pipe tables -> docx, then python -I: 9-pt table text, section rows (marked §) merged + bold ----
cell <- function(x) gsub("|", "/", x, fixed = TRUE)
SEC_ROW <- function(txt, k) paste0("| §**", cell(txt), "** |", strrep(" |", k - 1))
pipe_rows <- function(d) apply(d, 1, function(r) paste0("| ", paste(cell(r), collapse = " | "), " |"))
md_head <- function(h, w) c(paste0("| ", paste(h, collapse = " | "), " |"), paste0("|", paste0(":", strrep("-", w), collapse = "|"), "|"))
mdA <- md_head(c("Analysis", "Outcome / exposure", "Population", "Comparison / coding", "Estimate type", "Estimate (95% CI)", "p"),
               c(22, 26, 14, 30, 12, 20, 10))
for (s in unique(tab$section)) {
  mdA <- c(mdA, SEC_ROW(s, 7))
  d <- tab[section == s]
  mdA <- c(mdA, d[, sprintf("| %s%s | %s | %s | %s | %s | %s | %s |", cell(analysis), ifelse(note_letters == "", "", paste0("^", note_letters, "^")),
                            cell(outcome), cell(population), cell(coding), cell(type), cell(estimate), p_txt)])
}
mdB <- md_head(HB, c(26, 18, 26, 18, 8, 8)); mdB <- c(mdB, pipe_rows(tabB))
mdC <- md_head(HC, c(24, 24, 8, 10, 10, 10, 10, 18))
for (g in GORD) mdC <- c(mdC, SEC_ROW(g, 8), pipe_rows(tabC[grp == g, -"grp"]))
fnA <- as.vector(rbind(paste0("^", names(NOTES_A), "^ ", NOTES_A), ""))
abbrA <- paste("AFR, African ancestry; ALP, alkaline phosphatase; ALT, alanine aminotransferase; AMR, admixed American ancestry; AoU, All of Us;",
  "AST, aspartate aminotransferase; CI, confidence interval; CLR, conditional likelihood ratio; ΔC, difference in Harrell's C;",
  "EAS, East Asian ancestry; EAU, European Association of Urology; EHR, electronic health record; eGFR, estimated glomerular filtration rate;",
  "eQTL, expression quantitative trait locus; EUR, European ancestry; GTEx, Genotype-Tissue Expression project; GWAS, genome-wide association study;",
  "HR, hazard ratio; LD, linkage disequilibrium; MCF, mean cumulative function; MID, Middle Eastern ancestry; MR, Mendelian randomisation;",
  "MVP, Million Veteran Program; NES, normalised effect size; OR, odds ratio; PC, genetic principal component; PRS, polygenic risk score;",
  "PTH, parathyroid hormone; PWP, Prentice–Williams–Peterson; SAS, South Asian ancestry; SD, standard deviation;",
  "SPARE, saddle-point-approximation recurrent-event GWAS method; WGS, whole-genome sequencing.")
noteB <- c(
  paste0("**A.** SuSiE-RSS (L = 5, 95% coverage, minimum absolute correlation 0.5) on summary statistics within ±250 kb of rs4846607, ",
         "with UK Biobank LD (PolyFun matrices, about 337,000 British-ancestry participants) regularised by the estimated LD mismatch; ",
         "recurrence used in-sample AoU LD (EUR or pooled stone formers). kriging_rss flagged no variant in any trait. PIP = posterior inclusion probability; ",
         "purity = minimum absolute correlation between members. ",
         sprintf("No credible set for: %s (recurrence too weakly associated to fine-map; the UK Biobank occurrence file has fewer variants in the region). ",
                 paste(TL[cs_none], collapse = "; ")),
         "Serum calcium L1 (219.899–219.912 Mb) contains rs3011 (r² 0.87 with rs4846607) but not rs4846607; the occurrence meta-analysis L2 is the weak EPRS1 signal rs5030754 (r² 0.03)."),
  "",
  paste0("**B.** coloc.susie (default priors p1 = p2 = 10⁻⁴, p12 = 10⁻⁵) for every pair of credible sets; PP.H3 = posterior probability of distinct ",
         sprintf("causal variants, PP.H4 = of a shared causal variant. Shown: the %d of %d credible-set pairs with PP.H4 ≥ 0.5 (%d pairs, all with the manganese set, returned no posterior). ",
                 nrow(tabB), n_tested, n_nopost),
         sprintf("Serum calcium L1 × occurrence meta-analysis L1 (the rs4846607 set): PP.H4 %s, PP.H3 %s; both sets lie on the rs4846607 haplotype (r² 0.77–0.87), ",
                 pp(cmeta$PP.H4.abf), pp(cmeta$PP.H3.abf)),
         "so this reflects within-haplotype resolution rather than distinct signals. Every manganese pair: PP.H3 ≥ 0.99."),
  "",
  paste0("**C.** coloc.abf (single causal variant per trait; p1 = p2 = 10⁻⁴) over the same window, p12 = 10⁻⁵ primary and 5 × 10⁻⁶ sensitivity; ",
         "recurrence is shown here because it has no credible set. Variants = variants shared by the two GWAS. Top shared variant = highest SNP posterior under H4."),
  "",
  paste0("**D.** HyPrColoc on variants in every trait of the set with UK Biobank MAF ≥ 0.5% (",
         sprintf("main set %s variants; cohort set %s). ", nvar[trait_set == "main", n_variants], nvar[trait_set == "cohorts", n_variants]),
         "Main set: AoU pooled recurrence, leave-AoU-out occurrence meta-analysis, serum calcium, whole-blood manganese. Cohort set: AoU EUR recurrence, ",
         "UK Biobank, MVP and FinnGen occurrence, serum calcium, whole-blood manganese. Posterior = posterior probability that all traits in the cluster share ",
         "a causal variant. rs3011 (the calcium lead; multi-allelic) is missing from the AoU and meta-analysis files, so rs1891562 (r² 0.81 with rs4846607) ",
         "takes its place as candidate. Stability = number of 25 prior × threshold settings (prior.c 0.005–0.1; regional and alignment thresholds 0.5–0.9) ",
         "in which every pair of the cluster's traits clustered together. ", hp_txt),
  "",
  paste("GWAS, genome-wide association study; LD, linkage disequilibrium; MAF, minor allele frequency; MVP, Million Veteran Program; PIP, posterior",
        "inclusion probability; PP, posterior probability; SPARE, saddle-point-approximation recurrent-event GWAS method; AoU, All of Us; EUR, European ancestry."))
GEN <- paste0("rs4846607 is chr1:219,919,846 G>A (GRCh38), intronic in *SLC30A10*; G is the stone-risk allele. Every estimate is per copy of G unless the row says otherwise ",
         "(genotype comparisons; MR per SD of exposure; other variants per the allele named; rare variants per carrier). All of Us (AoU) results show no counts; ",
         "an estimate from a group of fewer than 20 participants is marked 'not shown (n < 20)'. Trans-ancestry = all AoU genetic ancestry groups combined.")
md <- c("**Supplementary Table 12.** Effect estimates, fine-mapping and colocalisation at rs4846607 (*SLC30A10*).", "", GEN, "",
  "**Part 12a. Effect estimates**", "", mdA, "", fnA, abbrA, "",
  "```{=openxml}", "<w:p><w:r><w:br w:type=\"page\"/></w:r></w:p>", "```", "",
  "**Part 12b. Fine-mapping and colocalisation (European ancestry unless stated; ±250 kb of rs4846607)**", "",
  "**A. Credible sets (SuSiE, 95%)**", "", c(md_head(HA, c(26, 6, 6, 14, 8, 8, 12, 10)), pipe_rows(tabA)), "",
  "**B. Colocalisation of credible sets (coloc.susie), pairs with PP.H4 ≥ 0.5**", "", mdB, "",
  "**C. Single-variant colocalisation (coloc.abf), including stone recurrence**", "", mdC, "",
  "**D. Multi-trait colocalisation (HyPrColoc): clusters of traits sharing a causal variant**", "",
  c(md_head(HD, c(8, 16, 30, 24, 8, 10, 24)), pipe_rows(tabD)), "", noteB)
stopifnot(!any(grepl("GCST", md)))        # no GWAS Catalog accessions in the displayed text (cite author/year)
tmd <- tempfile(fileext = ".md"); writeLines(md, tmd, useBytes = TRUE)
stopifnot(system2(PANDOC, c(shQuote(tmd), "-f", "markdown", "-t", "docx", "-o", shQuote(OUT_DOCX))) == 0)
py <- tempfile(fileext = ".py")
writeLines(c("import sys, zipfile, re, shutil",
             "f = sys.argv[1]; tmp = f + '.tmp'; zin = zipfile.ZipFile(f); xml = zin.read('word/document.xml').decode()",
             "SZ = '<w:sz w:val=\"18\" /><w:szCs w:val=\"18\" />'",
             "def merge(tr):",
             "    if '\\u00a7' not in tr: return tr",
             "    tr = tr.replace('\\u00a7', '')",
             "    cells = re.findall(r'<w:tc>.*?</w:tc>', tr, flags=re.S)",
             "    first = cells[0]",
             "    g = '<w:tcPr><w:gridSpan w:val=\"%d\" /></w:tcPr>' % len(cells)",
             "    if '<w:tcPr />' in first: first = first.replace('<w:tcPr />', g, 1)",
             "    elif '<w:tcPr>' in first: first = first.replace('<w:tcPr>', '<w:tcPr><w:gridSpan w:val=\"%d\" />' % len(cells), 1)",
             "    else: first = first.replace('<w:tc>', '<w:tc>' + g, 1)",
             "    head = tr[:tr.index(cells[0])]; tail = tr[tr.rindex(cells[-1]) + len(cells[-1]):]",
             "    return head + first + tail",
             "def fix(t):",
             "    t = re.sub(r'<w:tr>.*?</w:tr>', lambda m: merge(m.group(0)), t, flags=re.S)",
             "    t = re.sub(r'<w:rPr>', '<w:rPr>' + SZ, t)",
             "    return re.sub(r'<w:r>(?!<w:rPr>)', '<w:r><w:rPr>' + SZ + '</w:rPr>', t)",
             "xml = re.sub(r'<w:tbl>.*?</w:tbl>', lambda m: fix(m.group(0)), xml, flags=re.S)",
             "LS = ('<w:sectPr><w:pgSz w:w=\"16838\" w:h=\"11906\" w:orient=\"landscape\" />'",
             "      '<w:pgMar w:top=\"1021\" w:right=\"1021\" w:bottom=\"1021\" w:left=\"1021\" w:header=\"567\" w:footer=\"567\" w:gutter=\"0\" /></w:sectPr>')",
             "xml, k = re.subn(r'<w:sectPr\\b(?:[^>]*/>|.*?</w:sectPr>)(?=\\s*</w:body>)', LS, xml, flags=re.S)",
             "if k == 0: xml = xml.replace('</w:body>', LS + '</w:body>')",
             "zout = zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED)",
             "for it in zin.infolist(): zout.writestr(it, xml.encode() if it.filename == 'word/document.xml' else zin.read(it.filename))",
             "zout.close(); zin.close(); shutil.move(tmp, f)"), py)
stopifnot(system2("python3", c("-I", shQuote(py), shQuote(OUT_DOCX))) == 0)
cat("\nwrote", OUT_CSV, "and", OUT_DOCX, "\n")

# ---- Split version (as the UMOD Supplementary Table 11 split) ----
# Six stand-alone tables, each with only the footnotes its rows use (re-lettered a, b, ... per table), the shared general note and abbreviations.
# 12a expression, published associations, other phenotypes, rare variants (sections 1, 5)
# 12b stone recurrence in AoU + prognostic value (sections 2, 6)     12c calcium adjustment, conditional/joint models (3)
# 12d biochemistry (4)     12e Mendelian randomisation (7)     12f fine-mapping and colocalisation (Part 12b)
# The integrated document above is also written; split files are slc30a10_supp_table12{a..f}.docx.
SPLIT_SEC <- list(a = c(S1, S5), b = c(S2, S6), c = S3, d = S4, e = S7)
XREF <- c("section 4" = "Supplementary Table 12d")                 # cross-references inside footnotes
build_doc <- function(lines, out, self = "") {
  if (any(XREF == self)) lines <- gsub(paste0("; ", names(XREF)[XREF == self]), "", lines, fixed = TRUE)   # no self-reference
  for (k in names(XREF)) lines <- gsub(k, XREF[[k]], lines, fixed = TRUE)
  stopifnot(!any(grepl("GCST", lines)), !any(grepl("[Ss]ections? [0-9]", lines)), !any(grepl("Part 12", lines)))
  t1 <- tempfile(fileext = ".md"); writeLines(lines, t1, useBytes = TRUE)
  stopifnot(system2(PANDOC, c(shQuote(t1), "-f", "markdown", "-t", "docx", "-o", shQuote(out))) == 0)
  stopifnot(system2("python3", c("-I", shQuote(py), shQuote(out))) == 0)
}
split_rows <- function(secs) {
  d <- copy(tab[section %in% secs]); d[, section := factor(section, secs)]; setorder(d, section)
  used <- unique(unlist(strsplit(d$note[d$note != ""], ",")))
  lt <- setNames(LETS[seq_along(used)], used)
  d[, nl := vapply(strsplit(note, ","), function(k) if (!length(k)) "" else paste(lt[k], collapse = ","), "")]
  rows <- md_head(c("Analysis", "Outcome / exposure", "Population", "Comparison / coding", "Estimate type", "Estimate (95% CI)", "p"),
                  c(22, 26, 14, 30, 12, 20, 10))
  for (s in secs) rows <- c(rows, SEC_ROW(sub("^[0-9]+\\. ", "", s), 7),
    d[section == s, sprintf("| %s%s | %s | %s | %s | %s | %s | %s |", cell(analysis), ifelse(nl == "", "", paste0("^", nl, "^")),
                            cell(outcome), cell(population), cell(coding), cell(type), cell(estimate), p_txt)])
  list(rows = rows, notes = as.vector(rbind(paste0("^", lt, "^ ", NOTES[used]), "")), n = nrow(d))
}
TITLES <- c(a = "Expression, published associations, other phenotypes and rare SLC30A10 variants: rs4846607 (*SLC30A10*)",
            b = "Effect of rs4846607 (*SLC30A10*) on kidney stone recurrence and its prognostic value in All of Us",
            c = "rs4846607 (*SLC30A10*) and stone recurrence adjusted for serum calcium and the other regional signals; conditional and joint models",
            d = "Effect of rs4846607 (*SLC30A10*) on serum calcium, its regulators, kidney function and urine in All of Us",
            e = "Cis-Mendelian randomisation of serum calcium and whole-blood manganese on kidney stone occurrence and recurrence at the SLC30A10 locus")
split_n <- c()
for (k in names(SPLIT_SEC)) {
  z <- split_rows(SPLIT_SEC[[k]]); split_n[k] <- z$n
  build_doc(c(sprintf("**Supplementary Table 12%s.** %s.", k, TITLES[[k]]), "", GEN, "", z$rows, "", z$notes, abbrA),
            sprintf("slc30a10_supp_table12%s.docx", k), self = paste0("Supplementary Table 12", k))
}
build_doc(c("**Supplementary Table 12f.** Fine-mapping and colocalisation at rs4846607 (*SLC30A10*) (European ancestry unless stated; ±250 kb of rs4846607).", "",
            "**A. Credible sets (SuSiE, 95%)**", "", c(md_head(HA, c(26, 6, 6, 14, 8, 8, 12, 10)), pipe_rows(tabA)), "",
            "**B. Colocalisation of credible sets (coloc.susie), pairs with PP.H4 ≥ 0.5**", "", mdB, "",
            "**C. Single-variant colocalisation (coloc.abf), including stone recurrence**", "", mdC, "",
            "**D. Multi-trait colocalisation (HyPrColoc): clusters of traits sharing a causal variant**", "",
            c(md_head(HD, c(8, 16, 30, 24, 8, 10, 24)), pipe_rows(tabD)), "", noteB),
          "slc30a10_supp_table12f.docx")
split_n["f"] <- nrow(tabA) + nrow(tabB) + nrow(tabC) + nrow(tabD)
cat("\nSplit tables (estimate rows):\n"); print(split_n)
