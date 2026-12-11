# Supplementary table of effect estimates for rs77924615 (UMOD), per copy of the A allele unless stated (section E, MR:
# per SD lower genetically predicted uromodulin). Sources reported per G are re-signed; the `coding` column lists each flip.
# Inputs (below DIR_UMOD): data_public/ region files, kidney eQTL rows and GWAS Catalog record; data_ours/ aggregate outputs of
# aou/notebooks/15_umod.ipynb (no counts are carried); results/ MR panels, Wald ratios and instrument summary; SPARE_LOOKUP.
# Outputs (DIR_UMOD): umod_supp_table_effects.csv, umod_supp_table_effects.docx (pandoc, then python3 sets 9-pt table text).
# Run from this folder: Rscript 13_make_umod_supp_table.R
suppressMessages({ library(data.table); library(jsonlite) })
source("../config_local.R"); setwd(DIR_UMOD)                 # PANDOC, SPARE_LOOKUP
DO <- "data_ours"; DP <- "data_public"; RS <- "results"
LEAD_BP <- 20381010L

# ---- formatting ---------------------------------------------------------------
sup <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴", "5" = "⁵", "6" = "⁶",
         "7" = "⁷", "8" = "⁸", "9" = "⁹", "-" = "⁻")
supn <- function(e) paste(sup[strsplit(as.character(e), "")[[1]]], collapse = "")
sci <- function(m, e) { m <- round(m, 1); if (m >= 10) { m <- m / 10; e <- e + 1 }
  paste0(sprintf("%.1f", m), " × 10", supn(e)) }
# p: numeric, or character (to keep p values below the double range, e.g. "6.39e-577")
pfmt1 <- function(x) {
  if (is.null(x) || is.na(x) || identical(x, "")) return("–")
  s <- trimws(as.character(x)); v <- suppressWarnings(as.numeric(s))
  if (!is.na(v) && v >= 1e-300) {
    if (v >= 0.01) return(sprintf("%.2f", v))
    if (v >= 0.001) return(sprintf("%.3f", v))
    e <- floor(log10(v)); return(sci(v / 10^e, e))
  }
  if (!is.na(v) && v > 0) return("< 1 × 10⁻³⁰⁰")      # denormal (e.g. 5e-324) = the software floor, not a real p
  if (grepl("^[0-9.]+[eE]-[0-9]+$", s)) {           # below the double range (e.g. 6.39e-577): parse the text
    m <- as.numeric(sub("[eE].*", "", s)); e <- as.integer(sub(".*[eE]", "", s))
    return(sci(m, e))
  }
  if (!is.na(v) && v == 0) return("< 1 × 10⁻³⁰⁰")
  stop("cannot format p: ", s)
}
pfmt <- function(p) vapply(p, pfmt1, "")
mins <- function(s) gsub("-", "−", s, fixed = TRUE)
num <- function(x, dp) mins(sprintf(paste0("%.", dp, "f"), x))
eci <- function(e, l, h, dp = 2, pct = FALSE) {
  k <- if (pct) 100 else 1; e <- e * k; l <- l * k; h <- h * k
  sep <- if (round(l, dp) < 0 || round(h, dp) < 0) " to " else "–"
  paste0(num(e, dp), if (pct) "%" else "", " (", num(l, dp), sep, num(h, dp), ")")
}
one <- function(d, what) { if (nrow(d) != 1) stop(what, ": expected 1 row, got ", nrow(d)); d }

# ---- row store ----------------------------------------------------------------
R <- list()
sec <- function(label) R[[length(R) + 1]] <<- data.table(section_row = TRUE, analysis = label)
add <- function(analysis, outcome, model, type, est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA,
                dp = 2, pct = FALSE, text = NULL, source, coding = "A (as reported)") {
  R[[length(R) + 1]] <<- data.table(
    section_row = FALSE, analysis = analysis, outcome = outcome, model = model, type = type,
    estimate = if (!is.null(text)) text else eci(est, lo, hi, dp, pct), p_fmt = pfmt(p),
    est = est, lo = lo, hi = hi, p_raw = as.character(p), source = source, coding = coding)
}
ANC <- c(afr = "African", amr = "admixed American", eas = "East Asian", eur = "European", sas = "South Asian")
POPLAB <- c("All ancestries (ancestry-adjusted)" = "all ancestries", "EUR (primary)" = "European", AFR = "African",
            AMR = "admixed American", "All ancestries" = "all ancestries", EUR = "European")

# ---- A. Published associations of the A allele ----
sec("A. Published associations of the A allele")
rd <- function(f, ...) fread(file.path(DP, f), colClasses = "character", ...)
pub_row <- function(d, ea_col, b_col, se_col, p_col, what) {
  d <- one(d, what); b <- as.numeric(d[[b_col]]); se <- as.numeric(d[[se_col]])
  if (d[[ea_col]] != "A") stop(what, ": effect allele is ", d[[ea_col]], " -- add a flip")
  list(b = b, lo = b - 1.96 * se, hi = b + 1.96 * se, p = d[[p_col]])
}
for (x in list(list(f = "joseph2022_uumod.region.tsv", o = "Urinary uromodulin, raw"),
               list(f = "joseph2022_uucr.region.tsv", o = "Urinary uromodulin indexed to creatinine"))) {
  v <- pub_row(rd(x$f)[base_pair_location == LEAD_BP], "effect_allele", "beta", "standard_error", "p_value", x$f)
  add("Urinary uromodulin GWAS (Joseph 2022)", x$o, "European ancestry, 13-cohort meta-analysis", "β (SD)",
      v$b, v$lo, v$hi, v$p, source = file.path(DP, x$f))
}
# GWAS Catalog harmonised region files without a header row: use the columns as named in the Catalog format
hdr <- c("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
         "effect_allele_frequency", "p_value")
v <- pub_row(setnames(rd("GCST90471009.region.tsv", header = FALSE)[, 1:8], hdr)[base_pair_location == LEAD_BP],
             "effect_allele", "beta", "standard_error", "p_value", "GCST90471009")
add("Circulating uromodulin pQTL (Loya 2025; GCST90471009)", "Plasma uromodulin (Olink)",
    "UK Biobank Pharma Proteomics Project", "β (SD)", v$b, v$lo, v$hi, v$p,
    source = file.path(DP, "GCST90471009.region.tsv"))
for (x in list(list(f = "GCST90129631.region.tsv", o = "Serum uromodulin, antibody assay", m = "Meta-analysis of CHS, GCKD, KORA, LURIC and ORIGIN"),
               list(f = "GCST90129632.region.tsv", o = "Serum uromodulin, aptamer assay", m = "Aptamer-assay meta-analysis"))) {
  v <- pub_row(setnames(rd(x$f, header = FALSE)[, 1:8], hdr)[base_pair_location == LEAD_BP],
               "effect_allele", "beta", "standard_error", "p_value", x$f)
  add(sprintf("Serum uromodulin GWAS (Li 2022; %s)", sub(".region.tsv", "", x$f)), x$o,
      x$m, "β", v$b, v$lo, v$hi, v$p, dp = if (abs(v$b) < 0.1) 3 else 2,
      source = file.path(DP, x$f))
}
eq <- one(rd("kidney_eqtl_meta_umod_pdilt.sig.tsv")[RSID == "rs77924615" & GeneSymbol == "UMOD"], "kidney eQTL")
stopifnot(eq$ALT == "A")                                  # Effect2ALT = per A
b <- as.numeric(eq$Effect2ALT); se <- as.numeric(eq$SE)
add("Kidney eQTL meta-analysis (Liu 2022)", "UMOD expression", "Bulk kidney, meta-analysis", "β (normalised expression)",
    b, b - 1.96 * se, b + 1.96 * se, eq$PVAL, source = file.path(DP, "kidney_eqtl_meta_umod_pdilt.sig.tsv"),
    coding = "A (Effect2ALT, ALT = A)")
# Sheng 2021 and NephQTL2: the sources give beta and p only; CI back-calculated, SE = |beta| / z(p)
for (x in list(list(a = "Kidney eQTL (Sheng 2021)ᵃ", m = "Microdissected tubule", b = -0.154, p = 2e-7),
               list(a = "Kidney eQTL (NephQTL2; Han 2023)ᵃ", m = "Tubulointerstitium", b = -0.273, p = 3.9e-8))) {
  se <- abs(x$b) / qnorm(x$p / 2, lower.tail = FALSE)
  add(x$a, "UMOD expression", x$m, "β (normalised expression)", x$b, x$b - 1.96 * se, x$b + 1.96 * se, x$p,
      source = "RESULTS.md s2 (literature / portal look-up; CI back-calculated from beta and p)")
}
st <- one(rd("GCST90103634.region.tsv")[hm_pos == LEAD_BP], "Stanzick eGFR")
stopifnot(st$hm_effect_allele == "A")
b <- as.numeric(st$hm_beta); se <- as.numeric(st$standard_error)
add("eGFR GWAS (Stanzick 2021; GCST90103634)", "eGFR (creatinine)", "European ancestry (CKDGen and UK Biobank)",
    "β (log eGFR)", b, b - 1.96 * se, b + 1.96 * se, st$p_value, dp = 3, source = file.path(DP, "GCST90103634.region.tsv"))
# GWAS Catalog association records: beta is "x unit increase/decrease" for snp_effect_allele; CI = magnitudes
cat_js <- fromJSON(file.path(DP, "gwas_catalog_umod_region/raw/rs77924615.json"), simplifyVector = FALSE)
cat_assoc <- cat_js[["_embedded"]][["associations"]]
cat_row <- function(acc) {
  a <- Filter(function(z) z$accession_id == acc, cat_assoc); if (length(a) != 1) stop(acc, " not found once")
  a <- a[[1]]; mag <- as.numeric(sub(" .*", "", a$beta)); dn <- grepl("decrease", a$beta)
  b <- if (dn) -mag else mag; lo <- if (dn) -a$ci_upper else a$ci_lower; hi <- if (dn) -a$ci_lower else a$ci_upper
  ea <- sub("rs77924615-", "", a$snp_effect_allele[[1]])
  coding <- "A (as reported)"
  if (ea == "G") { coding <- sprintf("flipped: reported per G %s (%s to %s) -> per A", num(b, 3), num(lo, 3), num(hi, 3))
                   b <- -b; t <- lo; lo <- -hi; hi <- -t } else if (ea != "A") stop(acc, ": effect allele ", ea)
  list(b = b, lo = lo, hi = hi, p = a$p_value, coding = coding, trait = a$reported_trait[[1]])
}
v <- cat_row("GCST90468135")
add("Hypertension GWAS (Loya 2025; GCST90468135)", "Hypertension", "UK Biobank", "β (log odds)",
    v$b, v$lo, v$hi, v$p, dp = 3, source = "GWAS Catalog association record (gwas_catalog_umod_region/raw/rs77924615.json)",
    coding = v$coding)
v <- cat_row("GCST90480390")
add("UTI GWAS (Verma 2024; GCST90480390)ᵇ", "Urinary tract infection (PheCode 591)",
    "Million Veteran Program, multi-ancestry meta-analysis", "β (log odds)", v$b, v$lo, v$hi, v$p, dp = 3,
    source = "GWAS Catalog association record (gwas_catalog_umod_region/raw/rs77924615.json)", coding = v$coding)

# ---- B. Recurrence in All of Us ----
sec("B. Stone recurrence in All of Us (PWP gap-time model, per A allele)")
gm <- fread(file.path(DO, "umod_genetic_models_aou.csv"))
x <- one(gm[population == "All ancestries (ancestry-adjusted)" & model == "additive (per A)"], "additive")
add("Primary model", "Stone recurrence", "PWP + EAU; all ancestries", "HR", x$hr, x$lo, x$hi, x$p,
    source = "data_ours/umod_genetic_models_aou.csv")
sm <- fread(file.path(DO, "umod_sensitivity_models_aou.csv"))
x <- one(sm[population == "All ancestries (ancestry-adjusted)" & model == "+ all of the above"], "fully adjusted")
add("Fully adjustedᶜ", "Stone recurrence", "PWP + EAU + covariates; all ancestries", "HR", x$hr, x$lo, x$hi, x$p,
    source = "data_ours/umod_sensitivity_models_aou.csv")
am <- fread(file.path(DO, "umod_ancestry_models_aou.csv"))[model == "PWP + EAU" & fitted %in% TRUE]
for (a in c("eur", "afr", "amr", "eas", "sas")) {
  x <- one(am[ancestry == a], a)
  add("By genetic ancestry", "Stone recurrence", sprintf("PWP + EAU; %s", ANC[[a]]), "HR", x$hr, x$lo, x$hi, x$p,
      source = "data_ours/umod_ancestry_models_aou.csv")
}
mt <- one(fread(file.path(DO, "umod_ancestry_meta_aou.csv"))[model == "PWP + EAU"], "ancestry meta")
add("By genetic ancestry", "Stone recurrence", "Fixed-effect meta-analysis of the five ancestriesᵈ", "HR",
    mt$fe_hr, mt$fe_lo, mt$fe_hi, mt$fe_p, source = "data_ours/umod_ancestry_meta_aou.csv")
GML <- c("dominant (AG/AA vs GG)" = "Dominant (AG/AA vs GG)", "recessive (AA vs AG/GG)" = "Recessive (AA vs AG/GG)")
for (m in names(GML)) {
  x <- one(gm[population == "All ancestries (ancestry-adjusted)" & model == m], m)
  add("Genetic modelᵉ", "Stone recurrence", sprintf("%s; all ancestries", GML[[m]]), "HR", x$hr, x$lo, x$hi, x$p,
      source = "data_ours/umod_genetic_models_aou.csv")
}
for (t in c("AG vs GG", "AA vs GG")) {
  x <- one(gm[population == "All ancestries (ancestry-adjusted)" & model == "codominant" & term == t], t)
  add("Genetic modelᵉ", "Stone recurrence", sprintf("Codominant, %s; all ancestries", t), "HR", x$hr, x$lo, x$hi, x$p,
      source = "data_ours/umod_genetic_models_aou.csv")
}
p_nonadd <- unique(gm[population == "All ancestries (ancestry-adjusted)" & model == "codominant", p_nonadditive])
sp <- one(fread(SPARE_LOOKUP)[CHR == 16 & BP == LEAD_BP & set == "leave-AoU-out IVW + LDSC (primary)"], "SPARE look-up")
stopifnot(sp$RISK == "A", abs(sp$B_rec + sp$B_REF) < 1e-12)  # B_REF is per G (ref); B_rec is re-signed to A
add("SPARE recurrence GWAS look-upᶠ", "Stone recurrence", "Pooled across ancestries, uncorrected", "HR",
    exp(sp$B_rec), exp(sp$B_rec - 1.96 * sp$SE_rec), exp(sp$B_rec + 1.96 * sp$SE_rec), sp$P_rec,
    source = SPARE_LOOKUP, coding = sprintf("flipped: B_REF per G %s -> per A %s (= B_rec); HR = exp(beta)",
                                            num(sp$B_REF, 3), num(sp$B_rec, 3)))
cm <- fread(file.path(DO, "umod_conditional_models_aou.csv"))
cmu <- fread(file.path(DO, "umod_conditional_multi_aou.csv"))
PWPE <- "Cox, per-event stratified, EAU-adjusted"
for (v2 in c("rs12917707", "rs4293393")) for (pp in c("All ancestries (ancestry-adjusted)", "EUR (primary)", "AFR")) {
  x <- one(cm[population == pp & pair == paste("rs77924615 +", v2) & model == PWPE & fit == "joint" & term == "rs77924615"], v2)
  add("Conditional (two variants)ᵍ", "Stone recurrence", sprintf("PWP + EAU + %s; %s", v2, POPLAB[[pp]]), "HR",
      x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_conditional_models_aou.csv")
}
for (pp in c("All ancestries (ancestry-adjusted)", "EUR (primary)", "AFR")) {
  x <- one(cmu[population == pp & promoter_variant == "rs12917707" & model == PWPE & fit == "joint" & term == "rs77924615"], "4var")
  add("Conditional (four variants)ᵍ", "Stone recurrence", sprintf("PWP + EAU + rs12917707, rs76621572, rs7192797; %s", POPLAB[[pp]]),
      "HR", x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_conditional_multi_aou.csv")
}
em <- fread(file.path(DO, "umod_effect_modifiers_aou.csv"))[population == "All ancestries (ancestry-adjusted)"]
EM <- list(sex = list(lab = "Sex", lev = c(female = "women", male = "men"), ratio = "men / women"),
           `baseline eGFR` = list(lab = "Baseline eGFR", lev = c(">= 60" = "eGFR ≥ 60", "< 60" = "eGFR < 60"), ratio = "eGFR < 60 / ≥ 60"),
           thiazide = list(lab = "Thiazide use", lev = c(no = "no thiazide", yes = "thiazide"), ratio = "thiazide / none"),
           `loop diuretic` = list(lab = "Loop diuretic use", lev = c(no = "no loop diuretic", yes = "loop diuretic"), ratio = "loop diuretic / none"))
for (m in names(EM)) {
  d <- em[modifier == m]
  for (s in names(EM[[m]]$lev)) { x <- one(d[stratum == s], s)
    add(sprintf("Effect modification: %s", EM[[m]]$lab), "Stone recurrence", sprintf("PWP + EAU; all ancestries; %s", EM[[m]]$lev[[s]]),
        "HR", x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_effect_modifiers_aou.csv") }
  x <- d[1]
  add(sprintf("Effect modification: %s", EM[[m]]$lab), "Stone recurrence", sprintf("Interaction, %s", EM[[m]]$ratio),
      "Ratio of HRs", x$interaction_hr, x$interaction_lo, x$interaction_hi, x$interaction_p,
      source = "data_ours/umod_effect_modifiers_aou.csv")
}
ei <- fread(file.path(DO, "locus_chr16_20381010_eau_interaction_aou.csv"))[population == "All ancestries (ancestry-adjusted)"]
for (q in list(c("Per A allele, EAU low risk", "Any-event Cox; all ancestries; EAU low risk", "HR"),
               c("Per A allele, EAU high risk", "Any-event Cox; all ancestries; EAU high risk", "HR"),
               c("Interaction (ratio of per-allele HRs)", "Interaction, EAU high / low risk", "Ratio of HRs"))) {
  x <- one(ei[quantity == q[1]], q[1])
  add("Effect modification: EAU risk groupʰ", "Stone recurrence", q[2], q[3], x$hr, x$lo, x$hi, x$p,
      source = "data_ours/locus_chr16_20381010_eau_interaction_aou.csv")
}
x <- one(fread(file.path(DO, "locus_chr16_20381010_eau_reri_aou.csv"))[population == "All ancestries (ancestry-adjusted)"], "reri")
add("Effect modification: EAU risk groupʰ", "Stone recurrence", "Additive interaction, A carriers × EAU high risk", "RERI",
    x$reri, x$lo, x$hi, x$p, source = "data_ours/locus_chr16_20381010_eau_reri_aou.csv")

# ---- C. UTI and eGFR in All of Us ----
sec("C. Urinary tract infection and eGFR in All of Us (per A allele)")
POPS <- c("All ancestries (ancestry-adjusted)", "EUR (primary)")
um <- fread(file.path(DO, "umod_uti_mediation_aou.csv"))[lag_days == 30]
for (pp in POPS) { x <- one(um[population == pp], pp); pl <- POPLAB[[pp]]
  add("UTI as a time-varying mediatorⁱ", "Stone recurrence", sprintf("PWP + EAU; %s; not adjusted for UTI (total effect)", pl), "HR",
      x$hr_total, x$total_lo, x$total_hi, x$total_p, source = "data_ours/umod_uti_mediation_aou.csv")
  add("UTI as a time-varying mediatorⁱ", "Stone recurrence", sprintf("PWP + EAU; %s; adjusted for time-varying UTI (direct effect)", pl), "HR",
      x$hr_direct, x$direct_lo, x$direct_hi, x$direct_p, source = "data_ours/umod_uti_mediation_aou.csv")
  add("UTI as a time-varying mediatorⁱ", "Stone recurrence", sprintf("%s; proportion mediated by UTI", pl), "Proportion mediated",
      x$prop_mediated, x$prop_lo, x$prop_hi, x$indirect_p, dp = 1, pct = TRUE, source = "data_ours/umod_uti_mediation_aou.csv")
}
x <- one(um[population == POPS[1]], "uti hr")
add("UTI as a time-varying mediatorⁱ", "Stone recurrence", "Time-varying UTI (not per A); all ancestries", "HR",
    x$hr_infection, x$infection_lo, x$infection_hi, x$infection_p, source = "data_ours/umod_uti_mediation_aou.csv")
us <- fread(file.path(DO, "umod_uti_sensitivity_aou.csv"))
US <- c("excluding UTI/pyelonephritis before the index stone" = "Excluding UTI before the index stone",
        "excluding UTI/pyelonephritis ever" = "Excluding UTI ever",
        "excluding UTI/pyelonephritis within 30 days of a stone" = "Excluding UTI within 30 days of a stone",
        "censored at first UTI/pyelonephritis after the index" = "Censored at first UTI after the index stone",
        "only participants with UTI/pyelonephritis ever" = "Restricted to people with UTI ever",
        "interaction: rs77924615 x UTI/pyelonephritis ever (ratio of HRs)" = "Interaction, UTI ever / never")
for (a in names(US)) for (pp in POPS) { x <- one(us[population == pp & analysis == a], a)
  add("UTI sensitivity analyses", "Stone recurrence", sprintf("PWP + EAU; %s; %s", POPLAB[[pp]], US[[a]]),
      if (grepl("^interaction", a)) "Ratio of HRs" else "HR", x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_uti_sensitivity_aou.csv") }
tv <- fread(file.path(DO, "umod_uti_tv_interaction_aou.csv"))[lag_days == 30]
for (pp in POPS) { x <- one(tv[population == pp], pp); pl <- POPLAB[[pp]]
  add("Before vs after first UTIⁱ", "Stone recurrence", sprintf("PWP + EAU; %s; before first UTI", pl), "HR",
      x$hr_before, x$before_lo, x$before_hi, x$before_p, source = "data_ours/umod_uti_tv_interaction_aou.csv")
  add("Before vs after first UTIⁱ", "Stone recurrence", sprintf("PWP + EAU; %s; after first UTI", pl), "HR",
      x$hr_after, x$after_lo, x$after_hi, x$after_p, source = "data_ours/umod_uti_tv_interaction_aou.csv")
  add("Before vs after first UTIⁱ", "Stone recurrence", sprintf("%s; interaction, after / before", pl), "Ratio of HRs",
      x$ratio, x$ratio_lo, x$ratio_hi, x$p_interaction, source = "data_ours/umod_uti_tv_interaction_aou.csv") }
rr <- fread(file.path(DO, "umod_ruti_recurrence_aou.csv"))[lag_days == 30]
rmd <- fread(file.path(DO, "umod_ruti_mediation_aou.csv"))[lag_days == 30]
for (pp in POPS) { pl <- POPLAB[[pp]]; d <- rr[population == pp]
  for (q in list(c("rs77924615 before recurrent UTI", "before recurrent UTI", "HR"),
                 c("rs77924615 after recurrent UTI", "after recurrent UTI", "HR"),
                 c("interaction: ratio of HRs (after / before)", "interaction, after / before", "Ratio of HRs"))) {
    x <- one(d[analysis == "rs77924615 x recurrent UTI" & term == q[1]], q[1])
    add("Before vs after recurrent UTIʲ", "Stone recurrence", sprintf("%s%s; %s", if (q[3] == "HR") "PWP + EAU; " else "", pl, q[2]),
        q[3], x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_ruti_recurrence_aou.csv") } }
for (pp in POPS) { pl <- POPLAB[[pp]]; d <- rr[population == pp]
  x <- one(d[analysis == "recurrent UTI + rs77924615" & term == "rs77924615"], "ruti direct")
  add("Recurrent UTI as a time-varying mediatorʲ", "Stone recurrence", sprintf("PWP + EAU; %s; adjusted for time-varying recurrent UTI", pl),
      "HR", x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_ruti_recurrence_aou.csv")
  x <- one(rmd[population == pp], "ruti med")
  add("Recurrent UTI as a time-varying mediatorʲ", "Stone recurrence", sprintf("%s; proportion mediated by recurrent UTI", pl),
      "Proportion mediated", x$prop_mediated, x$prop_lo, x$prop_hi, x$indirect_p, dp = 1, pct = TRUE,
      source = "data_ours/umod_ruti_mediation_aou.csv") }
x <- one(rr[population == POPS[1] & analysis == "recurrent UTI" & term == "ruti_tv"], "ruti hr")
add("Recurrent UTI as a time-varying mediatorʲ", "Stone recurrence", "Time-varying recurrent UTI (not per A); all ancestries", "HR",
    x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_ruti_recurrence_aou.csv")
rs <- fread(file.path(DO, "umod_ruti_genotype_stone_aou.csv"))
for (pp in POPS) {
  x <- one(rs[population == pp & grepl("^recurrent UTI before", analysis)], "ruti before")
  add("Recurrent UTI in stone formersʲ", "Recurrent UTI before the index stone", sprintf("Logistic; %s", POPLAB[[pp]]), "OR",
      x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_ruti_genotype_stone_aou.csv")
  x <- one(rs[population == pp & grepl("^recurrent UTI after", analysis)], "ruti after")
  add("Recurrent UTI in stone formersʲ", "Recurrent UTI after the index stone", sprintf("Cox; %s", POPLAB[[pp]]), "HR",
      x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_ruti_genotype_stone_aou.csv") }
rt <- fread(file.path(DO, "umod_uti_recurrence_type_aou.csv"))
RT <- c("infection-associated recurrences (UTI/pyelonephritis within 30 days)" = "UTI-coded recurrences",
        "non-infective recurrences" = "Recurrences without a UTI code",
        "difference: ratio of HRs, infection-associated / non-infective" = "Ratio, UTI-coded / not UTI-coded")
for (pp in POPS) for (o in names(RT)) { x <- one(rt[population == pp & outcome == o], o)
  add("Recurrence type by UTI codeᵏ", RT[[o]], sprintf("PWP + EAU; %s", POPLAB[[pp]]),
      if (grepl("^difference", o)) "Ratio of HRs" else "HR", x$hr, x$lo, x$hi, x$p, source = "data_ours/umod_uti_recurrence_type_aou.csv") }
eg <- fread(file.path(DO, "umod_genotype_egfr_aou.csv"))
emd <- fread(file.path(DO, "umod_egfr_mediation_aou.csv"))
for (pp in POPS) { x <- one(eg[population == pp], "egfr")
  add("eGFR", "eGFR before the index stone", sprintf("Linear regression; %s", POPLAB[[pp]]), "β (mL/min/1.73 m²)",
      x$beta, x$beta - 1.96 * x$se, x$beta + 1.96 * x$se, x$p, source = "data_ours/umod_genotype_egfr_aou.csv") }
for (pp in POPS) { x <- one(emd[population == pp], "egfr med")
  add("eGFR as a mediatorˡ", "Stone recurrence", sprintf("%s; proportion mediated by baseline eGFR", POPLAB[[pp]]), "Proportion mediated",
      x$prop_mediated, x$prop_lo, x$prop_hi, NA, dp = 1, pct = TRUE, source = "data_ours/umod_egfr_mediation_aou.csv") }

# ---- D. Phenotypes across all AoU WGS participants ----
sec("D. Uromodulin-related phenotypes in all All of Us WGS participants (per A allele)")
fp <- fread(file.path(DO, "umod_fingerprint_aou.csv"))[population == "All ancestries" & adjusted_for_promoter == FALSE & term == "rs77924615"]
rw <- fread(file.path(DO, "umod_ruti_genotype_wgs_aou.csv"))
FP <- list(kidney_stone = c("Kidney stones", "+"), uti = c("Urinary tract infection", "+"), ruti = c("Recurrent UTI", "+"),
           pyelonephritis = c("Pyelonephritis", "+"), ckd = c("Chronic kidney disease", "−"),
           ckd_stage3plus = c("CKD stage 3 or worse", "−"), eskd = c("End-stage kidney disease", "−"),
           hypertension = c("Hypertension", "−"), gout = c("Gout", "−"),
           "eGFR (mL/min/1.73m2)" = c("eGFR", "+"), "Serum urate (mg/dL)" = c("Serum urate", "−"),
           cataract = c("Cataract (negative control)", "none"))
for (ph in names(FP)) {
  if (ph == "ruti") {
    x <- one(rw[population == "All ancestries" & analysis == "recurrent UTI vs no infection"], "ruti wgs")
    add("Phenome look-upᵐ", FP[[ph]][1], sprintf("Logistic; all ancestries; vs no infection (expected direction %s)", FP[[ph]][2]),
        "OR", x$or, x$lo, x$hi, x$p, source = "data_ours/umod_ruti_genotype_wgs_aou.csv"); next }
  x <- one(fp[phenotype == ph], ph); lin <- x$type == "linear (beta)"
  add("Phenome look-upᵐ", FP[[ph]][1], sprintf("%s; all ancestries (expected direction %s)", if (lin) "Linear" else "Logistic", FP[[ph]][2]),
      if (lin) sprintf("β (%s)", if (ph == "Serum urate (mg/dL)") "mg/dL" else "mL/min/1.73 m²") else "OR",
      x$estimate, x$lo, x$hi, x$p, dp = if (ph == "Serum urate (mg/dL)") 3 else 2, source = "data_ours/umod_fingerprint_aou.csv")
}

# ---- E. Mendelian randomisation (EUR; per SD lower genetically predicted uromodulin) ----
sec("E. Mendelian randomisation (European ancestry; per SD lower genetically predicted uromodulin)")
EXPO <- list(raw = list(f = "umod_cis_mr_panel_ukb_uumod.csv", f1k = "umod_cis_mr_panel_1000g_uumod.csv",
                        w = "Urine uromodulin (Joseph 2022)", lab = "Urinary uromodulin, raw", col = "Urinary, raw"),
             idx = list(f = "umod_cis_mr_panel_ukb_uucr.csv", f1k = "umod_cis_mr_panel_1000g_uucr.csv",
                        w = "Urine uromodulin/creatinine (Joseph 2022)", lab = "Urinary uromodulin indexed to creatinine",
                        col = "Urinary, indexed to creatinine"),
             circ = list(f = "umod_cis_mr_panel_ukb.csv", f1k = "umod_cis_mr_panel_1000g.csv",
                         w = "Circulating uromodulin (UK Biobank)", lab = "Circulating (plasma) uromodulin", col = "Circulating (plasma)"))
REC <- "Recurrence, AoU EUR (SPARE)"
OCC <- c("Occurrence, MVP EUR" = "MVP", "Occurrence, UKB WGS EUR" = "UK Biobank", "Occurrence, AoU EUR" = "All of Us",
         "Occurrence, FinnGen R12" = "FinnGen")
PAN <- lapply(EXPO, function(e) fread(file.path(RS, e$f)))
mr_sum <- fread(file.path(RS, "umod_mr_instrument_summary.csv"))
chk <- function(it, col, mine) {                 # cross-check against the instrument summary
  ref <- mr_sum[[col]][mr_sum$item == it]
  if (length(ref) != 1 || !startsWith(ref, mine)) cat(sprintf("  CHECK: %s / %s: summary '%s' vs table '%s'\n", it, col, ref, mine))
}
for (k in names(EXPO)) { e <- EXPO[[k]]; x <- one(PAN[[k]][outcome == REC & primary %in% TRUE], "mr primary")
  add("Primary: random-effects IVWⁿ", sprintf("%s → recurrence (AoU)", e$lab), "LD-pruned r² ≤ 0.1 (UK Biobank LD)", "HR",
      x$ratio, x$lo, x$hi, x$p, source = file.path(RS, e$f), coding = "per SD lower uromodulin")
  chk("Primary estimate (random-effects IVW)", e$col, eci(x$ratio, x$lo, x$hi)) }
for (k in names(EXPO)) for (o in names(OCC)) { e <- EXPO[[k]]; x <- one(PAN[[k]][outcome == o & primary %in% TRUE], o)
  add("Primary: random-effects IVWⁿ", sprintf("%s → occurrence (%s)", e$lab, OCC[[o]]), "LD-pruned r² ≤ 0.1 (UK Biobank LD)", "OR",
      x$ratio, x$lo, x$hi, x$p, source = file.path(RS, e$f), coding = "per SD lower uromodulin") }
for (k in names(EXPO)) { e <- EXPO[[k]]; p <- PAN[[k]][outcome == REC]
  oth <- p[!(primary %in% TRUE) & is.finite(ratio), ratio]
  txt <- sprintf("%.2f–%.2f", min(oth), max(oth))
  add("Sensitivity: other methodsᵒ", sprintf("%s → recurrence (AoU)", e$lab), "Range of point estimates across the other methods",
      "HR (range)", text = txt, source = file.path(RS, e$f), coding = "per SD lower uromodulin")
  chk("Range across the other methods", e$col, txt) }
for (k in names(EXPO)) { e <- EXPO[[k]]; p <- PAN[[k]][outcome == REC]
  clr <- mins(gsub("-", "–", sub("CLR CI ", "", p[grepl("^CLR", method), het])))
  add("Sensitivity: weak-instrument-robust test", sprintf("%s → recurrence (AoU)", e$lab), "Conditional likelihood ratio (conditional set)",
      "95% confidence set", text = clr, source = file.path(RS, e$f), coding = "per SD lower uromodulin")
  chk("Weak-instrument-robust CLR confidence set", e$col, clr) }
for (st in list(c("LD-pruning", "r2 <= 0.5", "LD-pruned r² ≤ 0.5"), c("LD-pruning", "r2 <= 0.8", "LD-pruned r² ≤ 0.8"),
                c("Conditional (COJO-style)", "r2 <= 0.5", "Conditional selection"))) for (k in names(EXPO)) {
  e <- EXPO[[k]]; x <- one(PAN[[k]][outcome == REC & method == st[1] & setting == st[2]], st[3])
  stopifnot(grepl("rs77924615", x$variants))
  add("Sensitivity: sets that include rs77924615", sprintf("%s → recurrence (AoU)", e$lab), sprintf("%s, IVW", st[3]), "HR",
      x$ratio, x$lo, x$hi, x$p, source = file.path(RS, e$f), coding = "per SD lower uromodulin") }
for (k in names(EXPO)) { e <- EXPO[[k]]; x <- one(fread(file.path(RS, e$f1k))[outcome == REC & primary %in% TRUE], "1000G")
  add("Sensitivity: 1000 Genomes LD reference", sprintf("%s → recurrence (AoU)", e$lab), "LD-pruned r² ≤ 0.1 (1000 Genomes EUR LD), IVW",
      "HR", x$ratio, x$lo, x$hi, x$p, source = file.path(RS, e$f1k), coding = "per SD lower uromodulin") }
wd <- fread(file.path(RS, "umod_mr_wald.csv"))
for (k in names(EXPO)) { e <- EXPO[[k]]; x <- one(wd[exposure == e$w & outcome == REC], "wald")
  stopifnot(x$bx < 0)                              # A lowers the exposure, so ratio = per SD lower
  add("Sensitivity: rs77924615 aloneᵖ", sprintf("%s → recurrence (AoU)", e$lab), "Wald ratio", "HR",
      x$ratio, x$lo, x$hi, x$p, source = file.path(RS, "umod_mr_wald.csv"), coding = "per SD lower uromodulin")
  chk("rs77924615 alone (Wald ratio)", e$col, eci(x$ratio, x$lo, x$hi)) }

# ---- assemble, write CSV ----
tab <- rbindlist(R, fill = TRUE)
for (cc in c("outcome", "model", "type", "estimate", "p_fmt", "source", "coding")) tab[section_row == TRUE, (cc) := ""]
tab[, section := cumsum(section_row)]
tab[, section := c("A", "B", "C", "D", "E")[section]]
out <- tab[, .(section, row_type = ifelse(section_row, "section", "estimate"), Analysis = analysis,
               `Outcome / exposure` = outcome, `Model / population` = model, `Estimate type` = type,
               `Estimate (95% CI)` = estimate, p = p_fmt, est, lo, hi, p_raw, source, coding)]
# AoU small-cell rule: no counts are carried into the table; guard against any
stopifnot(!any(grepl("\\bn\\s*=|\\bevents?\\s*[0-9]|carriers\\s*[0-9]", unlist(out[, 3:8]), ignore.case = TRUE)))
fwrite(out, "umod_supp_table_effects.csv", bom = TRUE)
cat("rows per section:\n"); print(out[row_type == "estimate", .N, by = section])
cat("flips applied:\n"); print(out[grepl("^flipped", coding), .(Analysis, coding)])

# ---- Word table: pandoc pipe table -> docx, then python -I sets the table font ----
cell <- function(x) gsub("|", "/", x, fixed = TRUE)
md_rows <- out[, ifelse(row_type == "section",
                        sprintf("| §**%s** | | | | | |", cell(Analysis)),
                        sprintf("| %s | %s | %s | %s | %s | %s |", cell(Analysis), cell(`Outcome / exposure`),
                                cell(`Model / population`), cell(`Estimate type`), cell(`Estimate (95% CI)`), cell(p)))]
fq <- function(x) eci(x$fe_hr, x$fe_lo, x$fe_hi)
foot <- c(
  "*Supplementary Table X.* Effect estimates for rs77924615 (UMOD), per copy of the A allele unless stated.",
  "",
  paste0("rs77924615 is chr16:20,381,010 G>A (GRCh38), in an intron of PDILT 28.3 kb upstream of UMOD; every estimate is for the A ",
         "(uromodulin-lowering) allele, and sources reported per G were re-signed (β → −β, CI bounds negated and swapped). ",
         "Section B and C models are Prentice–Williams–Peterson (PWP) gap-time Cox models stratified by event number, with robust ",
         "standard errors clustered on participant, adjusted for EAU high-risk status (re-ascertained at each recurrence) and, for all ",
         "ancestries combined, genetic ancestry group. No counts are shown (All of Us small-cell rule). ",
         "Section E estimates are per SD lower genetically predicted uromodulin (two-sample cis-MR, European ancestry)."),
  "",
  paste0(
    "ᵃ The source reports β and p only; the 95% CI was back-calculated (SE = |β| / z). ",
    "ᵇ GWAS Catalog record gives 0.071 per G allele, decrease (95% CI 0.054–0.087); shown per A. ",
    sprintf("ᶜ Further adjusted for prior CKD, UTI or pyelonephritis, hypertension and gout, thiazide and loop diuretic use in the prior year, age, sex and PC1–4. "),
    sprintf("ᵈ Inverse-variance fixed-effect meta-analysis of the African, admixed American, East Asian, European and South Asian estimates (I² %.0f%%, Q p = %s; random effects %s); Middle Eastern ancestry was too small to fit. ",
            100 * mt$I2, pfmt(mt$Q_p), eci(mt$re_hr, mt$re_lo, mt$re_hi)),
    sprintf("ᵉ Additive model = primary model; test of non-additivity (codominant model) p = %s. ", pfmt(p_nonadd)),
    "ᶠ Pooled SPARE recurrence GWAS across four ancestries (look-up at the occurrence lead, not corrected for winner's curse); HR = exp(β), source β given for the reference (G) allele and re-signed. ",
    "ᵍ Joint models with rs77924615 and the named variant(s): rs12917707 and rs4293393 tag the UMOD promoter haplotype; rs76621572 (PDILT, circulating uromodulin) and rs7192797 (PDILT, eGFR) are the other signals correlated with rs77924615. ",
    "ʰ Any-event Cox model (not stratified by event number) with a genotype × EAU interaction, clustered on participant; RERI compares carriers of at least one A allele with non-carriers. ",
    "ⁱ Time-varying UTI or pyelonephritis code with a 30-day lag (primary); proportion mediated = 1 − log HR(direct) / log HR(total), 95% CI from a participant-level cluster bootstrap; p for the indirect effect. ",
    "ʲ Recurrent UTI: two episodes within 180 days or three within 365 days; 30-day lag. ",
    "ᵏ UTI-coded recurrence: UTI or pyelonephritis code within 30 days of the recurrence. ",
    "ˡ Baseline eGFR before the index stone; cluster-bootstrap 95% CI; no p is reported. ",
    "ᵐ All WGS participants with EHR data; cases had a code on at least two dates, controls none (a single date was excluded); logistic or linear regression adjusted for age, age², sex, PC1–10 and ancestry group; expected direction for a uromodulin-lowering allele in brackets. ",
    "ⁿ Exposures: urinary uromodulin raw and indexed to creatinine (Joseph 2022; inverse-normal transformed) and plasma uromodulin (UK Biobank Pharma Proteomics Project); instruments genome-wide significant within ±250 kb; outcomes are the AoU European-ancestry SPARE recurrence GWAS and European-ancestry stone occurrence GWAS. The primary instrument sets did not include rs77924615 or a proxy (r² ≥ 0.5). ",
    "ᵒ Top-variant Wald ratio, LD pruning at r² ≤ 0.01 to 0.8, conditional selection and PC-GMM. ",
    "ᵖ rs77924615 as the only instrument."),
  "",
  paste0("AFR, African; AMR, admixed American; AoU, All of Us; CI, confidence interval; CKD, chronic kidney disease; CLR, conditional likelihood ratio; ",
         "EAU, European Association of Urology; eGFR, estimated glomerular filtration rate; EHR, electronic health record; eQTL, expression quantitative trait locus; ",
         "GWAS, genome-wide association study; HR, hazard ratio; IVW, inverse-variance weighted; LD, linkage disequilibrium; MR, Mendelian randomisation; ",
         "MVP, Million Veteran Program; OR, odds ratio; PC, principal component; PC-GMM, principal-components generalised method of moments; pQTL, protein quantitative trait locus; ",
         "PWP, Prentice–Williams–Peterson; RERI, relative excess risk due to interaction; SD, standard deviation; SPARE, recurrent-event GWAS method (saddlepoint approximation); ",
         "UTI, urinary tract infection; WGS, whole-genome sequencing."))
md <- c("| Analysis | Outcome / exposure | Model / population | Estimate type | Estimate (95% CI) | p |",
        paste0("|:", strrep("-", 22), "|:", strrep("-", 20), "|:", strrep("-", 26), "|:", strrep("-", 11), "|:", strrep("-", 15),
               "|:", strrep("-", 9), "|"),
        md_rows, "", foot)
tmd <- tempfile(fileext = ".md"); writeLines(md, tmd)
docx <- "umod_supp_table_effects.docx"
stopifnot(system2(PANDOC, c(shQuote(tmd), "-f", "markdown", "-t", "docx", "-o", shQuote(docx))) == 0)
# table text to 9 pt; section rows (marked §) merged across all six columns (pandoc already repeats the header row)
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
             "zout = zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED)",
             "for it in zin.infolist(): zout.writestr(it, xml.encode() if it.filename == 'word/document.xml' else zin.read(it.filename))",
             "zout.close(); zin.close(); shutil.move(tmp, f)"), py)
stopifnot(system2("python3", c("-I", shQuote(py), shQuote(docx))) == 0)
cat("wrote umod_supp_table_effects.csv and", docx, "(", out[row_type == "estimate", .N], "estimate rows )\n")
