# Supplementary Table 11: one integrated table of effect estimates, fine-mapping and colocalisation at rs77924615 (UMOD),
# plus the split tables 11a-11e. Merges the CSVs of 13 (X: published, recurrence, UTI/eGFR, phenome, MR), 14 (Y: estimates
# plotted in the recurrence figure) and 15 (Z: SuSiE, coloc.susie, coloc.abf, HyPrColoc); recomputes no estimate. Where X and
# Y give the same quantity the Y row is kept and the X row logged as a duplicate (disagreements beyond display rounding are
# printed); every X and Y estimate row must be placed. The six panel-D comparison p values of Y are Holm-adjusted within
# each population. Footnote numbers are read from DIR_UMOD/data_ours and results/. No counts are shown.
# Outputs (DIR_UMOD): umod_supp_table11_integrated.{csv,docx}, umod_supp_table11{a,b,c,d,e}.docx (pandoc; python3 sets
# 9-pt table text, merges the section rows and sets A4 landscape).
# Run from this folder: LC_ALL=en_GB.UTF-8 Rscript 16_make_umod_supp_table11_integrated.R
suppressMessages(library(data.table))
source("../config_local.R"); setwd(DIR_UMOD)                 # PANDOC
TN <- "11"                                    # supplementary table number
OUT_CSV <- "umod_supp_table11_integrated.csv"; OUT_DOCX <- "umod_supp_table11_integrated.docx"

# ---- formatting (as 14_make_umod_fig31_table.R) ------------------------------------
sup <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴", "5" = "⁵", "6" = "⁶",
         "7" = "⁷", "8" = "⁸", "9" = "⁹", "-" = "⁻")
supn <- function(e) paste(sup[strsplit(as.character(e), "")[[1]]], collapse = "")
pfmt1 <- function(v) {
  if (is.null(v) || is.na(v)) return("–")
  if (v >= 0.01) return(sprintf("%.2f", v))
  if (v >= 0.001) return(sprintf("%.3f", v))
  e <- floor(log10(v)); m <- round(v / 10^e, 1); if (m >= 10) { m <- m / 10; e <- e + 1 }
  paste0(sprintf("%.1f", m), " × 10", supn(e))
}
pfmt <- function(p) vapply(as.numeric(p), pfmt1, "")
mins <- function(s) gsub("-", "−", s, fixed = TRUE)
num <- function(x, dp) mins(sprintf(paste0("%.", dp, "f"), x))
eci <- function(e, l, h, dp = 2, pct = FALSE) {
  k <- if (pct) 100 else 1; e <- e * k; l <- l * k; h <- h * k; u <- if (pct) "%" else ""
  sep <- if (round(l, dp) < 0 || round(h, dp) < 0) " to " else "–"
  paste0(num(e, dp), u, " (", num(l, dp), u, sep, num(h, dp), u, ")")
}

# ---- inputs -----------------------------------------------------------------------
X <- fread("umod_supp_table_effects.csv", encoding = "UTF-8", colClasses = list(character = "p_raw"))
Y <- fread("umod_fig31_effects_table.csv", encoding = "UTF-8")
Z <- fread("umod_susie_coloc_table.csv", encoding = "UTF-8", colClasses = "character")
stopifnot(names(X)[1] == "section", names(Y)[1] == "row_type", names(Z)[1] == "section")
MK <- c("ᵃ", "ᵇ", "ᶜ", "ᵈ", "ᵉ", "ᶠ", "ᵍ", "ʰ", "ⁱ", "ʲ", "ᵏ", "ˡ", "ᵐ", "ⁿ", "ᵒ", "ᵖ")   # X row markers
strip_mk <- function(s) { for (ch in MK) s <- gsub(ch, "", s, fixed = TRUE); s }
X[, `:=`(an = strip_mk(Analysis), xid = .I, used = NA_character_)]
Y[, `:=`(yid = .I, used = NA_character_)]
for (j in c("Outcome / exposure", "Model / population", "Estimate (95% CI)", "p")) set(X, which(is.na(X[[j]])), j, "")
X[, `Model / population` := strip_mk(`Model / population`)]

xget <- function(an_, mo = NULL, oc = NULL) {
  r <- X[row_type == "estimate" & an == an_]
  if (!is.null(mo)) r <- r[`Model / population` == mo]
  if (!is.null(oc)) r <- r[`Outcome / exposure` == oc]
  if (nrow(r) != 1) stop(sprintf("X lookup '%s' / '%s' / '%s': %d rows", an_, toString(mo), toString(oc), nrow(r)))
  r
}
yget <- function(panel, a, pop, coding = NULL) {
  r <- Y[row_type != "section" & Panel == panel & `Analysis / outcome` == a & Population == pop]
  if (!is.null(coding)) r <- r[`Comparison / coding` == coding]
  if (nrow(r) != 1) stop(sprintf("Y lookup %s '%s' / %s / %s: %d rows", panel, a, pop, toString(coding), nrow(r)))
  r
}

# ---- row store and dedup log --------------------------------------------------------
R <- list(); LOG <- list(); DISC <- list(); CUR <- NA_character_
sec <- function(no, lab) { CUR <<- no; R[[length(R) + 1]] <<- data.table(section = no, row_type = "section", Analysis = lab) }
subsec <- function(lab) R[[length(R) + 1]] <<- data.table(section = CUR, row_type = "subsection", Analysis = lab)
put <- function(key, analysis, outcome, pop, coding, type, estimate, p, source, est = NA_real_, lo = NA_real_, hi = NA_real_)
  R[[length(R) + 1]] <<- data.table(section = CUR, row_type = "estimate", rkey = key, Analysis = analysis,
                                    Outcome = outcome, Population = pop, Coding = coding, Type = type,
                                    Estimate = estimate, p = p, source = source, est = est, lo = lo, hi = hi)
useX <- function(r, status) { if (!is.na(X[xid == r$xid, used])) stop("X row used twice: ", r$an, " / ", r$`Model / population`)
                              X[xid == r$xid, used := status] }
useY <- function(r, status) { if (!is.na(Y[yid == r$yid, used])) stop("Y row used twice: ", r$`Analysis / outcome`, " / ", r$Population)
                              Y[yid == r$yid, used := status] }
addX <- function(r, key, analysis, outcome, pop, coding, type = r$`Estimate type`, pct = FALSE) {
  useX(r, "kept")
  put(key, analysis, outcome, pop, coding, type,
      if (pct) eci(r$est, r$lo, r$hi, 1, TRUE) else r$`Estimate (95% CI)`, r$p,
      sprintf("X %s: %s", r$section, r$an), r$est, r$lo, r$hi)
}
addY <- function(r, key, analysis, outcome, pop, coding, type = r$`Estimate type`, p = r$p) {
  useY(r, "kept")
  put(key, analysis, outcome, pop, coding, type, r$`Estimate (95% CI)`, p,
      sprintf("Y %s: %s", r$Panel, r$`Analysis / outcome`), r$est, r$lo, r$hi)
}
# 'drop' duplicates 'keep' (both data.table rows with est/lo/hi/p); compare at display precision
dup <- function(keep, drop, from, what, pct = FALSE) {
  k <- if (pct) 100 else 1; dp <- if (pct) 1 else 2
  a <- round(c(keep$est, keep$lo, keep$hi) * k, dp); b <- round(c(drop$est, drop$lo, drop$hi) * k, dp)
  same_e <- isTRUE(all.equal(a, b)); same_p <- identical(keep$p, drop$p)
  maxdiff <- max(abs(c(keep$est, keep$lo, keep$hi) - c(drop$est, drop$lo, drop$hi)))
  if (from == "X") useX(drop, paste("duplicate of", what)) else useY(drop, paste("duplicate of", what))
  LOG[[length(LOG) + 1]] <<- data.table(from = from, row = what, same_display = same_e & same_p, max_abs_diff = maxdiff)
  if (!(same_e && same_p))
    DISC[[length(DISC) + 1]] <<- data.table(row = what, from = from,
      kept = paste(eci(keep$est, keep$lo, keep$hi, dp, pct), keep$p), dropped = paste(eci(drop$est, drop$lo, drop$hi, dp, pct), drop$p))
}

# Holm over the six panel-D comparisons of Y, within each population
ycmp <- Y[row_type == "comparison" & Panel == "D"]
stopifnot(ycmp[, .N, by = Population]$N == c(6, 6))
ycmp[, holm := p.adjust(p_raw, "holm"), by = Population]
holm_p <- function(r) sprintf("%s (Holm %s)", r$p, pfmt(ycmp[yid == r$yid, holm]))

# ---- 1. Published associations ----
sec("1", "1. Published associations of the A allele")
for (i in X[section == "A" & row_type == "estimate", xid]) {
  r <- X[xid == i]
  addX(r, paste0("pub_", i), r$an, r$`Outcome / exposure`, r$`Model / population`,
       if (startsWith(r$coding, "flipped")) "Per copy of A (reported per G; re-signed)" else "Per copy of A")
}

# ---- 2. Stone recurrence in All of Us ----
sec("2", "2. Stone recurrence in All of Us")
REC <- "Stone recurrence"
prim_t <- xget("Primary model")
addX(prim_t, "prim_trans", "Per-allele HR, primary model", REC, "Trans-ancestry", "Per copy of A (additive)")
addX(xget("Fully adjusted"), "fulladj", "Per-allele HR, fully adjusted", REC, "Trans-ancestry", "Per copy of A; further covariates (see notes)")
ANCX <- c(European = "EUR", African = "AFR", "admixed American" = "AMR", "East Asian" = "EAS", "South Asian" = "SAS")
for (a in names(ANCX)) {
  r <- xget("By genetic ancestry", sprintf("PWP + EAU; %s", a))
  addX(r, paste0("anc_", ANCX[[a]]), "Per-allele HR by genetic ancestry", REC, ANCX[[a]], "Per copy of A")
}
prim_e <- xget("By genetic ancestry", "PWP + EAU; European")
addX(xget("By genetic ancestry", "Fixed-effect meta-analysis of the five ancestries"), "anc_fe",
     "Per-allele HR by genetic ancestry", REC, "Five ancestries, fixed-effect meta-analysis", "Per copy of A")
for (pp in c("Trans-ancestry", "EUR", "AFR", "AMR", "EAS")) for (cmp in c("AG vs GG", "AA vs GG")) {
  r <- yget("B", "Stone recurrence", pp, cmp)
  addY(r, sprintf("geno_%s_%s", pp, cmp), "Genotype vs GG (codominant model)", REC, pp, sprintf("%s (not per allele)", cmp))
  if (pp == "Trans-ancestry") dup(r, xget("Genetic model", sprintf("Codominant, %s; all ancestries", cmp)), "X",
                                  sprintf("recurrence HR %s, trans-ancestry (Y B)", cmp))
}
for (m in c("Dominant (AG/AA vs GG)", "Recessive (AA vs AG/GG)"))
  addX(xget("Genetic model", sprintf("%s; all ancestries", m)), paste0("gm_", m), "Genetic model", REC, "Trans-ancestry", m)
addX(xget("SPARE recurrence GWAS look-up"), "spare", "SPARE recurrence GWAS look-up", REC,
     "Pooled across four ancestries (uncorrected)", "Per copy of A (reported per G; re-signed); HR = exp(β)")
for (g in c("GG (0 copies of A)", "AG (1 copy of A)", "AA (2 copies of A)")) for (t in 1:5) {
  r <- yget("A", sprintf("Mean cumulative recurrences at %d year%s", t, if (t > 1) "s" else ""), "Trans-ancestry", g)
  addY(r, sprintf("mcf_%s_%d", substr(g, 1, 2), t), "Mean cumulative recurrences by genotype",
       sprintf("Recurrences by %d year%s after the index stone", t, if (t > 1) "s" else ""), "Trans-ancestry", g,
       type = "Mean cumulative recurrences (unadjusted)")
}

# ---- 3. Conditional and joint models; effect modification ----
sec("3", "3. Conditional and joint models; effect modification (stone recurrence in All of Us)")
POPX <- c("all ancestries" = "Trans-ancestry", European = "EUR", African = "AFR")
for (v2 in c("rs12917707", "rs4293393")) for (pl in names(POPX))
  addX(xget("Conditional (two variants)", sprintf("PWP + EAU + %s; %s", v2, pl)), paste("cond2", v2, pl),
       "Conditional (two variants)", REC, POPX[[pl]], sprintf("Per copy of A, joint model with %s", v2))
for (pl in names(POPX))
  addX(xget("Conditional (four variants)", sprintf("PWP + EAU + rs12917707, rs76621572, rs7192797; %s", pl)), paste("cond4", pl),
       "Conditional (four variants)", REC, POPX[[pl]], "Per copy of A, joint model with rs12917707, rs76621572 and rs7192797")
for (i in X[row_type == "estimate" & startsWith(an, "Effect modification"), xid]) {
  r <- X[xid == i]; mo <- r$`Model / population`
  cod <- sub("^(PWP \\+ EAU|Any-event Cox); all ancestries; ", "", mo)
  cod <- if (r$`Estimate type` == "HR") paste0("Per copy of A; ", cod) else sub("^Interaction, ", "Interaction: ", cod)
  addX(r, paste0("em_", i), if (grepl("EAU", r$an)) "Effect modification: EAU risk group (any-event Cox)" else r$an,
       REC, "Trans-ancestry", cod)
}

# ---- 4. Urinary tract infection and eGFR (paired estimates and a comparison row per analysis; trans-ancestry, then EUR) ----
sec("4", "4. Urinary tract infection and eGFR in All of Us stone formers")
PD <- c("Trans-ancestry" = "all ancestries", EUR = "European")
first_total <- list()
for (pp in names(PD)) {
  xl <- PD[[pp]]
  subsec(if (pp == "EUR") "European ancestry (EUR)" else "Trans-ancestry")
  # a. adjusting for UTI
  B <- "Adjustment for UTI"
  r <- yget("D", "Adjusting for UTI: Not adjusted for UTI", pp)
  addY(r, paste("uti_total", pp), B, REC, pp, "Not adjusted for UTI (total effect; = primary model, section 2)")
  dup(r, xget("UTI as a time-varying mediator", sprintf("PWP + EAU; %s; not adjusted for UTI (total effect)", xl)), "X",
      sprintf("UTI total effect, %s", pp))
  first_total[[pp]] <- r
  r <- yget("D", "Adjusting for UTI: Adjusted for UTI (time-varying)", pp)
  addY(r, paste("uti_direct", pp), B, REC, pp, "Adjusted for time-varying UTI (direct effect)")
  dup(r, xget("UTI as a time-varying mediator", sprintf("PWP + EAU; %s; adjusted for time-varying UTI (direct effect)", xl)), "X",
      sprintf("UTI direct effect, %s", pp))
  r <- yget("D", "Adjusting for UTI: proportion mediated (indirect effect p)", pp)
  addY(r, paste("uti_prop", pp), B, REC, pp, "Difference: proportion mediated by UTI (p for the indirect effect)",
       type = "Proportion mediated", p = holm_p(r))
  dup(r, xget("UTI as a time-varying mediator", sprintf("%s; proportion mediated by UTI", xl)), "X",
      sprintf("proportion mediated by UTI, %s", pp), pct = TRUE)
  # b. prior UTI (reference = primary model, not repeated)
  addX(xget("UTI sensitivity analyses", sprintf("PWP + EAU; %s; Excluding UTI before the index stone", xl)),
       paste("prior", pp), "Prior UTI", REC, pp, "Excluding people with UTI before the index stone (vs all stone formers, section 2)")
  # c. UTI history, ever vs never
  B <- "UTI history (ever vs never)"
  r <- yget("D", "By UTI history: No UTIs", pp)
  addY(r, paste("hist_never", pp), B, REC, pp, "No UTI code on any date")
  dup(r, xget("UTI sensitivity analyses", sprintf("PWP + EAU; %s; Excluding UTI ever", xl)), "X", sprintf("UTI never, %s", pp))
  r <- yget("D", "By UTI history: UTIs at any time", pp)
  addY(r, paste("hist_ever", pp), B, REC, pp, "UTI code on any date (before or after the index stone)")
  dup(r, xget("UTI sensitivity analyses", sprintf("PWP + EAU; %s; Restricted to people with UTI ever", xl)), "X", sprintf("UTI ever, %s", pp))
  r <- yget("D", "By UTI history: interaction A × UTI ever", pp)
  addY(r, paste("hist_ratio", pp), B, REC, pp, "Difference: ratio of HRs, ever / never", p = holm_p(r))
  dup(r, xget("UTI sensitivity analyses", sprintf("PWP + EAU; %s; Interaction, UTI ever / never", xl)), "X", sprintf("UTI ever/never ratio, %s", pp))
  # d. first UTI
  B <- "First UTI (before vs after)"
  for (lab in c("Before", "After")) {
    r <- yget("D", sprintf("Before vs after first UTI: %s first UTI", lab), pp)
    addY(r, paste("first", lab, pp), B, REC, pp, sprintf("%s the first UTI", lab))
    dup(r, xget("Before vs after first UTI", sprintf("PWP + EAU; %s; %s first UTI", xl, tolower(lab))), "X", sprintf("%s first UTI, %s", lab, pp))
  }
  r <- yget("D", "Before vs after first UTI: interaction A × after first UTI", pp)
  addY(r, paste("first_ratio", pp), B, REC, pp, "Difference: ratio of HRs, after / before", p = holm_p(r), type = "Ratio of HRs")
  dup(r, xget("Before vs after first UTI", sprintf("%s; interaction, after / before", xl)), "X", sprintf("first UTI ratio, %s", pp))
  # e. recurrent UTI
  B <- "Recurrent UTI (before vs after)"
  for (lab in c("Before", "After")) {
    r <- yget("D", sprintf("Before vs after recurrent UTI: %s recurrent UTI", lab), pp)
    addY(r, paste("rec", lab, pp), B, REC, pp, sprintf("%s recurrent UTI", lab))
    dup(r, xget("Before vs after recurrent UTI", sprintf("PWP + EAU; %s; %s recurrent UTI", xl, tolower(lab))), "X", sprintf("%s recurrent UTI, %s", lab, pp))
  }
  r <- yget("D", "Before vs after recurrent UTI: interaction A × after recurrent UTI", pp)
  addY(r, paste("rec_ratio", pp), B, REC, pp, "Difference: ratio of HRs, after / before", p = holm_p(r), type = "Ratio of HRs")
  dup(r, xget("Before vs after recurrent UTI", sprintf("%s; interaction, after / before", xl)), "X", sprintf("recurrent UTI ratio, %s", pp))
  # f. type of recurrence
  B <- "Type of recurrence"
  r <- yget("D", "Type of recurrence: Not UTI-associated", pp)
  addY(r, paste("type_no", pp), B, "Recurrences without a UTI code (±30 d)", pp, "Per copy of A (cause-specific)")
  dup(r, xget("Recurrence type by UTI code", sprintf("PWP + EAU; %s", xl), "Recurrences without a UTI code"), "X", sprintf("recurrences without UTI code, %s", pp))
  r <- yget("D", "Type of recurrence: UTI-associated (±30 d)", pp)
  addY(r, paste("type_yes", pp), B, "Recurrences with a UTI code (±30 d)", pp, "Per copy of A (cause-specific)")
  dup(r, xget("Recurrence type by UTI code", sprintf("PWP + EAU; %s", xl), "UTI-coded recurrences"), "X", sprintf("recurrences with UTI code, %s", pp))
  r <- yget("D", "Type of recurrence: UTI-associated vs not", pp)
  addY(r, paste("type_ratio", pp), B, REC, pp, "Difference: ratio of HRs, with / without UTI code", p = holm_p(r), type = "Ratio of HRs")
  dup(r, xget("Recurrence type by UTI code", sprintf("PWP + EAU; %s", xl), "Ratio, UTI-coded / not UTI-coded"), "X", sprintf("recurrence type ratio, %s", pp))
  # g. adjusting for recurrent UTI (reference = total effect above, not repeated)
  B <- "Adjustment for recurrent UTI"
  dup(first_total[[pp]], yget("D", "Adjusting for recurrent UTI: Not adjusted for recurrent UTI", pp), "Y",
      sprintf("total effect (not adjusted for recurrent UTI) = not adjusted for UTI, %s", pp))
  r <- yget("D", "Adjusting for recurrent UTI: Adjusted for recurrent UTI", pp)
  addY(r, paste("ruti_direct", pp), B, REC, pp, "Adjusted for time-varying recurrent UTI (direct effect; vs total effect above)")
  dup(r, xget("Recurrent UTI as a time-varying mediator", sprintf("PWP + EAU; %s; adjusted for time-varying recurrent UTI", xl)), "X",
      sprintf("recurrent-UTI direct effect, %s", pp))
  r <- yget("D", "Adjusting for recurrent UTI: proportion mediated (indirect effect p)", pp)
  addY(r, paste("ruti_prop", pp), B, REC, pp, "Difference: proportion mediated by recurrent UTI (p for the indirect effect)",
       type = "Proportion mediated", p = holm_p(r))
  dup(r, xget("Recurrent UTI as a time-varying mediator", sprintf("%s; proportion mediated by recurrent UTI", xl)), "X",
      sprintf("proportion mediated by recurrent UTI, %s", pp), pct = TRUE)
  # h. other UTI sensitivity analyses (X only)
  for (s in c("Excluding UTI within 30 days of a stone", "Censored at first UTI after the index stone"))
    addX(xget("UTI sensitivity analyses", sprintf("PWP + EAU; %s; %s", xl, s)), paste(s, pp), "Other UTI sensitivity analyses", REC, pp, s)
  # i. context rows, not per A (trans-ancestry only)
  if (pp == "Trans-ancestry") {
    addX(xget("UTI as a time-varying mediator", "Time-varying UTI (not per A); all ancestries"), "ctx_uti",
         "UTI as a risk factor (not per A)", REC, pp, "Time-varying UTI vs none (not per A)")
    addX(xget("Recurrent UTI as a time-varying mediator", "Time-varying recurrent UTI (not per A); all ancestries"), "ctx_ruti",
         "UTI as a risk factor (not per A)", REC, pp, "Time-varying recurrent UTI vs none (not per A)")
  }
  # j. recurrent UTI as the outcome in stone formers
  addX(xget("Recurrent UTI in stone formers", sprintf("Logistic; %s", xl), "Recurrent UTI before the index stone"), paste("ruti_b", pp),
       "Recurrent UTI in stone formers", "Recurrent UTI before the index stone", pp, "Per copy of A (logistic)")
  addX(xget("Recurrent UTI in stone formers", sprintf("Cox; %s", xl), "Recurrent UTI after the index stone"), paste("ruti_a", pp),
       "Recurrent UTI in stone formers", "Recurrent UTI after the index stone", pp, "Per copy of A (Cox)")
  # k. eGFR
  addX(xget("eGFR", sprintf("Linear regression; %s", xl)), paste("egfr", pp), "eGFR", "eGFR before the index stone", pp, "Per copy of A (linear)")
  addX(xget("eGFR as a mediator", sprintf("%s; proportion mediated by baseline eGFR", xl)), paste("egfr_med", pp), "eGFR as a mediator", REC, pp,
       "Proportion mediated by baseline eGFR (bootstrap CI; no p)", pct = TRUE)
}

# ---- 5. Phenotypes across all AoU WGS participants ----
sec("5", "5. Other phenotypes across all All of Us WGS participants")
YPH <- c("Kidney stone" = "Kidney stones", "Kidney stone, no UTIs" = NA, "UTI" = "Urinary tract infection",
         "Pyelonephritis" = "Pyelonephritis", "CKD" = "Chronic kidney disease", "CKD stage 3+" = "CKD stage 3 or worse",
         "ESKD" = "End-stage kidney disease", "Hypertension" = "Hypertension", "Gout" = "Gout",
         "Cataract (negative control)" = "Cataract (negative control)")
dir_of <- function(r) sub(".*\\(expected direction ([^)]*)\\).*", "\\1", r$`Model / population`)
xph <- function(oc) X[row_type == "estimate" & an == "Phenome look-up" & `Outcome / exposure` == oc]
extra <- function(oc, key, lab) { r <- one <- xph(oc); stopifnot(nrow(r) == 1)
  lin <- startsWith(r$`Model / population`, "Linear")
  addX(r, key, if (lin) "Phenome look-up (linear)" else "Phenome look-up (logistic)", lab, "Trans-ancestry",
       sprintf("Per copy of A%s (expected direction %s)", if (grepl("vs no infection", r$`Model / population`)) " vs no infection" else "", dir_of(r))) }
for (ph in names(YPH)) {
  xr <- if (is.na(YPH[[ph]])) NULL else xph(YPH[[ph]])
  d <- if (is.null(xr)) "+" else dir_of(xr)
  for (pp in c("Trans-ancestry", "EUR")) {
    r <- yget("C", ph, pp)
    addY(r, paste("ph", ph, pp), "Phenome look-up (logistic)", ph, pp, sprintf("Per copy of A (expected direction %s)", d))
    if (pp == "Trans-ancestry" && !is.null(xr)) dup(r, xr, "X", sprintf("phenotype %s, trans-ancestry", ph))
  }
  if (ph == "UTI") extra("Recurrent UTI", "ph_ruti", "Recurrent UTI")
  if (ph == "Gout") { extra("eGFR", "ph_egfr", "eGFR"); extra("Serum urate", "ph_urate", "Serum urate") }
}

# ---- 6. Mendelian randomisation ----
sec("6", "6. Mendelian randomisation (per 1 SD genetically lower uromodulin)")
EXY <- c("Urinary uromodulin, raw" = "Urinary uromodulin, raw", "Urinary uromodulin, indexed to creatinine" = "Urinary uromodulin indexed to creatinine",
         "Circulating uromodulin" = "Circulating (plasma) uromodulin")
OCY <- c("Stone recurrence (AoU)" = "recurrence (AoU)", "Stone occurrence (MVP)" = "occurrence (MVP)",
         "Stone occurrence (UK Biobank)" = "occurrence (UK Biobank)", "Stone occurrence (AoU)" = "occurrence (All of Us)",
         "Stone occurrence (FinnGen R12)" = "occurrence (FinnGen)")
unify <- function(s) { s <- sub("Urinary uromodulin indexed", "Urinary uromodulin, indexed", s, fixed = TRUE)
  s <- sub("Circulating (plasma) uromodulin", "Circulating uromodulin", s, fixed = TRUE)
  s <- sub("→ recurrence", "→ stone recurrence", s, fixed = TRUE); sub("→ occurrence", "→ stone occurrence", s, fixed = TRUE) }
PRIM <- "Primary: random-effects IVW (UK Biobank LD, r² ≤ 0.1)"
for (i in Y[Panel == "E" & row_type == "estimate", yid]) {
  r <- Y[yid == i]; ex <- sub(": .*", "", r$`Analysis / outcome`); oc <- sub("^[^:]*: ", "", r$`Analysis / outcome`)
  xo <- sprintf("%s → %s", EXY[[ex]], OCY[[oc]])
  addY(r, paste("mr", ex, oc), PRIM, unify(xo), r$Population, r$`Comparison / coding`)
  dup(r, xget("Primary: random-effects IVW", oc = xo), "X", sprintf("MR primary %s", xo))
}
for (i in X[section == "E" & row_type == "estimate" & is.na(used), xid]) {
  r <- X[xid == i]
  addX(r, paste0("mrs_", i), r$an, unify(r$`Outcome / exposure`), "EUR", paste0("Per 1 SD lower; ", r$`Model / population`))
}

# ---- completeness and guards ----
A9 <- rbindlist(R, fill = TRUE)
left_x <- X[row_type == "estimate" & is.na(used)]; left_y <- Y[row_type != "section" & is.na(used)]
if (nrow(left_x) || nrow(left_y)) { print(left_x[, .(section, an, `Model / population`)]); print(left_y[, .(Panel, `Analysis / outcome`, Population)])
  stop("rows from X/Y not placed") }
stopifnot(!anyDuplicated(A9[row_type == "estimate", rkey]))
stopifnot(A9[grepl("not shown", Estimate), .N] == 2)
pr <- unlist(A9[, .(Analysis, Outcome, Population, Coding, Type, Estimate, p)])
stopifnot(!any(grepl("\\bn\\s*=|\\bN\\s*=|participants?\\s*[0-9]|events?\\s*[0-9]|cases?\\s*[0-9]|carriers\\s*[0-9]", pr[!is.na(pr)], ignore.case = TRUE)))

LOGd <- rbindlist(LOG); DISCd <- rbindlist(DISC)
cat("\nduplicates removed by source:\n"); print(LOGd[, .N, by = from])
cat("largest numeric difference between a kept row and its duplicate:", signif(max(LOGd$max_abs_diff), 3), "\n")
cat("discrepancies beyond display rounding:", nrow(DISCd), "\n"); if (nrow(DISCd)) print(DISCd)
cat("\nPart 11a rows per section (estimate rows):\n"); print(A9[row_type == "estimate", .N, by = section])

# ---- Part 11b from Z (+ footnote numbers from the same results files 15_make_umod_susie_coloc_table.R reads) ----
Z[is.na(Z)] <- ""
ZA <- Z[section == "A. Credible sets"]
ZA[, grp := fifelse(startsWith(col6, "Yes"), "Credible sets containing rs77924615",
             fifelse(col7 == "Yes", "Credible sets containing a UMOD promoter variant", "Other credible sets"))]
ZB <- Z[startsWith(section, "B. ")][, grp := sub("^B\\. Colocalisation \\(coloc\\.susie\\): ", "", section)]
ZC <- Z[startsWith(section, "C. ")]; ZD <- Z[startsWith(section, "D. ")]
stopifnot(nrow(ZA) + nrow(ZB) + nrow(ZC) + nrow(ZD) == nrow(Z))
HA <- c("Trait", "Set", "Size (variants)", "Lead variant", "Lead PIP", "Contains rs77924615", "Promoter set")
HB <- c("Trait 1", "Credible set (lead)", "Trait 2", "Credible set (lead)", "PP.H3", "PP.H4")
HC <- c("Trait", "Variants", "PP.H3 (p12 = 10⁻⁵)", "PP.H4 (p12 = 10⁻⁵)", "PP.H4 (p12 = 5 × 10⁻⁶)", "Top shared variant (posterior)")
HD <- c("Trait set", "Prior", "Traits in the cluster", "Candidate variant (share of posterior)", "Posterior", "Stable in (of 25 settings)")
cs <- fread("results/umod_susie_cs.csv"); cos <- fread("results/umod_coloc_susie.csv"); hy <- fread("results/umod_hyprcoloc.csv")
n_tested <- nrow(cos); n_shown <- nrow(ZB); stopifnot(n_shown == cos[H4 >= 0.5, .N])
fg <- cs[trait == "Occurrence, FinnGen R12"]; stopifnot(nrow(fg) == 1)
nvar <- unique(hy[, .(trait_set, n_variants)])
fg_lead <- ZA[startsWith(col1, "Occurrence, FinnGen"), col4]

# ---- CSV: one long file; positional columns c1-c7, with a 'header' row naming them for each table -------------
csvA <- A9[, .(part = paste0(TN, "a"), section, row_type, rkey, c1 = Analysis, c2 = Outcome, c3 = Population, c4 = Coding,
               c5 = Type, c6 = Estimate, c7 = p, est, lo, hi, source)]
hdr9a <- data.table(part = paste0(TN, "a"), section = "", row_type = "header", c1 = "Analysis", c2 = "Outcome / exposure",
                    c3 = "Population", c4 = "Comparison / coding", c5 = "Estimate type", c6 = "Estimate (95% CI)", c7 = "p")
zrows <- function(tab, s, h, d) rbind(data.table(part = paste0(TN, "b"), section = s, row_type = "header",
                                                 c1 = h[1], c2 = h[2], c3 = h[3], c4 = h[4], c5 = h[5], c6 = h[6], c7 = if (length(h) > 6) h[7] else ""),
                                      d[, .(part = paste0(TN, "b"), section = s, row_type = "estimate", c1, c2, c3, c4, c5, c6, c7)], fill = TRUE)
csvB <- rbind(zrows(ZA, "A", HA, ZA[, .(c1 = col1, c2 = col2, c3 = col3, c4 = col4, c5 = col5, c6 = col6, c7 = col7)]),
              zrows(ZB, "B", c(HB, "Group"), ZB[, .(c1 = col1, c2 = col2, c3 = col3, c4 = col4, c5 = col5, c6 = col6, c7 = grp)]),
              zrows(ZC, "C", HC, ZC[, .(c1 = col1, c2 = col2, c3 = col3, c4 = col4, c5 = col5, c6 = col6, c7 = "")]),
              zrows(ZD, "D", HD, ZD[, .(c1 = col1, c2 = col2, c3 = col3, c4 = col4, c5 = col5, c6 = col6, c7 = "")]))
# GWAS Catalog accession numbers are stripped from all displayed text
no_gcst <- function(x) { x <- gsub(";\\s*GCST[0-9]+", "", x); x <- gsub("\\s*\\(GCST[0-9]+\\)", "", x)
  x <- gsub(",?\\s*GCST[0-9]+", "", x); gsub("\\(\\s*\\)", "", x) }
out_all <- rbind(hdr9a, csvA, csvB, fill = TRUE)
for (cc in paste0("c", 1:7)) if (cc %in% names(out_all)) set(out_all, j = cc, value = no_gcst(out_all[[cc]]))
fwrite(out_all, OUT_CSV, bom = TRUE)

# ---- Word document ----
cell <- function(x) { x <- ifelse(is.na(x), "", x); gsub("|", "/", x, fixed = TRUE) }
rowmd <- function(v) paste0("| ", paste(cell(v), collapse = " | "), " |")
secmd <- function(txt, k, bold = TRUE) paste0("| §", if (bold) paste0("**", txt, "**") else paste0("*", txt, "*"), " |", strrep(" |", k - 1))
md9a <- A9[, ifelse(row_type == "section", secmd(Analysis, 7),
            ifelse(row_type == "subsection", secmd(Analysis, 7, bold = FALSE),
                   sprintf("| %s | %s | %s | %s | %s | %s | %s |", cell(Analysis), cell(Outcome), cell(Population), cell(Coding),
                           cell(Type), cell(Estimate), cell(p))))]
seprow <- function(w) paste0("|", paste0(":", strrep("-", w), collapse = "|"), "|")
grouped <- function(d, h, cols, w) {
  out <- c(rowmd(h), seprow(w)); g0 <- ""
  for (i in seq_len(nrow(d))) { if (d$grp[i] != g0) { out <- c(out, secmd(d$grp[i], length(h))); g0 <- d$grp[i] }
    out <- c(out, rowmd(unlist(d[i, ..cols]))) }
  out
}
plain <- function(d, h, cols, w) c(rowmd(h), seprow(w), apply(d[, ..cols], 1, rowmd))

mt <- one_meta <- fread("data_ours/umod_ancestry_meta_aou.csv")[model == "PWP + EAU"]; stopifnot(nrow(mt) == 1)
gm <- fread("data_ours/umod_genetic_models_aou.csv")
p_nonadd <- unique(gm[population == "All ancestries (ancestry-adjusted)" & model == "codominant", p_nonadditive]); stopifnot(length(p_nonadd) == 1)

foot9a <- c(
  paste0(
    "rs77924615 is chr16:20,381,010 G>A (GRCh38), in an intron of PDILT 28.3 kb upstream of UMOD; A is the uromodulin-lowering allele. ",
    "Every estimate is per copy of the A allele unless the row says otherwise (genotype vs GG; rows marked 'not per A'; ",
    "Mendelian randomisation per 1 SD genetically lower uromodulin). Sources that reported the G allele were re-signed ",
    "(β → −β, CI bounds negated and swapped). Sections 2–5 use All of Us (AoU) data. No counts are shown (AoU small-cell rule); ",
    "an estimate from a group of fewer than 20 participants is marked 'not shown (n < 20)'. Trans-ancestry = all AoU genetic ",
    "ancestry groups combined; EUR = European genetic ancestry. Rows beginning 'Difference:' compare the two estimates above them."),
  "",
  paste0(
    "**Section 1.** Sheng 2021 and NephQTL2 report β and p only; the 95% CI was back-calculated (SE = |β| / z). ",
    "The GWAS Catalog record for Verma 2024 (UTI) gives 0.071 per G allele, decrease (95% CI 0.054–0.087); shown per A."),
  "",
  paste0(
    "**Sections 2–4 (recurrence models).** Prentice–Williams–Peterson (PWP) gap-time Cox models stratified by event number ",
    "(Breslow ties), robust standard errors clustered on participant, adjusted for EAU high-risk status (re-ascertained at each stone event) ",
    "and, in trans-ancestry models only, genetic ancestry group; the primary model has no age, sex or principal-component terms. ",
    "Fully adjusted: further adjusted for prior CKD, UTI or pyelonephritis, hypertension and gout, thiazide and loop diuretic use in the prior year, ",
    "age, sex and PC1–4. ",
    sprintf("Fixed-effect meta-analysis: inverse-variance, of the African, admixed American, East Asian, European and South Asian estimates (I² %.0f%%, Q p = %s; random effects %s); ",
            100 * mt$I2, pfmt(mt$Q_p), eci(mt$re_hr, mt$re_lo, mt$re_hi)),
    "Middle Eastern ancestry was too small to fit. ",
    "Genotype vs GG: codominant model, AG and AA each vs GG; a genotype group was fitted only with at least 20 participants and 20 recurrences ",
    sprintf("(Middle Eastern and South Asian groups too small). Test of non-additivity (trans-ancestry codominant model) p = %s; the additive model is primary. ", pfmt(p_nonadd)),
    "SPARE look-up: pooled SPARE recurrent-event GWAS across four ancestries at the occurrence lead, not corrected for winner's curse; HR = exp(β). ",
    "Mean cumulative recurrences: Nelson–Aalen mean cumulative function from the index stone (counting-process intervals, not capped), ",
    "by genotype, all ancestries, unadjusted (descriptive); 95% CI from the robust (participant-clustered) standard error on the log scale; ",
    "value of the step function at 1–5 years."),
  "",
  paste0(
    "**Section 3.** Joint models with rs77924615 and the named variant(s): rs12917707 and rs4293393 tag the UMOD promoter haplotype; ",
    "rs76621572 (PDILT, circulating uromodulin) and rs7192797 (PDILT, eGFR) are the other signals correlated with rs77924615. ",
    "Effect modification: per-allele HR within each stratum and the ratio of HRs from the genotype × modifier product term. ",
    "EAU risk group: any-event Cox model (not stratified by event number) with a genotype × EAU interaction, clustered on participant; ",
    "RERI compares carriers of at least one A allele with non-carriers."),
  "",
  paste0(
    "**Section 4.** Laid out as thesis Table 21: paired estimates, then a 'Difference' row. UTI = a UTI or pyelonephritis code; ",
    "time-varying UTI switches on 30 days after its code (30-day lag). Adjustment for UTI / recurrent UTI: total effect (not adjusted; ",
    "the same model as the primary estimate in section 2, shown once as the reference) vs direct effect (with the time-varying covariate); ",
    "proportion mediated = 1 − log HR(direct) / log HR(total), 95% CI from a 300-replicate participant bootstrap; p is for the indirect effect ",
    "(bootstrap standard error). Prior UTI: participants with a UTI code before the index stone excluded; compared informally with the primary ",
    "estimate (overlapping samples, no formal test). UTI history: no UTI code on any date vs at least one, before or after the index stone ",
    "(selects on a future event); ratio from the A × UTI-ever interaction. First / recurrent UTI: follow-up split at the lagged switch-on; ",
    "A × period interaction; ratio = after / before. Recurrent UTI: codes within 14 days of the previous code form one episode; at least ",
    "2 episodes within 180 days or 3 within 365 days. Type of recurrence: a recurrence is UTI-associated if a UTI code is dated within 30 days ",
    "either side of it; cause-specific PWP models (the other type censored); ratio from a stacked Lunn–McNeil model stratified by event number ",
    "and type. Holm: the six 'Difference' p values (two proportions mediated, four ratios) are Holm-adjusted within each population. ",
    "UTI as a risk factor: HR for the time-varying UTI or recurrent-UTI covariate itself (not per A). Recurrent UTI in stone formers: ",
    "logistic model for recurrent UTI before the index stone, Cox model for recurrent UTI after it. eGFR: linear regression of eGFR ",
    "(mL/min/1.73 m²) before the index stone; proportion mediated by baseline eGFR with a participant cluster-bootstrap 95% CI and no p."),
  "",
  paste0(
    "**Section 5.** All AoU whole-genome-sequenced participants with EHR data (flagged samples excluded). Logistic (binary phenotypes) or ",
    "linear (eGFR, mL/min/1.73 m²; serum urate, mg/dL) regression on copies of A, adjusted for age at the census, age², sex and genetic ",
    "principal components 1–10, plus genetic ancestry group for trans-ancestry. Case: a qualifying ICD-10-CM/ICD-9-CM code on at least two ",
    "distinct dates; control: no qualifying code; people with a code on one date only were excluded. 'Kidney stone, no UTIs': kidney stone ",
    "cases and controls among people with no UTI or pyelonephritis code on any date. Recurrent UTI is compared with people with no infection. ",
    "Expected direction = direction expected for a uromodulin-lowering allele. Cataract is a negative control."),
  "",
  paste0(
    "**Section 6.** Two-sample cis-Mendelian randomisation, per 1 SD genetically lower uromodulin; HR for recurrence, OR for occurrence. ",
    "Exposures: urinary uromodulin, raw and indexed to creatinine (Joseph 2022; inverse-normal transformed; co-primary), and circulating ",
    "(plasma) uromodulin (UK Biobank Pharma Proteomics Project, Olink; Loya 2025; secondary). Instruments: genome-wide significant ",
    "(p < 5 × 10⁻⁸) exposure variants within ±250 kb of rs77924615 present in the exposure GWAS, the outcome GWAS and the LD reference, ",
    "LD-pruned at r² ≤ 0.1 (strongest first); random-effects inverse-variance weighted estimate with the LD correlation matrix ",
    "(MendelianRandomization::mr_ivw); LD from UK Biobank (PolyFun matrices, about 337,000 unrelated British-ancestry participants). ",
    "The primary instrument sets did not include rs77924615 or a proxy (r² ≥ 0.5). Instrument counts are numbers of variants. ",
    "Outcomes are European-ancestry GWAS to match the LD reference: recurrence = AoU European-ancestry SPARE recurrent-event GWAS; ",
    "occurrence = MVP, UK Biobank WGS and AoU European-ancestry GWAS and FinnGen R12. Other methods: top-variant Wald ratio, LD pruning at ",
    "r² ≤ 0.01 to 0.8, conditional selection and PC-GMM (range of point estimates). Weak-instrument-robust test: conditional likelihood ",
    "ratio 95% confidence set for the conditional set. Sets that include rs77924615: LD pruning at r² ≤ 0.5 or ≤ 0.8, or conditional ",
    "selection. rs77924615 alone: Wald ratio with rs77924615 as the only instrument."),
  "",
  paste0(
    "AFR, African ancestry; AMR, admixed American ancestry; AoU, All of Us; CI, confidence interval; CKD, chronic kidney disease; ",
    "CLR, conditional likelihood ratio; EAS, East Asian ancestry; EAU, European Association of Urology; eGFR, estimated glomerular ",
    "filtration rate; EHR, electronic health record; eQTL, expression quantitative trait locus; ESKD, end-stage kidney disease; EUR, ",
    "European ancestry; GWAS, genome-wide association study; HR, hazard ratio; ICD-10-CM/ICD-9-CM, International Classification of Diseases, ",
    "Tenth/Ninth Revision, Clinical Modification; IVW, inverse-variance weighted; LD, linkage disequilibrium; MR, Mendelian randomisation; ",
    "MVP, Million Veteran Program; OR, odds ratio; PC, principal component; PC-GMM, principal-components generalised method of moments; ",
    "pQTL, protein quantitative trait locus; PWP, Prentice–Williams–Peterson; RERI, relative excess risk due to interaction; SAS, South Asian ",
    "ancestry; SD, standard deviation; SPARE, saddlepoint-approximation recurrent-event GWAS method; UTI, urinary tract infection; ",
    "WGS, whole-genome sequencing."))

foot9b <- c(
  paste0(
    "European ancestry; ±250 kb of rs77924615; LD from UK Biobank (PolyFun matrices, about 337,000 British-ancestry participants). ",
    "**A–B.** SuSiE-RSS (L = 5, 95% coverage, minimum absolute correlation 0.5), LD regularised by the estimated LD mismatch; kriging_rss ",
    "flagged no variant in any trait. PIP = posterior inclusion probability. Promoter set = a credible set containing a UMOD promoter variant ",
    sprintf("(e.g. rs12917707). FinnGen occurrence was fine-mapped to a %d-variant set led by %s that does not contain rs77924615 (PIP of rs77924615 %s). ",
            fg$size, fg_lead, if (fg$pip_rs77924615 < 0.001) "< 0.001" else sprintf("%.3f", fg$pip_rs77924615)),
    "Credible sets were colocalised pair by pair with coloc.susie (default priors p1 = p2 = 10⁻⁴, p12 = 10⁻⁵). PP.H3 = posterior probability of ",
    "distinct causal variants; PP.H4 = posterior probability of a shared causal variant (> 0.8 taken as strong evidence). ",
    sprintf("B shows the %d of %d credible-set pairs with PP.H4 ≥ 0.5; the remainder had PP.H4 < 0.5; some trait pairs were not tested. ", n_shown, n_tested),
    "**C.** Recurrence (All of Us EUR, SPARE) produced no credible set, so it is shown with single-variant coloc.abf over the same window ",
    "(p12 = 10⁻⁵ primary; 5 × 10⁻⁶ sensitivity). ",
    "**D.** HyPrColoc (v0.0.2) on variants within ±250 kb present in every trait of the set with UK Biobank MAF ≥ 0.5% ",
    sprintf("(main set %s variants; extended set %s). ", format(nvar[trait_set == "main", n_variants], big.mark = ","),
            format(nvar[trait_set == "extended", n_variants], big.mark = ",")),
    "Main set: AoU EUR recurrence, occurrence (UK Biobank, MVP, FinnGen), urinary uromodulin and eGFR. Extended set: pooled AoU recurrence, ",
    "occurrence (UK Biobank, MVP, FinnGen), urinary, circulating (plasma) and serum (antibody and aptamer) uromodulin and eGFR. ",
    "Traits not listed in a cluster were not assigned to any cluster at that prior. Posterior = posterior probability that all traits in the ",
    "cluster share a causal variant. Stability = number of the 25 prior × threshold settings (prior.c 0.005–0.1; regional and alignment ",
    "thresholds 0.5–0.9) in which every pair of traits in the cluster clustered together."),
  "",
  paste0("AoU, All of Us; eGFR, estimated glomerular filtration rate; MAF, minor allele frequency; MVP, Million Veteran Program; ",
         "PIP, posterior inclusion probability; PP, posterior probability; SPARE, saddlepoint-approximation recurrent-event GWAS method; ",
         "UKB, UK Biobank."))

md <- c(
  sprintf("**Supplementary Table %s.** Effect estimates, fine-mapping and colocalisation at rs77924615 (UMOD).", TN), "",
  sprintf("**Part %sa. Effect estimates (per copy of the A allele unless stated)**", TN), "",
  rowmd(c("Analysis", "Outcome / exposure", "Population", "Comparison / coding", "Estimate type", "Estimate (95% CI)", "p")),
  seprow(c(22, 20, 12, 24, 11, 15, 12)), md9a, "", foot9a, "",
  "```{=openxml}", "<w:p><w:r><w:br w:type=\"page\"/></w:r></w:p>", "```", "",
  sprintf("**Part %sb. Fine-mapping and colocalisation**", TN), "",
  "**A. Credible sets (95%)**", "",
  grouped(ZA, HA, paste0("col", 1:7), c(30, 5, 8, 12, 8, 14, 8)), "",
  "**B. Colocalisation of credible sets (coloc.susie), pairs with PP.H4 ≥ 0.5**", "",
  grouped(ZB, HB, paste0("col", 1:6), c(30, 12, 30, 12, 8, 8)), "",
  "**C. Recurrence: single-variant colocalisation (coloc.abf; recurrence had no credible set)**", "",
  plain(ZC, HC, paste0("col", 1:6), c(30, 8, 10, 10, 12, 20)), "",
  "**D. Multi-trait colocalisation (HyPrColoc): clusters of traits sharing a causal variant**", "",
  plain(ZD, HD, paste0("col", 1:6), c(8, 14, 40, 16, 8, 10)), "",
  foot9b)
md <- no_gcst(md); stopifnot(!any(grepl("GCST", md)))
tmd <- tempfile(fileext = ".md"); writeLines(md, tmd)
stopifnot(system2(PANDOC, c(shQuote(tmd), "-f", "markdown", "-t", "docx", "-o", shQuote(OUT_DOCX))) == 0)
# table text 9 pt; § rows merged across all columns (bold/italic carried from the markdown); A4 landscape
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
             "n0 = len(xml)",
             "xml, k = re.subn(r'<w:sectPr\\b(?:[^>]*/>|.*?</w:sectPr>)(?=\\s*</w:body>)', LS, xml, flags=re.S)",
             "if k == 0: xml = xml.replace('</w:body>', LS + '</w:body>')",
             "zout = zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED)",
             "for it in zin.infolist(): zout.writestr(it, xml.encode() if it.filename == 'word/document.xml' else zin.read(it.filename))",
             "zout.close(); zin.close(); shutil.move(tmp, f)"), py)
stopifnot(system2("python3", c("-I", shQuote(py), shQuote(OUT_DOCX))) == 0)

# ---- Split version ----
# Five stand-alone tables 11a-11e, each with only its own footnotes.
# 11a published associations + other phenotypes (sections 1, 5)   11b recurrence (sections 2, 3)
# 11c UTI and eGFR (section 4)   11d Mendelian randomisation (section 6)   11e fine-mapping/colocalisation
# The integrated document above is also written; the split files are umod_supp_table11{a..e}.docx.
build_doc <- function(lines, out) {
  lines <- no_gcst(lines); stopifnot(!any(grepl("GCST", lines)))
  lines <- gsub("section 2", "Supplementary Table 11b", lines, fixed = TRUE)   # cross-references in the split tables
  stopifnot(!any(grepl("[Ss]ections? [0-9]", lines)))
  t1 <- tempfile(fileext = ".md"); writeLines(lines, t1)
  stopifnot(system2(PANDOC, c(shQuote(t1), "-f", "markdown", "-t", "docx", "-o", shQuote(out))) == 0)
  stopifnot(system2("python3", c("-I", shQuote(py), shQuote(out))) == 0)
}
gen <- sub("Sections 2–5 use All of Us \\(AoU\\) data\\. ", "", foot9a[1])
fn  <- function(i, head) sub("^\\*\\*[^*]+\\*\\*", paste0("**", head, "**"), foot9a[i])
ABB <- foot9a[length(foot9a)]
HDR7 <- c(rowmd(c("Analysis", "Outcome / exposure", "Population", "Comparison / coding", "Estimate type", "Estimate (95% CI)", "p")),
          seprow(c(22, 20, 12, 24, 11, 15, 12)))
rows_for <- function(secs) {
  keep <- A9$section %in% secs
  m <- md9a[keep]
  sub("(\\| §\\*\\*)[0-9]+\\. ", "\\1", m)          # drop the integrated section numbers from the header rows
}
SPLIT <- list(
  a = list(title = "Associations of rs77924615 (UMOD) with uromodulin, kidney function and other phenotypes",
           secs = c("1", "5"), notes = c(fn(3, "Published associations."), "", fn(11, "All of Us phenotypes."))),
  b = list(title = "Effect of rs77924615 (UMOD) on kidney stone recurrence in All of Us",
           secs = c("2", "3"), notes = c(fn(5, "Recurrence models."), "", fn(7, "Conditional models and effect modification."))),
  c = list(title = "Effect of rs77924615 (UMOD) on kidney stone recurrence by urinary tract infection status, and eGFR, in All of Us",
           secs = c("4"), notes = c(fn(5, "Recurrence models."), "", fn(9, "UTI analyses."))),
  d = list(title = "Cis-Mendelian randomisation of uromodulin on kidney stone recurrence and occurrence at the UMOD locus",
           secs = c("6"), notes = c(fn(13, "Mendelian randomisation.")))
)
stopifnot(length(foot9a) == 15)
for (k in names(SPLIT)) {
  s <- SPLIT[[k]]
  build_doc(c(sprintf("**Supplementary Table 11%s.** %s.", k, s$title), "", HDR7, rows_for(s$secs), "",
              gen, "", s$notes, "", ABB),
            sprintf("umod_supp_table11%s.docx", k))
}
build_doc(c("**Supplementary Table 11e.** Fine-mapping and colocalisation at rs77924615 (UMOD).", "",
            "**A. Credible sets (95%)**", "", grouped(ZA, HA, paste0("col", 1:7), c(30, 5, 8, 12, 8, 14, 8)), "",
            "**B. Colocalisation of credible sets (coloc.susie), pairs with PP.H4 ≥ 0.5**", "",
            grouped(ZB, HB, paste0("col", 1:6), c(30, 12, 30, 12, 8, 8)), "",
            "**C. Recurrence: single-variant colocalisation (coloc.abf; recurrence had no credible set)**", "",
            plain(ZC, HC, paste0("col", 1:6), c(30, 8, 10, 10, 12, 20)), "",
            "**D. Multi-trait colocalisation (HyPrColoc): clusters of traits sharing a causal variant**", "",
            plain(ZD, HD, paste0("col", 1:6), c(8, 14, 40, 16, 8, 10)), "", foot9b),
          "umod_supp_table11e.docx")
for (k in c("a", "b", "c", "d")) cat(sprintf("11%s: %d estimate rows\n", k, sum(A9$section %in% SPLIT[[k]]$secs & A9$row_type == "estimate")))
cat(sprintf("\nPart %sb rows: A %d credible sets | B %d of %d pairs | C %d | D %d\n", TN, nrow(ZA), n_shown, n_tested, nrow(ZC), nrow(ZD)))
cat("wrote", OUT_CSV, "and", OUT_DOCX, "\n")
