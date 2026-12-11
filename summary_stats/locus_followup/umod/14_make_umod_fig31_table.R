# Supplementary table of every effect estimate plotted in the UMOD recurrence figure (results/umod_figure2_recurrence,
# panels A-E; rs77924615), read from the same files and rows as the `figures` chunk of 08_rs77924615_followup.Rmd. Panel D
# also gets the comparisons between paired estimates (not plotted). No counts leave this script: group sizes are checked
# (>= 20) but never printed, and an estimate from a smaller group is shown as "not shown (n < 20)".
# Inputs (below DIR_UMOD): data_ours/ aggregate outputs of aou/notebooks/15_umod.ipynb; results/umod_cis_mr_panel_ukb*.csv.
# Outputs (DIR_UMOD): umod_fig31_effects_table.csv, umod_fig31_effects_table.docx (pandoc, then python3 sets 9-pt table text).
# Run from this folder: Rscript 14_make_umod_fig31_table.R
suppressMessages(library(data.table))
source("../config_local.R"); setwd(DIR_UMOD)                 # PANDOC
MIN_CELL <- 20L
SUPP <- "not shown (n < 20)"

# the Rmd's reader (aou_helpers chunk): drops the "(primary)" tag on EUR
aou <- function(f) {
  d <- fread(file.path("data_ours", f))
  if ("population" %in% names(d)) d[, population := sub(" (primary)", "", population, fixed = TRUE)]
  d
}
popl <- function(x) ifelse(grepl("^All", x), "Trans-ancestry", x)

# ---- formatting ---------------------------------------------------------------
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
ok_n <- function(...) { x <- c(...); length(x) > 0 && all(!is.na(x)) && all(x >= MIN_CELL) }

# ---- row store ----------------------------------------------------------------
R <- list()
sec <- function(panel, label) R[[length(R) + 1]] <<- data.table(row_type = "section", Panel = panel, analysis = label)
add <- function(panel, analysis, pop, coding, type, est, lo, hi, p = NA, ok = TRUE, dp = 2, pct = FALSE,
                plotted = TRUE) {
  R[[length(R) + 1]] <<- data.table(
    row_type = if (plotted) "estimate" else "comparison", Panel = panel, analysis = analysis, population = pop,
    coding = coding, type = type,
    estimate = if (!ok) SUPP else if (!is.finite(est)) "–" else eci(est, lo, hi, dp, pct),
    p_fmt = if (!ok) "–" else pfmt(p),
    est = if (ok) est else NA_real_, lo = if (ok) lo else NA_real_, hi = if (ok) hi else NA_real_,
    p = if (ok) as.numeric(p) else NA_real_, suppressed = !ok)
}

# ---- A. Mean cumulative recurrences by genotype (pB): Nelson-Aalen MCF, all ancestries ----
sec("A", "A. Cumulative recurrences by genotype (trans-ancestry)")
mcf <- aou("locus_chr16_20381010_mcf_all_aou.csv")[time <= 5][, copies := factor(allele_n, 0:2)]
stopifnot(setequal(unique(mcf$allele_n), 0:2))   # 15_umod writes the file only if every genotype group is >= 20
GT <- c(`0` = "GG (0 copies of A)", `1` = "AG (1 copy of A)", `2` = "AA (2 copies of A)")
for (g in names(GT)) for (t in 1:5) {
  r <- mcf[allele_n == as.integer(g) & time <= t][which.max(time)]   # value of the step function at t years
  add("A", sprintf("Mean cumulative recurrences at %d year%s", t, if (t > 1) "s" else ""), "Trans-ancestry",
      GT[[g]], "Mean cumulative recurrences", r$est, r$lo, r$hi)
}

# ---- B. Recurrence HR by genotype vs GG (pC): codominant PWP, each ancestry + pooled ----
sec("B", "B. Recurrence hazard ratio by genotype")
gm <- aou("umod_genotype_by_ancestry_aou.csv")[!population %in% c("SAS", "MID")]
gm <- gm[population %in% gm[is.finite(hr), unique(population)]][population != "Fixed-effect meta"]
gm[, pop := popl(population)]
POPB <- c("Trans-ancestry", "EUR", sort(setdiff(unique(gm$pop), c("Trans-ancestry", "EUR"))))   # figure, top to bottom
stopifnot(identical(POPB, c("Trans-ancestry", "EUR", "AFR", "AMR", "EAS")))
for (pp in POPB) for (cmp in c("AG vs GG", "AA vs GG")) {
  r <- gm[pop == pp & comparison == cmp]; stopifnot(nrow(r) == 1)
  ok <- ok_n(r$participants_gg, r$participants_geno, r$events_geno) && is.finite(r$hr)
  add("B", "Stone recurrence", pp, cmp, "HR", r$hr, r$lo, r$hi, r$p, ok = ok)
}

# ---- C. Other known associated phenotypes (pD): logistic, all WGS participants with EHR data ----
sec("C", "C. Other known associated phenotypes")
fpr <- aou("umod_fingerprint_aou.csv")[adjusted_for_promoter == FALSE & term == "rs77924615" &
                                         type == "binary (OR)" & population %in% c("EUR", "All ancestries")]
sbu <- aou("umod_stone_by_uti_aou.csv")[analysis == "never UTI/pyelonephritis" & population %in% c("EUR", "All ancestries")]
PH <- c(kidney_stone = "Kidney stone", stone_noinf = "Kidney stone, no UTIs", uti = "UTI",
        pyelonephritis = "Pyelonephritis", ckd = "CKD", ckd_stage3plus = "CKD stage 3+", eskd = "ESKD",
        hypertension = "Hypertension", gout = "Gout", cataract = "Cataract (negative control)")
for (ph in names(PH)) for (pp in c("All ancestries", "EUR")) {
  r <- if (ph == "stone_noinf") sbu[population == pp][, `:=`(estimate = or)] else fpr[population == pp & phenotype == ph]
  stopifnot(nrow(r) == 1)
  add("C", PH[[ph]], popl(pp), "Per copy of A", "OR", r$estimate, r$lo, r$hi, r$p,
      ok = ok_n(r$n_cases, r$n_controls))
}

# ---- D. Urinary tract infection (pE): recurrence HR per copy of A, 30-day lag ----
sec("D", "D. Urinary tract infection")
med30 <- aou("umod_uti_mediation_aou.csv")[lag_days == 30]
us    <- aou("umod_uti_sensitivity_aou.csv")
tv    <- aou("umod_uti_tv_interaction_aou.csv")[lag_days == 30]
ty    <- aou("umod_uti_recurrence_type_aou.csv")
rm30  <- aou("umod_ruti_mediation_aou.csv")[lag_days == 30]
rr    <- aou("umod_ruti_recurrence_aou.csv")[lag_days == 30 & analysis == "rs77924615 x recurrent UTI"]
PD <- c("All ancestries (ancestry-adjusted)", "EUR")
one <- function(d) { stopifnot(nrow(d) == 1); d }
dadd <- function(block, label, pp, est, lo, hi, p, ok) add("D", sprintf("%s: %s", block, label), popl(pp),
                                                           "Per copy of A", "HR", est, lo, hi, p, ok = ok)
cmp_add <- function(block, what, pp, type, est, lo, hi, p, ok, pct = FALSE, dp = 2)
  add("D", sprintf("%s: %s", block, what), popl(pp), "Comparison (not plotted)", type, est, lo, hi, p,
      ok = ok, pct = pct, dp = dp, plotted = FALSE)
# 1. Adjusting for UTI (total vs direct effect)
B1 <- "Adjusting for UTI"
for (lab in c("Not adjusted for UTI", "Adjusted for UTI (time-varying)")) for (pp in PD) {
  r <- one(med30[population == pp]); ok <- ok_n(r$participants, r$events, r$participants_infected)
  if (grepl("^Not", lab)) dadd(B1, lab, pp, r$hr_total, r$total_lo, r$total_hi, r$total_p, ok) else
    dadd(B1, lab, pp, r$hr_direct, r$direct_lo, r$direct_hi, r$direct_p, ok)
}
for (pp in PD) { r <- one(med30[population == pp])
  cmp_add(B1, "proportion mediated (indirect effect p)", pp, "Proportion mediated", r$prop_mediated, r$prop_lo,
          r$prop_hi, r$indirect_p, ok_n(r$participants, r$events, r$participants_infected), pct = TRUE, dp = 1) }
# 2. Adjusting for recurrent UTI
B2 <- "Adjusting for recurrent UTI"
for (lab in c("Not adjusted for recurrent UTI", "Adjusted for recurrent UTI")) for (pp in PD) {
  r <- one(rm30[population == pp]); ok <- ok_n(r$participants, r$events)
  if (grepl("^Not", lab)) dadd(B2, lab, pp, r$hr_total, r$total_lo, r$total_hi, r$total_p, ok) else
    dadd(B2, lab, pp, r$hr_direct, r$direct_lo, r$direct_hi, r$direct_p, ok)
}
for (pp in PD) { r <- one(rm30[population == pp])
  cmp_add(B2, "proportion mediated (indirect effect p)", pp, "Proportion mediated", r$prop_mediated, r$prop_lo,
          r$prop_hi, r$indirect_p, ok_n(r$participants, r$events), pct = TRUE, dp = 1) }
# 3. By UTI history (never / ever)
B3 <- "By UTI history"
UH <- c("No UTIs" = "excluding UTI/pyelonephritis ever", "UTIs at any time" = "only participants with UTI/pyelonephritis ever")
for (lab in names(UH)) for (pp in PD) {
  r <- one(us[population == pp & analysis == UH[[lab]]])
  dadd(B3, lab, pp, r$hr, r$lo, r$hi, r$p, ok_n(r$participants, r$events))
}
for (pp in PD) { r <- one(us[population == pp & grepl("^interaction", analysis)])
  cmp_add(B3, "interaction A × UTI ever", pp, "Ratio of HRs", r$hr, r$lo, r$hi, r$p, ok_n(r$participants, r$events)) }
# 4. Before vs after first UTI
B4 <- "Before vs after first UTI"
for (lab in c("Before first UTI", "After first UTI")) for (pp in PD) {
  r <- one(tv[population == pp]); ok <- ok_n(r$participants, r$participants_infected, r$events_before, r$events_after)
  if (grepl("^Before", lab)) dadd(B4, lab, pp, r$hr_before, r$before_lo, r$before_hi, r$before_p, ok) else
    dadd(B4, lab, pp, r$hr_after, r$after_lo, r$after_hi, r$after_p, ok)
}
for (pp in PD) { r <- one(tv[population == pp])
  cmp_add(B4, "interaction A × after first UTI", pp, "Ratio of HRs (after/before)", r$ratio, r$ratio_lo, r$ratio_hi,
          r$p_interaction, ok_n(r$participants, r$participants_infected, r$events_before, r$events_after)) }
# 5. Before vs after recurrent UTI
B5 <- "Before vs after recurrent UTI"
for (lab in c("Before recurrent UTI", "After recurrent UTI")) for (pp in PD) {
  r <- one(rr[population == pp & term == sprintf("rs77924615 %s recurrent UTI", tolower(sub(" recurrent UTI", "", lab)))])
  dadd(B5, lab, pp, r$hr, r$lo, r$hi, r$p, ok_n(r$participants, r$events))
}
for (pp in PD) { r <- one(rr[population == pp & grepl("^interaction", term)])
  cmp_add(B5, "interaction A × after recurrent UTI", pp, "Ratio of HRs (after/before)", r$hr, r$lo, r$hi, r$p,
          ok_n(r$participants, r$events)) }
# 6. Type of recurrence (cause-specific)
B6 <- "Type of recurrence"
TY <- c("Not UTI-associated" = "non-infective recurrences",
        "UTI-associated (±30 d)" = "infection-associated recurrences (UTI/pyelonephritis within 30 days)")
for (lab in names(TY)) for (pp in PD) {
  r <- one(ty[population == pp & outcome == TY[[lab]]])
  dadd(B6, lab, pp, r$hr, r$lo, r$hi, r$p, ok_n(r$participants, r$events))
}
for (pp in PD) { r <- one(ty[population == pp & grepl("^difference", outcome)])
  ev <- ty[population == pp & outcome %in% TY, events]
  cmp_add(B6, "UTI-associated vs not", pp, "Ratio of HRs (UTI-associated/not)", r$hr, r$lo, r$hi, r$p,
          ok_n(r$participants, ev)) }

# ---- E. Mendelian randomisation (pF): primary cis-MR, per 1 SD genetically LOWER uromodulin ----
sec("E", "E. Mendelian randomisation")
EXL <- c(uumod = "Urinary uromodulin, raw", uucr = "Urinary uromodulin, indexed to creatinine",
         umod_plasma = "Circulating uromodulin")
mr <- rbindlist(lapply(names(EXL), function(e) {
  f <- if (e == "umod_plasma") "results/umod_cis_mr_panel_ukb.csv" else sprintf("results/umod_cis_mr_panel_ukb_%s.csv", e)
  fread(f)[primary == TRUE, .(outcome, ratio, lo, hi, p, n_var, ex = e)]
}))
OUT <- c("Recurrence, AoU EUR (SPARE)", "Occurrence, MVP EUR", "Occurrence, UKB WGS EUR", "Occurrence, AoU EUR",
         "Occurrence, FinnGen R12")
stopifnot(nrow(mr) == 15, setequal(mr$outcome, OUT))
OUTL <- c("Recurrence, AoU EUR (SPARE)" = "Stone recurrence (AoU)", "Occurrence, MVP EUR" = "Stone occurrence (MVP)",
          "Occurrence, UKB WGS EUR" = "Stone occurrence (UK Biobank)", "Occurrence, AoU EUR" = "Stone occurrence (AoU)",
          "Occurrence, FinnGen R12" = "Stone occurrence (FinnGen R12)")
for (o in OUT) for (e in names(EXL)) {
  r <- one(mr[outcome == o & ex == e])
  add("E", sprintf("%s: %s", EXL[[e]], OUTL[[o]]), if (grepl("FinnGen", o)) "Finnish (EUR)" else "EUR",
      sprintf("Per 1 SD lower; %d instrument%s", r$n_var, if (r$n_var == 1) "" else "s"),
      if (grepl("^Recurrence", o)) "HR" else "OR", r$ratio, r$lo, r$hi, r$p)
}

# ---- assemble, guard, write CSV ----
tab <- rbindlist(R, fill = TRUE)
out <- tab[, .(row_type, Panel, `Analysis / outcome` = analysis, Population = population,
               `Comparison / coding` = coding, `Estimate type` = type, `Estimate (95% CI)` = estimate, p = p_fmt,
               est, lo, hi, p_raw = p, suppressed)]
for (j in names(out)[3:8]) set(out, which(is.na(out[[j]])), j, "")
# no counts anywhere in the printed columns (instrument counts in panel E are not participant counts)
stopifnot(!any(grepl("\\bn\\s*=|\\bN\\s*=|participants?\\s*[0-9]|events?\\s*[0-9]|cases?\\s*[0-9]",
                     unlist(out[, 3:8]), ignore.case = TRUE)))
fwrite(out, "umod_fig31_effects_table.csv", bom = TRUE)
cat("rows per panel (plotted estimates / comparisons):\n")
print(out[row_type != "section", .(plotted = sum(row_type == "estimate"), comparisons = sum(row_type == "comparison")), by = Panel])
cat("suppressed cells (n < 20):\n"); print(out[suppressed %in% TRUE, .(Panel, `Analysis / outcome`, Population, `Comparison / coding`)])

# ---- Word table: pandoc pipe table -> docx, then python -I sets the table font ----
cell <- function(x) gsub("|", "/", x, fixed = TRUE)
md_rows <- out[, ifelse(row_type == "section",
                        sprintf("| §**%s** | | | | | | |", cell(`Analysis / outcome`)),
                        sprintf("| %s | %s | %s | %s | %s | %s | %s |", Panel, cell(`Analysis / outcome`), cell(Population),
                                cell(`Comparison / coding`), cell(`Estimate type`), cell(`Estimate (95% CI)`), cell(p)))]
foot <- c(
  "*Supplementary Table X.* Effect estimates plotted in Figure 31 (rs77924615, UMOD). Per copy of the A allele unless stated.",
  "",
  paste0(
    "rs77924615 is chr16:20,381,010 G>A (GRCh38); A is the uromodulin-lowering allele. Panels A–D: All of Us (AoU). ",
    "No counts are shown (AoU small-cell rule); an estimate from a group of fewer than 20 participants is marked 'not shown (n < 20)'. ",
    "Trans-ancestry = all AoU genetic ancestry groups combined. ",
    "Rows marked 'Comparison (not plotted)' test the difference between the two estimates of a panel D block; they are not drawn in the figure."),
  "",
  paste0(
    "**A.** Nelson–Aalen mean cumulative function of recurrences from the index stone (counting-process intervals, not capped), ",
    "by copies of A, all genetic ancestries; 95% CI from the robust (participant-clustered) standard error on the log scale. ",
    "Descriptive: not adjusted for ancestry or any covariate. Value of the step function at 1–5 years after the index stone."),
  "",
  paste0(
    "**B and D.** Prentice–Williams–Peterson (PWP) gap-time Cox models stratified by event number (Breslow ties), ",
    "robust standard errors clustered on participant, adjusted for EAU high-risk status (updated at each stone event) and, ",
    "for trans-ancestry models, genetic ancestry group (single-ancestry models have no ancestry term). ",
    "B: codominant model, AG and AA each vs GG (not per allele); a genotype group was fitted only with at least 20 participants and 20 recurrences. ",
    "Middle Eastern and South Asian ancestry groups were too small to fit and are not plotted."),
  "",
  paste0(
    "**C.** All AoU whole-genome-sequenced participants with EHR data (flagged samples excluded). Logistic regression on copies of A, ",
    "adjusted for age at the census, age², sex and genetic principal components 1–10, plus genetic ancestry group for trans-ancestry. ",
    "Case: a qualifying ICD-10-CM/ICD-9-CM code on at least two distinct dates; control: no qualifying code; people with a code on one date only were excluded. ",
    "'Kidney stone, no UTIs': kidney stone cases and controls among people with no UTI or pyelonephritis code on any date. ",
    "Cataract is a negative control."),
  "",
  paste0(
    "**D.** UTI = a UTI or pyelonephritis code. Time-varying UTI switches on 30 days after its code (30-day lag). ",
    "Adjusting for UTI / recurrent UTI: total effect (not adjusted) vs direct effect (with the time-varying covariate); ",
    "the two 'not adjusted' estimates are the same model on two differently split data sets. ",
    "Proportion mediated = 1 − log HR(direct)/log HR(total), 95% CI from a 300-replicate participant bootstrap; its p is for the indirect effect (bootstrap standard error). ",
    "Recurrent UTI: codes within 14 days of the previous code form one episode; at least 2 episodes within 180 days or 3 within 365 days. ",
    "By UTI history: no UTI code on any date vs at least one, before or after the index stone (selects on a future event). ",
    "Before vs after first / recurrent UTI: follow-up split at the lagged switch-on; A × period interaction; ratio of HRs = after/before. ",
    "Type of recurrence: a recurrence is UTI-associated if a UTI code is dated within 30 days either side of it; cause-specific PWP models ",
    "(the other type censored); ratio of HRs from a stacked Lunn–McNeil model stratified by event number and type."),
  "",
  paste0(
    "**E.** Two-sample cis-Mendelian randomisation, per 1 SD genetically lower uromodulin; HR for recurrence, OR for occurrence. ",
    "Exposures: urinary uromodulin, raw and indexed to creatinine (Joseph et al. 2022; inverse-normal transformed; co-primary), ",
    "and circulating uromodulin (UK Biobank Olink, Loya et al. 2025; secondary). Instruments: genome-wide significant (p < 5 × 10⁻⁸) ",
    "exposure variants within ±250 kb of rs77924615 present in the exposure GWAS, the outcome GWAS and the LD reference, ",
    "LD-pruned at r² ≤ 0.1 (strongest first); random-effects inverse-variance weighted estimate with the LD correlation matrix ",
    "(MendelianRandomization::mr_ivw). LD from UK Biobank (PolyFun matrices, about 337,000 unrelated British-ancestry participants). ",
    "Outcomes are European-ancestry GWAS to match the LD reference: recurrence = AoU European-ancestry SPARE recurrent-event GWAS; ",
    "occurrence = MVP, UK Biobank WGS and AoU European-ancestry GWAS and FinnGen R12. Instrument counts are numbers of variants."),
  "",
  paste0("AFR, African ancestry; AMR, admixed American ancestry; AoU, All of Us; CI, confidence interval; CKD, chronic kidney disease; ",
         "EAS, East Asian ancestry; EAU, European Association of Urology; EHR, electronic health record; ESKD, end-stage kidney disease; ",
         "EUR, European ancestry; GWAS, genome-wide association study; HR, hazard ratio; ",
         "ICD-10-CM/ICD-9-CM, International Classification of Diseases, Tenth/Ninth Revision, Clinical Modification; ",
         "LD, linkage disequilibrium; MVP, Million Veteran Program; OR, odds ratio; PWP, Prentice–Williams–Peterson; ",
         "SD, standard deviation; SPARE, saddlepoint-approximation recurrent-event GWAS method; UTI, urinary tract infection; ",
         "WGS, whole-genome sequencing."))
md <- c("| Panel | Analysis / outcome | Population | Comparison / coding | Estimate type | Estimate (95% CI) | p |",
        paste0("|:", strrep("-", 4), "|:", strrep("-", 30), "|:", strrep("-", 10), "|:", strrep("-", 16), "|:",
               strrep("-", 12), "|:", strrep("-", 14), "|:", strrep("-", 9), "|"),
        md_rows, "", foot)
tmd <- tempfile(fileext = ".md"); writeLines(md, tmd)
docx <- "umod_fig31_effects_table.docx"
stopifnot(system2(PANDOC, c(shQuote(tmd), "-f", "markdown", "-t", "docx", "-o", shQuote(docx))) == 0)
# table text to 9 pt; section rows (marked §) merged across all seven columns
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
cat("wrote umod_fig31_effects_table.csv and", docx, "(", out[row_type == "estimate", .N], "plotted estimates,",
    out[row_type == "comparison", .N], "comparison rows )\n")
