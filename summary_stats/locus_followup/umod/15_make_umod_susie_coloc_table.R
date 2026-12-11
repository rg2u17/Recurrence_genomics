# Supplementary table of the SuSiE fine-mapping and colocalisation results at rs77924615 (UMOD); reads results only.
# Inputs (DIR_UMOD/results, from 08_rs77924615_followup.Rmd chunks susie, coloc_susie and coloc_abf, and 10_umod_hyprcoloc.R):
#   umod_susie_cs.csv, umod_susie_cs_members.csv, umod_coloc_susie.csv, umod_coloc.csv, umod_hyprcoloc.csv, umod_hyprcoloc_grid.csv
# Outputs (DIR_UMOD): umod_susie_coloc_table.csv, umod_susie_coloc_table.docx (pandoc, then python3 sets 9-pt table text).
# Run from this folder: Rscript 15_make_umod_susie_coloc_table.R
suppressMessages(library(data.table))
source("../config_local.R"); setwd(DIR_UMOD)                 # PANDOC
LEAD_BP <- 20381010L

cs  <- fread("results/umod_susie_cs.csv")
mem <- fread("results/umod_susie_cs_members.csv")
cos <- fread("results/umod_coloc_susie.csv")
abf <- unique(fread("results/umod_coloc.csv"))

CODE <- c(egfr = "eGFR (CKDGen + UK Biobank)", occ_aou_eur = "Occurrence, AoU EUR", occ_finngen = "Occurrence, FinnGen R12",
          occ_mvp_eur = "Occurrence, MVP EUR", occ_ukb_wgs = "Occurrence, UKB WGS EUR",
          umod_plasma = "Circulating uromodulin (UK Biobank)", umod_serum_ab = "Serum uromodulin (CHS, GCKD, KORA, LURIC, ORIGIN)",
          uucr = "Urine uromodulin/creatinine (Joseph 2022)", uumod = "Urine uromodulin (Joseph 2022)")
mem[, trait_long := CODE[trait]]
stopifnot(!anyNA(mem$trait_long))
# display names
show <- function(x) {
  x <- sub("^Urine uromodulin/creatinine", "Urinary uromodulin indexed to creatinine", x)
  x <- sub("^Urine uromodulin", "Urinary uromodulin", x)
  x <- sub("^Occurrence, UKB WGS EUR", "Occurrence, UK Biobank", x)
  x <- sub("^Occurrence, MVP EUR", "Occurrence, MVP", x)
  x <- sub("^Occurrence, AoU EUR", "Occurrence, All of Us", x)
  x <- sub("^Occurrence, FinnGen R12", "Occurrence, FinnGen R12", x)
  x <- sub("^Recurrence, AoU EUR \\(SPARE\\)", "Recurrence, All of Us (SPARE)", x)
  x
}
# variant label: rsID from the credible-set members where available, else chr16:position
rs_of <- unique(mem[grepl("^rs", id), .(bp, id)])
KNOWN <- c(`20381010` = "rs77924615", `20356368` = "rs12917707", `20356323` = "rs12922822")
vlab <- function(bp) {
  bp <- as.integer(bp)
  vapply(bp, function(b) {
    r <- rs_of[bp == b, id]
    if (length(r)) r[1] else if (!is.na(KNOWN[as.character(b)])) KNOWN[as.character(b)] else sprintf("chr16:%s", format(b, big.mark = ","))
  }, character(1))
}
f2 <- function(x, k = 2) ifelse(is.na(x), "–", ifelse(x >= 0.995 & k == 2, sprintf("%.3f", x), sprintf(paste0("%.", k, "f"), x)))
pp <- function(x) ifelse(is.na(x), "–", ifelse(x < 0.001, "< 0.001", ifelse(x > 0.999, "> 0.999", sprintf("%.3f", x))))

# ---- A. credible sets ----------------------------------------------------------------------------
A <- cs[cs != "none"]
A[, lead := vlab(lead_bp)]
A[, group := fifelse(contains_rs77924615, "rs77924615", fifelse(contains_promoter, "UMOD promoter", "Other"))]
A <- A[order(match(group, c("rs77924615", "UMOD promoter", "Other")), trait)]
tabA <- A[, .(c1 = show(trait), c2 = cs, c3 = size, c4 = lead, c5 = pp(lead_pip),
              c6 = fifelse(contains_rs77924615, sprintf("Yes (PIP %s)", pp(pip_rs77924615)), "No"),
              c7 = fifelse(contains_promoter, "Yes", "No"))]
none <- cs[cs == "none"]
# FinnGen and recurrence notes
fg <- cs[trait == "Occurrence, FinnGen R12"]

# ---- B. coloc.susie, pairs with H4 >= 0.5 ---------------------------------------------------------
cos[, `:=`(bp1 = as.integer(sub(":.*", "", hit1)), bp2 = as.integer(sub(":.*", "", hit2)))]
B <- cos[H4 >= 0.5]
B[, group := fifelse(bp1 == LEAD_BP & bp2 == LEAD_BP, "Both credible sets led by rs77924615",
             fifelse(bp1 == LEAD_BP | bp2 == LEAD_BP, "One credible set led by rs77924615", "Neither credible set led by rs77924615"))]
B <- B[order(match(group, c("Both credible sets led by rs77924615", "One credible set led by rs77924615",
                             "Neither credible set led by rs77924615")), -H4)]
tabB <- B[, .(group, c1 = show(trait1), c2 = vlab(bp1), c3 = show(trait2), c4 = vlab(bp2), c5 = pp(H3), c6 = pp(H4))]
n_tested <- nrow(cos); n_shown <- nrow(B)

# ---- C. recurrence: coloc.abf (no credible set) ---------------------------------------------------
C <- abf[trait1 == "Recurrence, AoU EUR (SPARE)"]
C[, bp := as.integer(sub(":.*", "", top_shared))]
C <- dcast(C, trait2 + nsnps ~ p12, value.var = c("H3", "H4"))   # columns H3_1e-05, H3_5e-06, H4_1e-05, H4_5e-06
top <- unique(abf[trait1 == "Recurrence, AoU EUR (SPARE)" & p12 == 1e-5, .(trait2, top_shared, top_shared_PP)])
C <- top[C, on = "trait2"]
C[, top := vlab(as.integer(sub(":.*", "", top_shared)))]
h3a <- grep("^H3_1e", names(C), value = TRUE); h4a <- grep("^H4_1e", names(C), value = TRUE)
h3b <- grep("^H3_5e", names(C), value = TRUE); h4b <- grep("^H4_5e", names(C), value = TRUE)
C <- C[order(-get(h4a))]
tabC <- C[, .(c1 = show(trait2), c2 = format(nsnps, big.mark = ","), c3 = pp(get(h3a)), c4 = pp(get(h4a)),
              c5 = pp(get(h4b)), c6 = sprintf("%s (%s)", top, pp(top_shared_PP)))]

# ---- D. HyPrColoc (multi-trait; 10_umod_hyprcoloc.R) ------------------------------------------
hy <- fread("results/umod_hyprcoloc.csv"); hg <- fread("results/umod_hyprcoloc_grid.csv")
HLAB <- c(rec_aou_eur = "recurrence (AoU EUR)", rec_aou_pooled = "recurrence (AoU pooled)", occ_ukb_wgs = "occurrence (UKB)",
          occ_mvp_eur = "occurrence (MVP)", occ_finngen = "occurrence (FinnGen)", uumod = "urinary uromodulin",
          umod_plasma = "circulating (plasma) uromodulin", umod_serum_ab = "serum uromodulin (antibody)",
          umod_serum_apt = "serum uromodulin (aptamer)", egfr = "eGFR")
SETTR <- list(main = c("rec_aou_eur", "occ_ukb_wgs", "occ_mvp_eur", "occ_finngen", "uumod", "egfr"),
              extended = c("rec_aou_pooled", "occ_ukb_wgs", "occ_mvp_eur", "occ_finngen", "uumod", "umod_plasma",
                           "umod_serum_ab", "umod_serum_apt", "egfr"))
lab_list <- function(codes) paste(HLAB[codes], collapse = ", ")
# stability: share of the 25 prior x threshold settings in which every pair of the cluster's traits clustered together
stab <- function(set, codes) {
  if (length(codes) < 2) return(NA_real_)
  pr <- combn(codes, 2, simplify = FALSE)
  min(vapply(pr, function(p) { z <- hg[trait_set == set & ((trait1 == p[1] & trait2 == p[2]) | (trait1 == p[2] & trait2 == p[1])), share_clustered]
                               if (length(z)) z[1] else NA_real_ }, numeric(1)), na.rm = TRUE)
}
D <- hy[traits != "None"]
D[, codes := lapply(strsplit(traits, ",\\s*"), trimws)]
D[, members := vapply(codes, lab_list, character(1))]
D[, stable := mapply(function(s, cd) stab(s, cd), trait_set, codes)]
D[, out := mapply(function(s, cd) lab_list(setdiff(SETTR[[s]], cd)), trait_set, codes)]
D[, cand := vlab(as.integer(sub(":.*", "", candidate_snp)))]
tabD <- D[, .(c1 = fifelse(trait_set == "main", "Main", "Extended"),
              c2 = fifelse(setting == "primary", "Default (prior.c 0.02)", "p12 = 10⁻⁵ (matches coloc)"),
              c3 = members, c4 = sprintf("%s (%.0f%%)", cand, 100 * posterior_explained_by_snp),
              c5 = sprintf("%.2f", posterior_prob),
              c6 = ifelse(is.na(stable), "–", sprintf("%d/25", round(25 * stable))))]
nvar <- unique(hy[, .(trait_set, n_variants)])

# ---- CSV (long, one table with a section column) --------------------------------------------------
out_csv <- rbindlist(list(
  tabA[, .(section = "A. Credible sets", col1 = c1, col2 = c2, col3 = as.character(c3), col4 = c4, col5 = c5, col6 = c6, col7 = c7)],
  tabB[, .(section = paste0("B. Colocalisation (coloc.susie): ", group), col1 = c1, col2 = c2, col3 = c3, col4 = c4, col5 = c5, col6 = c6, col7 = "")],
  tabC[, .(section = "C. Recurrence (coloc.abf)", col1 = c1, col2 = c2, col3 = c3, col4 = c4, col5 = c5, col6 = c6, col7 = "")],
  tabD[, .(section = "D. HyPrColoc", col1 = c1, col2 = c2, col3 = c3, col4 = c4, col5 = c5, col6 = c6, col7 = "")]))
fwrite(out_csv, "umod_susie_coloc_table.csv")

# ---- docx: three pipe tables under one caption -----------------------------------------------------
pipe <- function(head, rows) c(paste0("| ", paste(head, collapse = " | "), " |"),
                               paste0("|", paste(rep(":---", length(head)), collapse = "|"), "|"),
                               apply(rows, 1, function(r) paste0("| ", paste(gsub("\\|", "/", r), collapse = " | "), " |")))
secrow <- function(txt, k) paste0("| **", txt, "** |", paste(rep(" |", k - 1), collapse = ""))
bodyB <- unlist(lapply(unique(tabB$group), function(g) c(secrow(g, 6),
  apply(tabB[group == g, .(c1, c2, c3, c4, c5, c6)], 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))))
md <- c(
  "**Supplementary Table X.** SuSiE fine-mapping and colocalisation at rs77924615 (UMOD), European ancestry, ±250 kb, UK Biobank LD reference.", "",
  "**A. Credible sets (95%)**", "",
  pipe(c("Trait", "Set", "Size (variants)", "Lead variant", "Lead PIP", "Contains rs77924615", "Promoter set"), tabA), "",
  "**B. Colocalisation of credible sets (coloc.susie), pairs with PP.H4 ≥ 0.5**", "",
  c(paste0("| ", paste(c("Trait 1", "Credible set (lead)", "Trait 2", "Credible set (lead)", "PP.H3", "PP.H4"), collapse = " | "), " |"),
    "|:---|:---|:---|:---|:---|:---|", bodyB), "",
  "**C. Recurrence: single-variant colocalisation (coloc.abf; recurrence had no credible set)**", "",
  pipe(c("Trait", "Variants", "PP.H3 (p12 = 10⁻⁵)", "PP.H4 (p12 = 10⁻⁵)", "PP.H4 (p12 = 5 × 10⁻⁶)", "Top shared variant (posterior)"), tabC), "",
  "**D. Multi-trait colocalisation (HyPrColoc): clusters of traits sharing a causal variant**", "",
  pipe(c("Trait set", "Prior", "Traits in the cluster", "Candidate variant (share of posterior)", "Posterior", "Stable in (of 25 settings)"), tabD), "",
  paste0("HyPrColoc (v0.0.2) on variants within ±250 kb present in every trait of the set with UK Biobank MAF ≥ 0.5% (",
         sprintf("main set %s variants; extended set %s). ", format(nvar[trait_set == "main", n_variants], big.mark = ","),
                 format(nvar[trait_set == "extended", n_variants], big.mark = ",")),
         "Main set: AoU EUR recurrence, occurrence (UKB, MVP, FinnGen), urinary uromodulin and eGFR. Extended set: pooled AoU recurrence, ",
         "occurrence (UKB, MVP, FinnGen), urinary, circulating (plasma) and serum (antibody and aptamer) uromodulin and eGFR. ",
         "Traits not listed in a cluster were not assigned to any cluster at that prior. Posterior = posterior probability that all traits ",
         "in the cluster share a causal variant. Stability = number of the 25 prior × threshold settings (prior.c 0.005–0.1; regional and ",
         "alignment thresholds 0.5–0.9) in which every pair of traits in the cluster clustered together."), "",
  paste0("SuSiE-RSS (L = 5, 95% coverage, minimum absolute correlation 0.5) on summary statistics within ±250 kb of rs77924615, ",
         "with LD from UK Biobank (PolyFun matrices, about 337,000 British-ancestry participants) regularised by the estimated LD ",
         "mismatch; kriging_rss flagged no variant in any trait. Credible sets were colocalised pair by pair with coloc.susie ",
         "(default priors p1 = p2 = 10⁻⁴, p12 = 10⁻⁵). PIP = posterior inclusion probability. PP.H3 = posterior probability of distinct ",
         "causal variants; PP.H4 = posterior probability of a shared causal variant (> 0.8 taken as strong evidence). ",
         sprintf("Section B shows the %d of %d credible-set pairs with PP.H4 ≥ 0.5; the remainder had PP.H4 < 0.5. ", n_shown, n_tested),
         "Some trait pairs were not tested. ",
         sprintf("FinnGen occurrence was fine-mapped to a %d-variant set led by %s that does not contain rs77924615 (PIP of rs77924615 %s). ",
                 fg$size, vlab(fg$lead_bp), pp(fg$pip_rs77924615)),
         "Recurrence (All of Us EUR, SPARE) produced no credible set, so it is shown with single-variant coloc.abf over the same window ",
         "(p12 = 10⁻⁵ as primary; 5 × 10⁻⁶ as sensitivity). Promoter set = a credible set containing a UMOD promoter variant (e.g. rs12917707). ",
         "Abbreviations: eGFR = estimated glomerular filtration rate; MVP = Million Veteran Program; SPARE = saddle point approximation ",
         "for recurrent events.")
)
tmd <- tempfile(fileext = ".md"); writeLines(md, tmd)
docx <- "umod_susie_coloc_table.docx"
stopifnot(system2(PANDOC, c(shQuote(tmd), "-f", "markdown", "-t", "docx", "-o", shQuote(docx))) == 0)
py <- tempfile(fileext = ".py")
writeLines(c("import sys, zipfile, re, shutil",
             "f = sys.argv[1]; tmp = f + '.tmp'; zin = zipfile.ZipFile(f); xml = zin.read('word/document.xml').decode()",
             "SZ = '<w:sz w:val=\"18\" /><w:szCs w:val=\"18\" />'",
             "def fix(t):",
             "    t = re.sub(r'<w:rPr>', '<w:rPr>' + SZ, t)",
             "    return re.sub(r'<w:r>(?!<w:rPr>)', '<w:r><w:rPr>' + SZ + '</w:rPr>', t)",
             "xml = re.sub(r'<w:tbl>.*?</w:tbl>', lambda m: fix(m.group(0)), xml, flags=re.S)",
             "zout = zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED)",
             "for it in zin.infolist(): zout.writestr(it, xml.encode() if it.filename == 'word/document.xml' else zin.read(it.filename))",
             "zout.close(); zin.close(); shutil.move(tmp, f)"), py)
stopifnot(system2("python3", c("-I", shQuote(py), shQuote(docx))) == 0)
cat(sprintf("A: %d credible sets | B: %d of %d pairs shown | C: %d recurrence pairs | D done\nwrote %s and umod_susie_coloc_table.csv\n",
            nrow(tabA), n_shown, n_tested, nrow(tabC), docx))
