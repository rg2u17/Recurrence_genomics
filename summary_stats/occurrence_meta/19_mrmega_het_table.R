# =============================================================================
# 19_mrmega_het_table.R -- heterogeneity at the MR-MEGA sensitivity loci as Word
# -----------------------------------------------------------------------------
# Input:  sensitivity/mrmega_fuma790545_loci_heterogeneity.csv (18_mrmega_fuma_loci_het.R) -- the lead
#         variants of the FUMA genomic risk loci (MHC excluded) of the 13-cohort MR-MEGA on LDSC-corrected
#         inputs, with I2 and Cochran's Q from the LDSC-corrected cohort inputs (ldsc_gc/inputs) and
#         MR-MEGA's ancestry-correlated / residual heterogeneity p.
# Rows:   loci passing Bonferroni (0.05 / number of loci) on Cochran's Q or either MR-MEGA heterogeneity test.
# Output (DIR_META): sensitivity/table19_mrmega_heterogeneity.{csv,docx}. Needs pandoc (env PANDOC) and python3.
# Run from this folder: Rscript 19_mrmega_het_table.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
L <- fread("sensitivity/mrmega_fuma790545_loci_heterogeneity.csv"); B <- 0.05 / nrow(L)
sup <- c("0"="⁰","1"="¹","2"="²","3"="³","4"="⁴","5"="⁵","6"="⁶","7"="⁷","8"="⁸","9"="⁹","-"="⁻")
pfmt <- function(p) vapply(p, function(x) {
  if (x >= 0.1) return(sprintf("%.2f", x)); if (x >= 0.01) return(sprintf("%.2g", x))
  e <- floor(log10(x)); m <- round(x / 10^e, 1); if (m >= 10) { m <- 1; e <- e + 1 }
  paste0(sprintf("%.1f", m), " × 10", paste(sup[strsplit(as.character(e), "")[[1]]], collapse = "")) }, "")
bold <- function(s, sig) ifelse(sig, paste0("**", s, "**"), s)
# FUMA excludes the MHC, so there is no MHC row.
T <- L[Q_p < B | P_anc_het < B | P_res_het < B][order(CHR, BP)]
T[, gene := fifelse(label_source == "primary Manhattan", paste0("*", label, "*"), paste0("*", label, "*†"))]
out <- T[, .(Locus = rsid, `Associated gene` = gene, `Cohorts, n` = K, `I²` = sprintf("%.0f%%", 100 * I2),
             `Cochran's Q, p` = bold(pfmt(Q_p), Q_p < B),
             `MR-MEGA ancestry heterogeneity, p` = bold(pfmt(P_anc_het), P_anc_het < B),
             `MR-MEGA residual heterogeneity, p` = bold(pfmt(P_res_het), P_res_het < B))]
fwrite(out, "sensitivity/table19_mrmega_heterogeneity.csv")
md <- c(paste0("| ", paste(names(out), collapse = " | "), " |"),
        "|:---------------|:-------------------|---------:|-----:|------------:|-------------:|-------------:|",
        apply(out, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")), "",
        sprintf(paste0("*Table 19.* Heterogeneity statistics at the lead variants of the MR-MEGA sensitivity analysis (13 cohorts, ",
                       "LDSC-corrected inputs, three axes of genetic variation; %d genomic risk loci defined by FUMA) that passed ",
                       "Bonferroni-corrected significance (p < %s, 0.05/%d; in bold) on Cochran's Q or either MR-MEGA heterogeneity test. ",
                       "Locus = FUMA lead variant. I² and Cochran's Q are across the cohorts carrying the lead variant. ",
                       "Gene names are those of the primary labelled Manhattan plot%s. The MHC was excluded."),
                nrow(L), pfmt(B), nrow(L),
                if (any(T$label_source != "primary Manhattan")) "; † FUMA nearest gene (locus not labelled in the primary meta)" else ""))
tmd <- tempfile(fileext = ".md"); writeLines(md, tmd)
docx <- "sensitivity/table19_mrmega_heterogeneity.docx"
stopifnot(system2(PANDOC, c(shQuote(tmd), "-f", "markdown", "-t", "docx", "-o", shQuote(docx))) == 0)
py <- tempfile(fileext = ".py")
writeLines(c("import sys, zipfile, re, shutil",
             "f = sys.argv[1]; tmp = f + '.tmp'; zin = zipfile.ZipFile(f); xml = zin.read('word/document.xml').decode()",
             "SZ = '<w:sz w:val=\"20\" /><w:szCs w:val=\"20\" />'",
             "def fix(t):",
             "    t = re.sub(r'<w:rPr>', '<w:rPr>' + SZ, t)",
             "    return re.sub(r'<w:r>(?!<w:rPr>)', '<w:r><w:rPr>' + SZ + '</w:rPr>', t)",
             "xml = re.sub(r'<w:tbl>.*?</w:tbl>', lambda m: fix(m.group(0)), xml, flags=re.S)",
             "zout = zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED)",
             "for it in zin.infolist(): zout.writestr(it, xml.encode() if it.filename == 'word/document.xml' else zin.read(it.filename))",
             "zout.close(); zin.close(); shutil.move(tmp, f)"), py)
stopifnot(system2("python3", c("-I", shQuote(py), shQuote(docx))) == 0)
print(out); cat("wrote", docx, "\n")
