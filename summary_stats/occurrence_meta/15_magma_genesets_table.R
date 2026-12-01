# =============================================================================
# 15_magma_genesets_table.R -- MAGMA gene-set table of the primary occurrence GWAS as Word
# -----------------------------------------------------------------------------
# Input:  fuma_results_job<S2G_JOB>/magma_genesets_significant.csv (14_fuma_results.R)
# Output: fuma_results_job<S2G_JOB>/table20_magma_genesets_compact.{csv,docx}
# Columns: gene set (BP/MF/CC = GO branch, C2 = MSigDB curated), genes tested, significant genes n (%), beta (95% CI), P.
# Layout: wide first column, 10 pt, each row on one or at most two lines.
# Needs pandoc (env PANDOC) and python3 (sets the table font to 10 pt).
# Run from this folder: S2G_JOB=<id> Rscript 15_magma_genesets_table.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
D <- paste0("fuma_results_job", Sys.getenv("S2G_JOB", "790327"))
gs <- fread(file.path(D, "magma_genesets_significant.csv"))[order(p)]
pre <- function(x) fcase(startsWith(x, "GOBP_"), "BP: ", startsWith(x, "GOMF_"), "MF: ", startsWith(x, "GOCC_"), "CC: ", default = "C2: ")
nice <- function(x) {
  y <- tolower(gsub("_", " ", sub("^(GOBP|GOMF|GOCC)_", "", x)))
  for (r in list(c("\\brna\\b", "RNA"), c("\\bdna\\b", "DNA"), c("\\bii\\b", "II"), c("^matzuk ovulation$", "ovulation (Matzuk)"),
                 c("sequence specific", "sequence-specific"), c("nucleobase containing", "nucleobase-containing"),
                 c("^DNA binding transcription", "DNA-binding transcription"),
                 c("^3 5 cyclic amp", "3′,5′-cyclic AMP"), c("^su kidney$", "kidney-specific genes (Su)"),
                 c("^pid cmyb pathway$", "PID c-Myb pathway"), c("^reactome runx3 regulates p14 arf$", "RUNX3 regulates p14ARF (Reactome)"))) y <- gsub(r[1], r[2], y)
  paste0(toupper(substr(y, 1, 1)), substring(y, 2))
}
sup <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴", "5" = "⁵", "6" = "⁶",
         "7" = "⁷", "8" = "⁸", "9" = "⁹", "-" = "⁻")
pfmt <- function(p) { e <- floor(log10(p)); m <- p / 10^e
  paste0(sprintf("%.2f", m), " × 10", sapply(strsplit(as.character(e), ""), function(d) paste(sup[d], collapse = ""))) }
out <- gs[, .(`Gene set (GO)` = paste0(pre(set), nice(set)), `Genes tested` = format(ngenes, big.mark = ",", trim = TRUE),
              `Significant genes, n (%)` = sprintf("%d (%.1f%%)", n_sig_genes, pct_sig_genes),
              `β (95% CI)` = sprintf("%.2f (%.2f–%.2f)", beta, beta - 1.96 * se, beta + 1.96 * se), P = pfmt(p))]
fwrite(out, file.path(D, "table20_magma_genesets_compact.csv"))

n_sig <- fread(file.path(D, "magma_genes_significant.csv"))[, .N]; n_all <- fread(file.path(D, "magma_genes_all.csv"))[, .N]
md <- c("| Gene set (GO) | Genes tested | Significant genes, n (%) | β (95% CI) | P |",
        paste0("|:", strrep("-", 42), "|", strrep("-", 8), ":|", strrep("-", 12), ":|", strrep("-", 19), ":|", strrep("-", 13), ":|"),
        out[, sprintf("| %s | %s | %s | %s | %s |", `Gene set (GO)`, `Genes tested`, `Significant genes, n (%)`, `β (95% CI)`, P)], "",
        sprintf("*Table 20.* Gene sets significantly associated with kidney stones meta-analysis GWAS (MAGMA; Bonferroni p < %s across %s gene sets). %s%s%s",
                pfmt(0.05 / gs$n_sets_tested[1]), format(gs$n_sets_tested[1], big.mark = ","),
                "Genes tested: the set's genes that MAGMA could test (with variants in the GWAS). ",
                sprintf("Significant genes: those passing the MAGMA gene-based Bonferroni threshold (%s of %s genes, %.1f%% overall); the gene-set test is competitive, so a set can be significant with few or no individually significant genes. ",
                        format(n_sig, big.mark = ","), format(n_all, big.mark = ","), 100 * n_sig / n_all),
                "β: MAGMA competitive gene-set coefficient, 95% CI = β ± 1.96 SE. GO = Gene Ontology (MSigDB C5 collection), BP = biological process, MF = molecular function, CC = cellular component; C2 = MSigDB curated gene set (Molecular Signatures Database)."))
tmd <- tempfile(fileext = ".md"); writeLines(md, tmd)
docx <- file.path(D, "table20_magma_genesets_compact.docx")
stopifnot(system2(PANDOC, c(shQuote(tmd), "-f", "markdown", "-t", "docx", "-o", shQuote(docx))) == 0)
# table text to 10 pt (pandoc has no table font setting)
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
cat("wrote", docx, "(", nrow(out), "gene sets )\n")
