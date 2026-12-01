# =============================================================================
# 16_fuma_loci_table.R -- table of the primary occurrence GWAS loci (one row per labelled FUMA locus) as Word
# -----------------------------------------------------------------------------
# Columns: Genomic locus | Lead SNP rsID | Novelty | Chromosome | Position (GRCh38) | p | Nearest gene (within 250 kb),
# for the FUMA SNP2GENE job of the primary IVW + LDSC meta (env JOB, job number).
# Source: the labelled Manhattan's table (plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv, written by
# 13_manhattan_fuma_style.R with the same job), so the labels and known/novel calls are the Manhattan's. Rows:
#   * each labelled FUMA locus, at its Manhattan anchor (the FUMA lead; where the lead has no GRCh38 rsID, its
#     strongest candidate SNP); FUMA loci left unlabelled are omitted (not counted as loci);
#   * labelled peaks that are not FUMA leads: "<locus> (secondary)" when inside a FUMA locus's GRCh38 span, "MHC"
#     for the MHC (FUMA excludes it), otherwise "Outside FUMA loci".
# FUMA loci: FUMA's lead rsID, with GRCh38 position and p from the meta (matched by chromosome and p). Other rows:
# the meta's variant at the labelled position (primary/new_meta_ivw_ldsc.txt.gz).
# Output (DIR_META): primary/fuma790327_loci_table.{csv,docx}. Needs pandoc (env PANDOC) and python3.
# Run from this folder: JOB=<id> Rscript 16_fuma_loci_table.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
JOB <- Sys.getenv("JOB", "790327")
m <- fread("plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv")
fl <- fread(file.path(DIR_FUMA, paste0("FUMA_job", JOB), "GenomicRiskLoci.txt"))
stopifnot(sum(m$locus != "extra") == nrow(fl))   # the Manhattan table was drawn from this job
m <- m[drawn == TRUE & !is.na(label) & label != ""]

# meta values at each anchor position (smallest p at that position)
key <- unique(m[, .(CHR, BP)])
tmp <- tempfile(); fwrite(key, tmp, sep = "\t", col.names = FALSE)
d <- fread(cmd = sprintf("gzcat primary/new_meta_ivw_ldsc.txt.gz | awk -F'\\t' 'NR==FNR{k[$1\":\"$2];next} FNR==1 || (($3\":\"$4) in k)' '%s' -", tmp))
stopifnot(all(c("rsid", "CHR", "BP", "P") %in% names(d)))
d <- d[order(P)][!duplicated(paste(CHR, BP)), .(CHR, BP, rsid, P)]
m <- d[m, on = c("CHR", "BP")]
stopifnot(all(!is.na(m$P)))
# FUMA locus rows: the FUMA lead itself, matched to the meta by chromosome and p (FUMA reprints the submitted p;
# relative difference < 1e-6), so rsID = FUMA's lead, p = the meta's, position = the meta's GRCh38 BP of that variant.
fp <- fl[, .(locus = as.character(GenomicLocus), f_rsid = rsID, f_chr = chr, f_p = p)]
g <- fread(cmd = "gzcat primary/new_meta_ivw_ldsc.txt.gz | awk -F'\\t' 'NR==1 || $9 < 5e-8'", select = c("rsid", "CHR", "BP", "P"))
mt <- rbindlist(lapply(seq_len(nrow(fp)), function(i) {
  z <- g[CHR == fp$f_chr[i] & abs(P / fp$f_p[i] - 1) < 1e-6]
  if (nrow(z) > 1) z <- z[order(rsid != fp$f_rsid[i])][1]
  data.table(locus = fp$locus[i], f_rsid = fp$f_rsid[i], mBP = if (nrow(z)) z$BP else NA_integer_, mP = if (nrow(z)) z$P else NA_real_) }))
stopifnot(all(!is.na(mt$mBP)))
m <- mt[m, on = "locus"]
m[locus != "extra", `:=`(rsid = f_rsid, BP = mBP, P = mP)]
m[, c("f_rsid", "mBP", "mP") := NULL]
# row label
spans <- m[locus != "extra", .(locus = as.integer(locus), CHR, lo, hi)]
m[, row := fifelse(locus != "extra", locus, NA_character_)]
for (i in which(m$locus == "extra")) {
  if (m$CHR[i] == 6 && m$BP[i] >= 28510120 && m$BP[i] <= 33480577) { set(m, i, "row", "MHC"); next }
  z <- spans[CHR == m$CHR[i] & lo <= m$BP[i] & hi >= m$BP[i]]
  set(m, i, "row", if (nrow(z)) sprintf("%d (secondary)", z$locus[1]) else "Outside FUMA loci")
}
m[, ord := suppressWarnings(as.numeric(locus))]
m[is.na(ord), ord := { z <- suppressWarnings(as.numeric(sub(" .*", "", row))); fifelse(is.na(z), NA_real_, z + 0.5) }]
# MHC and outside rows: place by position between the neighbouring loci
for (i in which(is.na(m$ord))) {
  prev <- m[!is.na(ord) & (CHR < m$CHR[i] | (CHR == m$CHR[i] & BP < m$BP[i]))][order(-CHR, -BP)][1]
  set(m, i, "ord", if (nrow(prev)) floor(prev$ord) + 0.6 else 0.1)
}
setorder(m, ord, BP)
sci <- function(p) toupper(formatC(p, format = "e", digits = 2))
lab <- function(x) fcase(x == "AC006458.3*", "lncRNA, AC006458.3", default = x)
out <- m[, .(`Genomic locus` = row, `Lead SNP rsID` = rsid,
             Novelty = fifelse(is.na(known_by) | known_by == "", "Novel", "Known"),
             Chromosome = CHR, `Position (GRCh38)` = format(BP, big.mark = ","), p = sci(P),
             `Nearest gene (within 250 kb)` = lab(label))]
fwrite(out, "primary/fuma790327_loci_table.csv")
unl <- fl[!GenomicLocus %in% as.integer(m[locus != "extra", locus])]

md <- c(paste0("| ", paste(names(out), collapse = " | "), " |"),
        "|:------------------|:--------------|:-------|------:|---------------:|---------:|:-----------------------|",
        apply(out, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")), "",
        sprintf(paste0("*Table.* Genomic risk loci of the primary occurrence meta-analysis (13 cohorts, fixed-effect IVW, LDSC-corrected; ",
                       "FUMA SNP2GENE job %s, %d loci). p: meta-analysis p-value of the lead variant. Known: a published kidney stone ",
                       "signal within 250 kb (Lovegrove et al. 2025, Cao et al. 2025 or the GWAS Catalog). Secondary: a separately ",
                       "labelled peak inside a FUMA locus. The MHC is excluded by FUMA and shown separately. %s"),
                JOB, nrow(fl),
                if (nrow(unl)) sprintf("Locus %s (lead %s) is not shown: no gene label.", paste(unl$GenomicLocus, collapse = ", "),
                                       paste(unl$rsID, collapse = ", ")) else ""))
tmd <- tempfile(fileext = ".md"); writeLines(md, tmd)
docx <- "primary/fuma790327_loci_table.docx"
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
cat(sprintf("rows %d | FUMA loci shown %d of %d | known %d | novel %d | secondary %d | MHC %d | outside %d\n",
            nrow(out), sum(m$locus != "extra"), nrow(fl), sum(out$Novelty == "Known"), sum(out$Novelty == "Novel"),
            sum(grepl("secondary", out$`Genomic locus`)), sum(out$`Genomic locus` == "MHC"), sum(out$`Genomic locus` == "Outside FUMA loci")))
cat("FUMA lead rsID differs from the Manhattan table at:\n"); print(m[locus != "extra" & lead_rsID != rsid, .(locus, lead_rsID, rsid, anchor, label)])
cat("wrote", docx, "\n")
