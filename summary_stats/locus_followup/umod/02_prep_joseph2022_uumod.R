# Urinary uromodulin GWAS (Joseph et al., JASN 2022; PMID 35228297) -> UMOD region files for the follow-up.
#
# Source: Edinburgh DataShare, "Data pertaining to publication: Meta-GWAS Reveals Novel Genetic Variants
# Associated with Urinary Excretion of Uromodulin", doi:10.7488/ds/3012 (https://hdl.handle.net/10283/3870),
# CC BY 4.0:
#   UMODmetafiltered.txt.gz     (uUMOD, raw)                 https://datashare.ed.ac.uk/server/api/core/bitstreams/936badbd-804c-485f-8af7-11e2195c5e87/content
#   UMODcremetafiltered.txt.gz  (uUMOD/creatinine, uUCR)     https://datashare.ed.ac.uk/server/api/core/bitstreams/cb5b60e3-12c5-4e54-9a8c-bff00be08aaa/content
#   Uromodulin_Meta-analysis_ReadMe_file.txt                 https://datashare.ed.ac.uk/server/api/core/bitstreams/bfa66c34-6639-465d-b5ad-cbb524126736/content
# (GCST90103502 / GCST90103503 in the GWAS Catalog carry no summary statistics.)
#
# METAL output, GRCh37 (CHR, BP), Allele1 = effect allele, n = 29,315 European ancestry. The README calls
# HetISq/HetChiSq/HetPVal "Hardy-Weinberg"; they are METAL's heterogeneity statistics.
# GRCh37 -> GRCh38 uses the GRCh37 position carried in the plasma UMOD file (GCST90471009, column 9),
# then rsID, so only variants found in that harmonised file are kept.
#
# Usage (from this folder): Rscript 02_prep_joseph2022_uumod.R <dir holding the two .txt.gz files>
suppressPackageStartupMessages(library(data.table))
src <- normalizePath(commandArgs(TRUE)[1])
source("../config_local.R"); CODE_DIR <- getwd(); setwd(DIR_UMOD)

map <- fread("data_public/GCST90471009.region.tsv", header = FALSE)
map <- unique(map[, .(pos37 = as.integer(sub("^16_(\\d+)_.*", "\\1", V9)), pos38 = V2, rsid = V10)])
LO37 <- min(map$pos37, na.rm = TRUE); HI37 <- max(map$pos37, na.rm = TRUE)

for (x in list(c("UMODmetafiltered.txt.gz", "joseph2022_uumod"), c("UMODcremetafiltered.txt.gz", "joseph2022_uucr"))) {
  cmd <- sprintf("gzcat %s | awk 'NR==1 || ($16==16 && $17>=%d && $17<=%d)'", shQuote(file.path(src, x[1])), LO37 - 1000L, HI37 + 1000L)
  d <- fread(cmd = cmd)
  d[, `:=`(Allele1 = toupper(Allele1), Allele2 = toupper(Allele2))]
  d <- merge(d, map[!is.na(pos37), .(BP = pos37, pos38_bp = pos38)], by = "BP", all.x = TRUE)
  d <- merge(d, map[, .(ID = rsid, pos38_rs = pos38)][!duplicated(ID)], by = "ID", all.x = TRUE)
  d[, base_pair_location := fifelse(!is.na(pos38_bp), pos38_bp, pos38_rs)]
  out <- d[!is.na(base_pair_location), .(chromosome = 16L, base_pair_location, effect_allele = Allele1,
                                          other_allele = Allele2, beta = Effect, standard_error = StdErr,
                                          effect_allele_frequency = Freq1, p_value = P, rsid = ID, pos37 = BP,
                                          direction = Direction, het_i2 = HetISq)]
  setorder(out, base_pair_location)
  fwrite(out, sprintf("data_public/%s.region.tsv", x[2]), sep = "\t")
  cat(sprintf("%s: %d variants in GRCh37 window, %d mapped to GRCh38 -> data_public/%s.region.tsv\n",
              x[1], nrow(d), nrow(out), x[2]))
}
