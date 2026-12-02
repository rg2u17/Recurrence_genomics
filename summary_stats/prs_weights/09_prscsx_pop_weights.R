# =============================================================================
# 09_prscsx_pop_weights.R -- PRS-CSx population-specific posterior effects -> AoU weight files
# -----------------------------------------------------------------------------
# Next to each --meta posterior, PRS-CSx writes one posterior per discovery population (phi auto, 1000 Genomes
# LD per population). Each is written as CHR POS(GRCh38) A1 A0 BETA, as 08_prscsx_newma_weights.R does for
# the META file; aou/notebooks/09_prs_case_control combines them with weights learned in its training set.
#   Updated MA (AoU left out, LDSC): EUR, EAS (BBJ + CKB), AFR (MVP AFR), AMR (MVP Hispanic)
#   Cao et al. 2025 replication:     EUR (FinnGen R8), EAS (BBJ + CKB)
# Output (DIR_PRS): upload_aou_ldsc/prscsx_pop/prscsx_{newma_xaou_ldsc,cao_ckb}_<pop>.txt + MANIFEST.tsv
#         (-> data/prs_external/prscsx_pop/ on the workbench)
# Run from this folder: Rscript 09_prscsx_pop_weights.R
# =============================================================================
source("config_local.R"); setwd(DIR_PRS)
suppressMessages(library(data.table))
rs <- fread(file.path(DIR_META, "harmonised", "rsid_map.txt.gz"))[
  , c("chr", "pos38") := {x <- tstrsplit(MARKERNAME, ":", fixed = TRUE); list(as.integer(x[[1]]), as.integer(x[[2]]))}]
rs <- rs[!(duplicated(rsid) | duplicated(rsid, fromLast = TRUE))]
RUNS <- list(
  list(dir = "prscsx_ldsc/aou/out", stem = "newma_xaou", tag = "newma_xaou_ldsc", pops = c("EUR", "EAS", "AFR", "AMR")),
  list(dir = "prscsx/cao_ckb/out", stem = "cao_ckb", tag = "cao_ckb", pops = c("EUR", "EAS")))
out_dir <- "upload_aou_ldsc/prscsx_pop"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
info <- list()
for (r in RUNS) for (p in r$pops) {
  fs <- list.files(r$dir, pattern = sprintf("^%s_%s_pst_eff_.*_chr[0-9]+\\.txt$", r$stem, p), full.names = TRUE)
  if (length(fs) != 22) stop(r$tag, " ", p, ": ", length(fs), " of 22 chromosomes")
  w <- rbindlist(lapply(fs, fread, header = FALSE, col.names = c("CHR", "rsid", "BP37", "A1", "A2", "BETA")))
  n0 <- nrow(w)
  w <- merge(w, rs[, .(rsid, chr, pos38)], by = "rsid")[CHR == chr]
  f <- sprintf("prscsx_%s_%s.txt", r$tag, tolower(p))
  fwrite(w[order(CHR, pos38), .(CHR, POS = pos38, A1, A0 = A2, BETA)], file.path(out_dir, f), sep = "\t")
  info[[f]] <- data.table(file = f, source = r$tag, population = p, weights_in = n0, weights_grch38 = nrow(w),
                          md5 = tools::md5sum(file.path(out_dir, f))[[1]], bytes = file.size(file.path(out_dir, f)))
}
info <- rbindlist(info); print(info)
fwrite(info, file.path(out_dir, "MANIFEST.tsv"), sep = "\t")
