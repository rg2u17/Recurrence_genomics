# =============================================================================
# 05_prscsx_grid_weights.R -- PRS-CSx posterior effects (04_run_prscsx_grid.sh) -> AoU weight files
# -----------------------------------------------------------------------------
# PRS-CSx writes, per chromosome, CHR rsID BP(GRCh37) A1 A2 BETA. The AoU scoring notebook
# (aou/notebooks/09_prs_case_control) reads CHR POS A1 A0 BETA on GRCh38 and writes each variant under
# both allele orders itself, so only the position changes: taken from the harmonised GRCh38 marker of
# that rsID (DIR_META/harmonised/rsid_map.txt.gz).
# Output (DIR_PRS): upload_aou/prscsx_ukb_eur.txt, upload_aou/prscsx_cao_ckb_meta.txt (-> data/prs_external/)
#         upload_aou/MANIFEST.tsv (bytes and md5 of every file to upload, for checking)
# Run from this folder: Rscript 05_prscsx_grid_weights.R
# =============================================================================
source("config_local.R"); setwd(DIR_PRS)
suppressMessages(library(data.table))
rs <- fread(file.path(DIR_META, "harmonised", "rsid_map.txt.gz"))[
  , c("chr", "pos38") := {x <- tstrsplit(MARKERNAME, ":", fixed = TRUE); list(as.integer(x[[1]]), as.integer(x[[2]]))}]
rs <- rs[!(duplicated(rsid) | duplicated(rsid, fromLast = TRUE))]
RUNS <- list(ukb_eur = list(dir = "prscsx/ukb_eur/out", pat = "_EUR_pst_eff_.*_chr[0-9]+\\.txt$", out = "prscsx_ukb_eur.txt"),
             # EAS = BBJ + CKB
             cao_ckb = list(dir = "prscsx/cao_ckb/out", pat = "_META_pst_eff_.*_chr[0-9]+\\.txt$", out = "prscsx_cao_ckb_meta.txt"))
for (k in names(RUNS)) {
  r <- RUNS[[k]]; fs <- list.files(r$dir, pattern = r$pat, full.names = TRUE)
  if (length(fs) != 22) { cat(sprintf("%s: %d of 22 chromosomes -- not written\n", k, length(fs))); next }
  w <- rbindlist(lapply(fs, fread, header = FALSE, col.names = c("CHR", "rsid", "BP37", "A1", "A2", "BETA")))
  n0 <- nrow(w)
  w <- merge(w, rs[, .(rsid, chr, pos38)], by = "rsid")[CHR == chr]
  fwrite(w[order(CHR, pos38), .(CHR, POS = pos38, A1, A0 = A2, BETA)], file.path("upload_aou", r$out), sep = "\t")
  cat(sprintf("%s: %s of %s PRS-CSx weights with a GRCh38 position -> upload_aou/%s\n",
              k, format(nrow(w), big.mark = ","), format(n0, big.mark = ","), r$out))
}
f <- list.files("upload_aou", full.names = TRUE); f <- f[!grepl("MANIFEST", f)]
md5 <- vapply(f, function(x) system(sprintf("openssl dgst -md5 -binary '%s' | base64", x), intern = TRUE), "")
fwrite(data.table(file = basename(f), bytes = file.size(f), md5_base64 = md5), "upload_aou/MANIFEST.tsv", sep = "\t")
print(fread("upload_aou/MANIFEST.tsv"))
