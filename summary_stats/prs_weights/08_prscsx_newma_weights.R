# =============================================================================
# 08_prscsx_newma_weights.R -- new-MA PRS-CSx (--meta) posterior effects -> target weight file
# -----------------------------------------------------------------------------
# PRS-CSx writes, per chromosome, CHR rsID BP(GRCh37, from the reference bim) A1 A2 BETA for the
# IVW-combined (META) posterior. The scoring code wants CHR POS A1 A0 BETA on GRCh38, so the GRCh38
# position is taken from the harmonised marker (chr:pos38:A:B) of that rsID.
# Output (DIR_PRS): upload_<target>_ldsc/prscsx_newma_x<target>_ldsc_meta.txt
#         (AoU: -> data/prs_external/ on the workbench; UKB: uploaded with 10_upload_newma_ukb.R)
# Run from this folder: TARGET=aou Rscript 08_prscsx_newma_weights.R (then TARGET=ukb)
# =============================================================================
source("config_local.R"); setwd(DIR_PRS)
suppressMessages(library(data.table))
tg <- Sys.getenv("TARGET", "aou")
PX <- "prscsx_ldsc"; TAG <- sub("^prscsx", "", PX)   # "_ldsc"
fs <- list.files(file.path(PX, tg, "out"), pattern = "_META_pst_eff_.*_chr[0-9]+\\.txt$", full.names = TRUE)
if (length(fs) != 22) stop(length(fs), " of 22 chromosomes finished -- wait for 07_run_prscsx_newma.sh")
w <- rbindlist(lapply(fs, fread, header = FALSE, col.names = c("CHR", "rsid", "BP37", "A1", "A2", "BETA")))
rs <- fread(file.path(DIR_META, "harmonised", "rsid_map.txt.gz"))[, c("chr", "pos38") := {x <- tstrsplit(MARKERNAME, ":", fixed = TRUE); list(as.integer(x[[1]]), as.integer(x[[2]]))}]
rs <- rs[!(duplicated(rsid) | duplicated(rsid, fromLast = TRUE))]
w <- merge(w, rs[, .(rsid, chr, pos38)], by = "rsid")[CHR == chr]
out <- file.path(sprintf("upload_%s%s", tg, TAG), sprintf("prscsx_newma_x%s%s_meta.txt", tg, TAG))
dir.create(dirname(out), showWarnings = FALSE)
fwrite(w[order(CHR, pos38), .(CHR, POS = pos38, A1, A0 = A2, BETA)], out, sep = "\t")
cat(sprintf("%s: %s PRS-CSx weights with a GRCh38 position -> %s\n", toupper(tg), format(nrow(w), big.mark = ","), out))
