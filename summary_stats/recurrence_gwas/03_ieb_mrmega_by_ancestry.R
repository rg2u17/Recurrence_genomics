# =============================================================================
# 03_ieb_mrmega_by_ancestry.R -- Dudbridge-corrected per-ancestry SPARE scans, combined by MR-MEGA
# -----------------------------------------------------------------------------
# Compares the Dudbridge-corrected pooled SPARE scan (02_index_event_bias.R) with an MR-MEGA of per-ancestry SPARE
# scans that are each corrected the same way. MR-MEGA itself cannot be corrected (multi-df test, no single per-allele
# effect), so each ancestry is corrected first and MR-MEGA is run on the corrected inputs.
#   Recurrence:  the four per-ancestry SPARE MR-MEGA inputs from step 01 (DIR_AOU_GWAS/mrmega_local/spare_<anc>.txt;
#                effects on ALT; minor allele count >= 20), SE SPA-calibrated as in 03 (se = |beta| / z_SPA).
#   Occurrence:  the primary 13-cohort IVW + LDSC meta (as 03).
#   Slope:       per ancestry, Dudbridge Hedges-Olkin (indexevent) on variants with MAF >= 1% in that ancestry,
#                clumped on that ancestry's 1000 Genomes super-population (r2 < 0.01, 1 Mb, occurrence chi-square first).
#   Correction:  beta_adj = beta - b * beta_occ, se_adj from Dudbridge eq. 4 (as 03); variants in both scans only.
#   MR-MEGA:     --qt --pc 1 on the four corrected scans (as the uncorrected SPARE MR-MEGA); p from the chi-square.
# Outputs (DIR_RECUR/by_ancestry/): slopes_by_ancestry.csv, spare_<anc>_ieb.txt (MR-MEGA inputs),
#   spare_mrmega_ieb_dudbridge.txt.gz (CHR, BP, ref, alt, p, beta_0, se_0, N). Aggregate results only.
# Run from this folder: Rscript 03_ieb_mrmega_by_ancestry.R
# =============================================================================
source("config_local.R"); setwd(DIR_RECUR)
suppressMessages({ library(data.table); library(bigsnpr); library(indexevent) })
setDTthreads(8)
V   <- file.path(DIR_AOU_GWAS, "mrmega_local")
OUT <- "by_ancestry"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
REF <- REF_1KG
ANC <- c("afr", "amr", "eas", "eur")
log_ <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")
key <- function(chr, pos, a, b) paste(chr, pos, pmin(a, b), pmax(a, b), sep = ":")

oc <- fread(cmd = sprintf("gzcat '%s'", OCC_PRIMARY), select = c("MARKERNAME", "rsid", "A1", "A2", "BETA", "SE", "P"))
setnames(oc, c("BETA", "SE", "P"), c("b_occ", "se_occ", "p_occ")); setkey(oc, MARKERNAME)
log_("occurrence meta: %s variants", format(nrow(oc), big.mark = ","))
g <- snp_attach(REF); mp <- as.data.table(g$map)[, j := .I]
fam <- fread(sub("\\.rds$", ".fam2", REF)); stopifnot(identical(fam$sample.ID, g$fam$sample.ID))

slopes <- list(); inputs <- character(0)
for (a in ANC) {
  x <- fread(file.path(V, sprintf("spare_%s.txt", a)))
  x[, MK := key(CHROMOSOME, POSITION, EA, NEA)]
  x <- x[!(duplicated(MK) | duplicated(MK, fromLast = TRUE))]
  d <- oc[x, on = .(MARKERNAME = MK), nomatch = 0]
  d[, sg := fifelse(EA == A1, 1, -1)][, b_rec := sg * BETA]
  z <- qnorm(d$P / 2, lower.tail = FALSE)
  d[, se_rec := fifelse(is.finite(z) & z > 0 & BETA != 0, abs(BETA) / z, SE)]          # SPA-calibrated, as 03
  log_("%s: %s variants, %s in the occurrence meta", toupper(a), format(nrow(x), big.mark = ","), format(nrow(d), big.mark = ","))
  # slope: MAF >= 1% here, clumped on this ancestry's 1000G samples
  m <- merge(d[pmin(EAF, 1 - EAF) >= 0.01 & grepl("^rs", rsid), .(MARKERNAME, rsid, A1, A2, chi2 = (b_occ / se_occ)^2)],
             mp[, .(rsid = marker.ID, r1 = allele1, r2 = allele2, j)], by = "rsid")
  m <- m[(A1 == r1 & A2 == r2) | (A1 == r2 & A2 == r1)][!duplicated(j)]
  S <- numeric(nrow(mp)); S[m$j] <- m$chi2
  rows <- which(fam[["Super Population"]] == toupper(a))
  keep <- snp_clumping(g$genotypes, infos.chr = mp$chromosome, ind.row = rows, S = S, thr.r2 = 0.01, size = 1000,
                       exclude = setdiff(seq_len(nrow(mp)), m$j), infos.pos = mp$physical.pos, ncores = 8)
  cl <- d[MARKERNAME %in% m$MARKERNAME[match(keep, m$j)]]
  ho <- indexevent(cl$b_occ, cl$se_occ, cl$b_rec, cl$se_rec, method = "Hedges-Olkin", seed = 2018)
  slopes[[a]] <- data.table(ancestry = toupper(a), stone_formers = x$N[1], variants = nrow(x), in_both = nrow(d),
                            clumped = nrow(cl), ref_samples = length(rows), b = ho$b, se = ho$b.se, b_raw = ho$b.raw)
  print(slopes[[a]])
  b <- ho$b; bse <- ho$b.se
  d[, b_adj := b_rec - b * b_occ][, se_adj := sqrt(se_rec^2 + b^2 * se_occ^2 + bse^2 * b_occ^2 + bse^2 * se_occ^2)]
  # back to the input's effect allele (ALT) for MR-MEGA
  inp <- d[is.finite(b_adj) & is.finite(se_adj) & se_adj > 0,
           .(MARKERNAME = i.MARKERNAME, EA, NEA, EAF, N, BETA = sg * b_adj, SE = se_adj, CHROMOSOME, POSITION,
             P = 2 * pnorm(-abs(b_adj / se_adj)))]
  f <- file.path(OUT, sprintf("spare_%s_ieb.txt", a)); fwrite(inp, f, sep = "\t"); inputs <- c(inputs, f)
  log_("%s: slope %.3f (SE %.3f) on %d clumped variants -> %s", toupper(a), b, bse, nrow(cl), basename(f))
  rm(x, d, m, cl, inp); invisible(gc())
}
sl <- rbindlist(slopes)[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
fwrite(sl, file.path(OUT, "slopes_by_ancestry.csv")); print(sl)

# MR-MEGA cannot read paths containing spaces: run inside OUT with bare file names
writeLines(basename(inputs), file.path(OUT, "input_list.in"))
owd <- setwd(OUT)
st <- system2(MRMEGA, c("-i", "input_list.in", "--qt", "--pc", "1", "-o", "spare_mrmega_ieb"),
              stdout = "spare_mrmega_ieb.stdout", stderr = "spare_mrmega_ieb.stdout")
setwd(owd); stopifnot(file.exists(file.path(OUT, "spare_mrmega_ieb.result")))
r <- fread(file.path(OUT, "spare_mrmega_ieb.result"))
pt <- tstrsplit(r$MarkerName, ":", fixed = TRUE)
res <- data.table(SNP = r$MarkerName, CHR = as.integer(sub("chr", "", pt[[1]])), BP = as.integer(pt[[2]]), ref = pt[[3]], alt = pt[[4]],
                  p = pchisq(as.numeric(r$chisq_association), as.numeric(r$ndf_association), lower.tail = FALSE),
                  beta_0 = r$beta_0, se_0 = r$se_0, N = r$Nsample)[CHR %in% 1:22 & is.finite(p) & p > 0][order(CHR, BP)]
fwrite(res, file.path(OUT, "spare_mrmega_ieb_dudbridge.txt.gz"), sep = "\t")
log_("MR-MEGA (corrected inputs): %s variants | p < 1e-5: %d | p < 5e-8: %d", format(nrow(res), big.mark = ","),
     sum(res$p < 1e-5), sum(res$p < 5e-8))
cat("done ->", OUT, "\n")
