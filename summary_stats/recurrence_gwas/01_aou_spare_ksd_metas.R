# =============================================================================
# 01_aou_spare_ksd_metas.R -- AoU-only meta-analyses from the per-ancestry GWAS exported from the workbench
# -----------------------------------------------------------------------------
# The pooled SPARE scan is the primary recurrence GWAS; IVW and MR-MEGA across the per-ancestry SPARE scans are
# sensitivity analyses. The AoU KSD (occurrence) MR-MEGA across six ancestries is built here too.
# Inputs (DIR_AOU_GWAS, from aou/ notebooks 03_spare_gwas and 04_ksd_gwas):
#   POOLED_SPARE/, POOLED_TOPUP_SPARE/, <ANC>_SPARE/  spare_*_autosomes.txt.gz (SPARE output, chr 1-22)
#   <ANC>/ksd_<anc>_autosomes.txt.gz                  plink2 --glm KSD vs no KSD, chr 1-22
#   DIR_AOU_RES/gwas_sample_sizes_aou.csv             stone formers per ancestry (SPARE N)
# Steps:
#   * effect allele of each SPARE scan: SPARE's MAF is compared with the ALT frequency of the same ancestry's KSD
#     GWAS (A1_FREQ, all participants of the ancestry) on chr22; RMSE rule, stop when inconclusive. Pooled / top-up:
#     stone-former-weighted mean of the ancestry ALT frequencies.
#   * pooled + top-up are bound (top-up = variants in any per-ancestry BED but not the pooled BED; any overlap keeps
#     the pooled row) -> spare_method_compare/spare_pooled_sumstats.txt.gz (effects on ALT).
#   * per-ancestry SPARE, minor allele count >= 20 per ancestry -> IVW (fixed, Q, I2, variants in >= 2 ancestries)
#     and MR-MEGA --qt --pc 1.
#   * KSD: 6 ancestries -> MR-MEGA --qt --pc 2, autosomes only, N = OBS_CT per variant.
#   * exports: SNP chromosome position ref alt p beta se eaf N (effects on ALT)
#     -> DIR_AOU_GWAS/{spare,ksd}_mrmega_sumstats.txt.gz; comparison tables in spare_method_compare/.
# MR-MEGA's test statistics do not use N; the N column does. Aggregate summary statistics only.
# Run from this folder: Rscript 01_aou_spare_ksd_metas.R   (CHR_ONLY=22 for a one-chromosome test into mrmega_local_test/)
# =============================================================================
source("config_local.R")
suppressMessages(library(data.table))
setDTthreads(4)
V      <- DIR_AOU_GWAS
REFCSV <- file.path(DIR_AOU_RES, "gwas_sample_sizes_aou.csv")
CHR_ONLY <- Sys.getenv("CHR_ONLY", "")
TEST   <- nzchar(CHR_ONLY)
WD     <- file.path(V, if (TEST) "mrmega_local_test" else "mrmega_local")
CMP    <- if (TEST) WD else file.path(V, "spare_method_compare")
dir.create(WD, showWarnings = FALSE); dir.create(CMP, showWarnings = FALSE)
SP_ANC <- c("afr", "amr", "eas", "eur"); KSD_ANC <- c("afr", "amr", "eas", "eur", "sas", "mid")
stopifnot(file.exists(MRMEGA))
log_ <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")

.rd <- function(f, ...) {                       # read a joined autosome file (optionally one chromosome)
  if (TEST) fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==1 || $1==\"%s\"'", f, CHR_ONLY), ...)
  else fread(f, ...)
}
lam <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
clump <- function(d, thr, win = 5e5) {
  s <- d[P < thr][order(P)]; keep <- logical(nrow(s))
  for (ch in unique(s$CHR)) {
    idx <- which(s$CHR == ch); taken <- numeric(0)
    for (j in idx) if (!length(taken) || all(abs(s$POS[j] - taken) > win)) { keep[j] <- TRUE; taken <- c(taken, s$POS[j]) }
  }
  s[keep]
}
split_id <- function(id) { p <- tstrsplit(id, ":", fixed = TRUE); list(ref = toupper(p[[3]]), alt = toupper(p[[4]])) }

# ---- sample sizes ---------------------------------------------------------------------------------
rc <- fread(REFCSV)[comparator == "recurrence" & ancestry != "meta"]
SP_N <- setNames(as.integer(rc$participants), tolower(rc$ancestry))
log_("SPARE N: %s", paste(names(SP_N), SP_N, collapse = ", "))

# ---- KSD per ancestry: ALT frequency on chr22 (effect-allele reference) and MR-MEGA input ------------
alt22 <- list()
ksd_inputs <- character(0)
for (a in KSD_ANC) {
  f <- file.path(V, toupper(a), sprintf("ksd_%s_autosomes.txt.gz", a))
  d <- .rd(f, select = c("#CHROM", "POS", "ID", "REF", "ALT", "A1", "A1_FREQ", "TEST", "OBS_CT", "BETA", "SE", "P", "ERRCODE"))
  setnames(d, "#CHROM", "CHR")
  d <- d[TEST == "ADD" & ERRCODE == "." & is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P) & P > 0]
  d[, ALT_FREQ := fifelse(A1 == ALT, A1_FREQ, 1 - A1_FREQ)]
  alt22[[a]] <- d[CHR == 22, .(SNP = ID, ALT_FREQ)]
  inp <- d[, .(MARKERNAME = ID, EA = A1, NEA = fifelse(A1 == ALT, REF, ALT), EAF = A1_FREQ, N = as.integer(OBS_CT),
               BETA, SE, CHROMOSOME = as.integer(CHR), POSITION = as.integer(POS), P)]
  inp <- inp[complete.cases(inp)]
  out <- file.path(WD, sprintf("ksd_%s.txt", a)); fwrite(inp, out, sep = "\t")
  ksd_inputs <- c(ksd_inputs, out)
  log_("KSD %s: %d variants -> %s", toupper(a), nrow(inp), basename(out)); rm(d, inp); invisible(gc())
}

# ---- SPARE: effect-allele check, harmonise --------------------------------------------------------
eff_check <- function(res, ref, label) {
  m <- merge(res[CHR == 22, .(SNP, MAF)], ref, by = "SNP")
  ra <- sqrt(mean((m$MAF - m$ALT_FREQ)^2)); rr <- sqrt(mean((m$MAF - (1 - m$ALT_FREQ))^2))
  ok <- nrow(m) >= 1000 && min(ra, rr) <= 0.05 && max(ra, rr) >= 2 * min(ra, rr)
  r <- data.table(scan = label, chr22_variants = nrow(m), rmse_vs_alt = round(ra, 4), rmse_vs_ref = round(rr, 4),
                  effect_allele = if (ra < rr) "ALT" else "REF", conclusive = ok)
  print(r); if (!ok) stop(label, ": effect-allele check inconclusive"); r
}
read_spare <- function(f) {
  d <- .rd(f, select = c("Chr", "SNP", "BP", "MAF", "pSPA", "log_HR_approx", "log_HR_approx_SE"))
  d[, CHR := as.integer(gsub("chr", "", Chr))][, Chr := NULL]
  d[is.finite(pSPA) & pSPA > 0 & pSPA <= 1 & is.finite(log_HR_approx) & is.finite(log_HR_approx_SE) &
      log_HR_approx_SE > 0 & !is.na(MAF)]
}
to_alt <- function(d, eff_alt, N) {             # export layout, effects on ALT
  al <- split_id(d$SNP); sg <- if (eff_alt) 1 else -1
  data.table(SNP = d$SNP, CHR = d$CHR, POS = as.integer(d$BP), ref = al$ref, alt = al$alt, P = d$pSPA,
             beta = sg * d$log_HR_approx, se = d$log_HR_approx_SE, eaf = if (eff_alt) d$MAF else 1 - d$MAF, N = N)
}
checks <- list(); long <- list(); sp_inputs <- character(0)
for (a in SP_ANC) {
  d <- read_spare(file.path(V, sprintf("%s_SPARE", toupper(a)), sprintf("spare_%s_autosomes.txt.gz", a)))
  ck <- eff_check(d, alt22[[a]], toupper(a)); checks[[a]] <- ck
  x <- to_alt(d, ck$effect_allele == "ALT", SP_N[[a]]); x[, anc := a]
  # Minor allele count >= 20 among this ancestry's stone formers: SPARE's log_HR_approx (and so any Wald p
  # from it) is unstable for rare alleles in small scans.
  n0 <- nrow(x); x <- x[2 * N * pmin(eaf, 1 - eaf) >= 20]
  log_("SPARE %s: %d of %d variants with minor allele count >= 20 (MAF >= %.3f)", toupper(a), nrow(x), n0, 10 / SP_N[[a]])
  long[[a]] <- x
  inp <- x[, .(MARKERNAME = SNP, EA = alt, NEA = ref, EAF = eaf, N, BETA = beta, SE = se, CHROMOSOME = CHR, POSITION = POS, P)]
  out <- file.path(WD, sprintf("spare_%s.txt", a)); fwrite(inp[complete.cases(inp)], out, sep = "\t")
  sp_inputs <- c(sp_inputs, out); log_("SPARE %s: %d variants -> %s", toupper(a), nrow(inp), basename(out))
  rm(d, inp); invisible(gc())
}
# pooled reference frequency: stone-former-weighted mean of the ancestry ALT frequencies
w <- SP_N[c("afr", "amr", "eas", "eur", "sas", "mid")]
pr <- Reduce(function(x, y) merge(x, y, by = "SNP", all = TRUE),
             lapply(names(alt22), function(a) setnames(copy(alt22[[a]]), "ALT_FREQ", a)))
# weighted over the ancestries that carry the variant (top-up variants are often absent from one or more)
pr[, ALT_FREQ := rowSums(sweep(as.matrix(.SD), 2, w[names(.SD)], `*`), na.rm = TRUE) /
                 rowSums(sweep(!is.na(as.matrix(.SD)), 2, w[names(.SD)], `*`)), .SDcols = names(alt22)]
pr <- pr[, .(SNP, ALT_FREQ)]
po <- read_spare(file.path(V, "POOLED_SPARE", "spare_pooled_autosomes.txt.gz"))
tu <- read_spare(file.path(V, "POOLED_TOPUP_SPARE", "spare_pooled_topup_autosomes.txt.gz"))
checks$pooled <- eff_check(po, pr, "POOLED"); checks$topup <- eff_check(tu, pr, "POOLED_TOPUP")
N_POOLED <- sum(SP_N)
ov <- sum(tu$SNP %in% po$SNP)
pooled <- rbind(to_alt(po, checks$pooled$effect_allele == "ALT", N_POOLED),
                to_alt(tu[!SNP %in% po$SNP], checks$topup$effect_allele == "ALT", N_POOLED))
setorder(pooled, CHR, POS)
log_("pooled: %d + top-up %d (overlap %d, pooled row kept) = %d variants", nrow(po), nrow(tu) - ov, ov, nrow(pooled))
rm(po, tu); invisible(gc())
fwrite(rbindlist(checks), file.path(CMP, "spare_effect_allele_check_local.csv"))

# ---- IVW across the per-ancestry SPARE scans --------------------------------------------------------
L <- rbindlist(long); rm(long); invisible(gc())
ivw <- L[, {
  wt <- 1 / se^2; B <- sum(wt * beta) / sum(wt); Q <- sum(wt * (beta - B)^2); k <- .N
  .(CHR = CHR[1], POS = POS[1], ref = ref[1], alt = alt[1], beta = B, se = sqrt(1 / sum(wt)),
    eaf = sum(eaf * N) / sum(N), N = sum(N), K = k, Q = Q, I2 = if (k > 1) pmax(0, (Q - (k - 1)) / Q) else NA_real_)
}, by = SNP][K >= 2][, P := 2 * pnorm(-abs(beta / se))]   # K >= 2, as the occurrence IVW
setorder(ivw, CHR, POS)

# ---- MR-MEGA ------------------------------------------------------------------------------------------
run_mrmega <- function(inputs, stem, pc) {
  # MR-MEGA cannot read paths containing spaces: run inside WD with bare file names
  lst <- paste0(stem, "_input_list.in"); writeLines(basename(inputs), file.path(WD, lst))
  log_("MR-MEGA %s: %d cohorts, --pc %d", stem, length(inputs), pc)
  owd <- setwd(WD); on.exit(setwd(owd), add = TRUE)
  st <- system2(MRMEGA, c("-i", lst, "--qt", "--pc", pc, "-o", stem),
                stdout = paste0(stem, ".stdout"), stderr = paste0(stem, ".stdout"))
  setwd(owd)
  lg <- file.path(WD, paste0(stem, ".log"))
  if (file.exists(lg) && any(grepl("Unvalid", readLines(lg, n = 5000)))) stop(stem, ": MR-MEGA rejected markers (column shift?)")
  res <- file.path(WD, paste0(stem, ".result")); stopifnot(file.exists(res)); res
}
export_mrmega <- function(res) {               # export layout, effects on ALT
  m <- fread(res)
  parts <- tstrsplit(m$MarkerName, ":", fixed = TRUE); id_ref <- toupper(parts[[3]]); id_alt <- toupper(parts[[4]])
  flip <- toupper(m$EA) == id_ref
  bad <- sum(toupper(m$EA) != id_ref & toupper(m$EA) != id_alt)
  log_("  %s: %d flipped to ALT, %d EA matching neither (should be 0)", basename(res), sum(flip), bad)
  out <- data.table(SNP = m$MarkerName, chromosome = as.integer(gsub("chr", "", parts[[1]])), position = as.integer(parts[[2]]),
                    # p recomputed from MR-MEGA's chi-square because this MR-MEGA build can return NaN in P-value_association
                    ref = id_ref, alt = id_alt, p = pchisq(as.numeric(m$chisq_association), as.numeric(m$ndf_association), lower.tail = FALSE),
                    beta = fifelse(flip, -m$beta_0, m$beta_0), se = m$se_0, eaf = fifelse(flip, 1 - m$EAF, m$EAF),
                    N = as.integer(m$Nsample))
  out[chromosome %in% 1:22 & position > 0 & is.finite(p) & p > 0 & p <= 1][order(chromosome, position)]
}
sp_res  <- run_mrmega(sp_inputs, "spare_mrmega", max(1L, min(3L, length(sp_inputs) - 3L)))
ksd_res <- run_mrmega(ksd_inputs, "ksd_mrmega", 2L)
sp_mm  <- export_mrmega(sp_res); ksd_mm <- export_mrmega(ksd_res)
mmP <- fread(sp_res, select = c("MarkerName", "Chromosome", "Position", "chisq_association", "ndf_association",
                                "chisq_ancestry_het", "ndf_ancestry_het"))
mm <- mmP[, .(SNP = MarkerName, CHR = as.integer(Chromosome), POS = Position,
              P = pchisq(chisq_association, ndf_association, lower.tail = FALSE),
              P_anc_het = pchisq(chisq_ancestry_het, ndf_ancestry_het, lower.tail = FALSE))][is.finite(P)]

# ---- comparison, loci, UMOD look-up -----------------------------------------------------------------
sets <- list(pooled = pooled, ivw = ivw, mrmega = mm)
cmp <- rbindlist(lapply(names(sets), function(n) { d <- sets[[n]]; data.table(
  method = n, role = c(pooled = "primary", ivw = "sensitivity", mrmega = "sensitivity (heterogeneity)")[[n]],
  variants_tested = nrow(d), lambda_gc = round(lam(d$P), 3),
  gw_variants = sum(d$P < 5e-8), gw_loci = nrow(clump(d, 5e-8)),
  p1e6_variants = sum(d$P < 1e-6), p1e6_loci = nrow(clump(d, 1e-6))) }))
print(cmp); fwrite(cmp, file.path(CMP, "spare_method_comparison_aou.csv"))
for (n in names(sets)) {
  Lc <- clump(sets[[n]], 1e-6)[, intersect(c("SNP", "CHR", "POS", "ref", "alt", "beta", "se", "P", "K", "I2", "P_anc_het"), names(sets[[n]])), with = FALSE]
  for (o in setdiff(names(sets), n)) {
    cols <- intersect(c("beta", "P"), names(sets[[o]]))
    x <- sets[[o]][SNP %in% Lc$SNP, c("SNP", cols), with = FALSE]; setnames(x, cols, paste0(cols, "_", o))
    Lc <- merge(Lc, x, by = "SNP", all.x = TRUE, sort = FALSE)
  }
  if ("beta_pooled" %in% names(Lc) && "beta" %in% names(Lc)) Lc[, same_direction_as_pooled := sign(beta) == sign(beta_pooled)]
  if ("beta_ivw" %in% names(Lc) && n == "pooled") Lc[, same_direction_as_ivw := sign(beta) == sign(beta_ivw)]
  fwrite(Lc[order(P)], file.path(CMP, sprintf("spare_loci_%s_aou.csv", n)))
  log_("%s: %d leads at p < 1e-6", n, nrow(Lc))
}
UMOD <- "chr16:20381010:G:A"
hr <- function(b, s) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s))
um <- list()
if (UMOD %in% pooled$SNP) { x <- pooled[SNP == UMOD]; um$pooled <- data.table(method = "pooled (primary)", HR_95CI = hr(x$beta, x$se), P = x$P) }
if (UMOD %in% ivw$SNP) {
  x <- ivw[SNP == UMOD]; um$ivw <- data.table(method = sprintf("IVW, %d ancestries (fixed)", x$K), HR_95CI = hr(x$beta, x$se), P = x$P, Q = x$Q, I2 = x$I2)
  y <- L[SNP == UMOD]; wt <- 1 / y$se^2; k <- nrow(y)
  tau2 <- max(0, (x$Q - (k - 1)) / (sum(wt) - sum(wt^2) / sum(wt)))
  wr <- 1 / (y$se^2 + tau2); br <- sum(wr * y$beta) / sum(wr); sr <- sqrt(1 / sum(wr))
  um$ivw_re <- data.table(method = "IVW, random effects (DL)", HR_95CI = hr(br, sr), P = 2 * pnorm(-abs(br / sr)), tau2 = tau2)
  um$per_anc <- y[, .(method = paste0("  ", toupper(anc), " alone"), HR_95CI = hr(beta, se), P = 2 * pnorm(-abs(beta / se)))]
}
if (UMOD %in% mm$SNP) um$mrmega <- data.table(method = "MR-MEGA", HR_95CI = NA_character_, P = mm[SNP == UMOD]$P, P_anc_het = mm[SNP == UMOD]$P_anc_het)
UL <- rbindlist(um, fill = TRUE); print(UL); fwrite(UL, file.path(CMP, "spare_umod_lookup_aou.csv"))

# ---- exports ------------------------------------------------------------------------------------------
wr_gz <- function(d, f) { fwrite(d, sub("\\.gz$", "", f), sep = "\t"); system2("gzip", c("-f", shQuote(sub("\\.gz$", "", f)))) }
pooled_out <- pooled[, .(SNP, chromosome = CHR, position = POS, ref, alt, p = P, beta, se, eaf, N)]
ivw_out <- ivw[, .(SNP, chromosome = CHR, position = POS, ref, alt, p = P, beta, se, eaf, N, K, Q, I2)]
wr_gz(pooled_out, file.path(CMP, "spare_pooled_sumstats.txt.gz"))
wr_gz(ivw_out, file.path(CMP, "spare_ivw_sumstats.txt.gz"))
if (TEST) {
  wr_gz(sp_mm, file.path(WD, "spare_mrmega_sumstats.txt.gz")); wr_gz(ksd_mm, file.path(WD, "ksd_mrmega_sumstats.txt.gz"))
} else {
  wr_gz(sp_mm, file.path(V, "spare_mrmega_sumstats.txt.gz")); wr_gz(ksd_mm, file.path(V, "ksd_mrmega_sumstats.txt.gz"))
}
log_("done. pooled %d | IVW %d | SPARE MR-MEGA %d | KSD MR-MEGA %d variants", nrow(pooled_out), nrow(ivw_out), nrow(sp_mm), nrow(ksd_mm))
