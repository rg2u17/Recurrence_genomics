# =============================================================================
# 02_index_event_bias.R -- index event (collider) bias correction of the pooled SPARE recurrence GWAS
# -----------------------------------------------------------------------------
# The recurrence GWAS is run in stone formers only, so selecting on the index event (a first stone) induces
# associations between causes of occurrence and recurrence (Dudbridge et al., Nat Commun 2019;10:1561; Mahmoud et al.,
# Nat Commun 2022;13:619). Each recurrence effect is corrected as
#   beta_adj = beta_rec - b * beta_occ
#   se_adj   = sqrt(se_rec^2 + b^2 se_occ^2 + bse^2 beta_occ^2 + bse^2 se_occ^2)       (Dudbridge 2019, eq. 4)
# where b is the slope of recurrence on occurrence effects among variants with no direct effect on recurrence.
#   Recurrence:  pooled AoU SPARE scan (all six ancestries; step 01), log HR for ALT. Its p is SPA. The SE is
#                SPA-calibrated: se = |beta| / z_SPA, z_SPA = qnorm(p_SPA / 2, lower = FALSE), so a variant with no
#                occurrence effect keeps its SPA p after correction. SPARE's Wald SE is kept as se_rec_wald;
#                IEB_SE=wald uses the Wald SE instead.
#   Occurrence:  the primary 13-cohort IVW + LDSC meta (DIR_META/primary/new_meta_ivw_ldsc.txt.gz), log OR for A1.
#   Slope:       estimated on LD-clumped variants (1000 Genomes phase 3, all samples, matching the multi-ancestry
#                pooled scan; r2 < 0.01 within 1 Mb, occurrence chi-square first), MAF >= 1% in the pooled scan and
#                present in both GWAS.
#   Slope-Hunter (SlopeHunter 1.1.0): model-based clustering of variants with occurrence p < 1e-3; b from the
#                cluster of incidence-only variants; SE from 100 bootstrap samples.
#   Dudbridge (indexevent 0.2.0): all clumped variants, Hedges-Olkin correction for regression dilution, and CWLS
#                (Cai et al. 2022). The Hedges-Olkin-corrected scan is used for genome-wide discovery.
# Outputs (DIR_RECUR): slopes.csv, spare_pooled_ieb_<method>.txt.gz (genome-wide adjusted, Slope-Hunter and
# Dudbridge), top_adjusted.csv, summary.csv, slopehunter_clusters.png. Aggregate summary statistics only.
# Run from this folder: Rscript 02_index_event_bias.R   (~15 GB at the merge; IEB_CHR=16,22 for a test run)
# =============================================================================
source("config_local.R"); setwd(DIR_RECUR)
suppressMessages({ library(data.table); library(bigsnpr); library(SlopeHunter); library(indexevent); library(ggplot2) })
setDTthreads(8)
OUT <- Sys.getenv("IEB_OUT", "."); dir.create(OUT, showWarnings = FALSE)   # test runs write elsewhere
SPARE <- SPARE_POOLED
OCC   <- Sys.getenv("IEB_OCC", OCC_PRIMARY)
REF   <- REF_1KG
CHR_ONLY <- as.integer(strsplit(Sys.getenv("IEB_CHR", ""), ",")[[1]])   # test runs: IEB_CHR=16,22
key <- function(chr, pos, a, b) paste(chr, pos, pmin(a, b), pmax(a, b), sep = ":")

# ---- 1. merge the two GWAS, recurrence effect aligned to the occurrence A1 ----
oc <- fread(cmd = sprintf("gzcat '%s'", OCC), select = c("MARKERNAME", "rsid", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "K"))
if (length(CHR_ONLY)) oc <- oc[CHR %in% CHR_ONLY]
sp <- fread(cmd = sprintf("gzcat '%s'", SPARE), select = c("chromosome", "position", "ref", "alt", "p", "beta", "se", "eaf", "N"))
if (length(CHR_ONLY)) sp <- sp[chromosome %in% CHR_ONLY]
sp <- sp[is.finite(beta) & is.finite(se) & se > 0 & pmin(eaf, 1 - eaf) >= 0.01]
sp[, MARKERNAME := key(chromosome, position, ref, alt)]
sp <- sp[!(duplicated(MARKERNAME) | duplicated(MARKERNAME, fromLast = TRUE))]
n_sp <- nrow(sp)
d <- merge(oc, sp[, .(MARKERNAME, alt, p_rec = p, b_rec = beta, se_rec = se, eaf, N)], by = "MARKERNAME")
rm(oc, sp); invisible(gc())
d[, b_rec := fifelse(alt == A1, b_rec, -b_rec)][, alt := NULL]
setnames(d, c("BETA", "SE", "P"), c("b_occ", "se_occ", "p_occ"))
d[, se_rec_wald := se_rec]
if (Sys.getenv("IEB_SE", "spa") == "spa") {
  d[, z_spa := qnorm(p_rec / 2, lower.tail = FALSE)]
  d[is.finite(z_spa) & z_spa > 0 & b_rec != 0, se_rec := abs(b_rec) / z_spa][, z_spa := NULL]
  cat(sprintf("SPA-calibrated SE: median ratio to the Wald SE %.3f (MAF 1-5%%: %.3f)\n",
              median(d$se_rec / d$se_rec_wald), median(d[pmin(eaf, 1 - eaf) < 0.05, se_rec / se_rec_wald])))
}
cat(sprintf("pooled SPARE variants (MAF >= 1%%): %s | in the occurrence meta too: %s\n",
            format(n_sp, big.mark = ","), format(nrow(d), big.mark = ",")))

# ---- 2. LD clumping on 1000 Genomes (GRCh37; matched by rsID and alleles) ----
if (!file.exists(REF)) stop("1000G reference missing: bigsnpr::download_1000G('", dirname(REF), "')")
g <- snp_attach(REF); mp <- as.data.table(g$map)
m <- merge(d[grepl("^rs", rsid), .(MARKERNAME, rsid, A1, A2, chi2 = (b_occ / se_occ)^2)],
           mp[, .(rsid = marker.ID, chr37 = chromosome, pos37 = physical.pos, r1 = allele1, r2 = allele2, j = .I)], by = "rsid")
m <- m[(A1 == r1 & A2 == r2) | (A1 == r2 & A2 == r1)][!duplicated(j)][order(chr37, pos37)]
S_all <- numeric(nrow(mp)); S_all[m$j] <- m$chi2                  # clump only the matched variants
keep <- snp_clumping(g$genotypes, infos.chr = mp$chromosome, S = S_all, thr.r2 = 0.01, size = 1000,
                     exclude = setdiff(seq_len(nrow(mp)), m$j), infos.pos = mp$physical.pos, ncores = 8)
clumped <- d[MARKERNAME %in% m$MARKERNAME[match(keep, m$j)]]
cat(sprintf("in 1000G: %s | after clumping (r2 < 0.01, 1 Mb): %s | of these occurrence p < 1e-3: %s\n",
            format(nrow(m), big.mark = ","), format(nrow(clumped), big.mark = ","),
            format(sum(clumped$p_occ < 1e-3), big.mark = ",")))
rm(g, mp, m); invisible(gc())

# ---- 3. the correction slope ----
sh_in <- as.data.frame(clumped[, .(SNP = MARKERNAME, BETA.incidence = b_occ, SE.incidence = se_occ, Pval.incidence = p_occ,
                                   BETA.prognosis = b_rec, SE.prognosis = se_rec,
                                   Pval.prognosis = 2 * pnorm(-abs(b_rec / se_rec)))])
pdf(NULL)
sh <- hunt(sh_in, xp_thresh = 1e-3, Bootstrapping = TRUE, M = 100, seed = 777, Plot = TRUE)
if (inherits(sh$plot, "ggplot")) ggsave(file.path(OUT, "slopehunter_clusters.png"), sh$plot, width = 7, height = 6, dpi = 200)
de_ho <- indexevent(clumped$b_occ, clumped$se_occ, clumped$b_rec, clumped$se_rec, method = "Hedges-Olkin", seed = 2018)
de_cw <- indexevent(clumped$b_occ, clumped$se_occ, clumped$b_rec, clumped$se_rec, method = "CWLS", seed = 2018)
slopes <- rbindlist(list(
  data.table(method = "Slope-Hunter (primary)", b = sh$b, se = sh$bse, n_snps = sum(clumped$p_occ < 1e-3),
             note = sprintf("pi (incidence-only cluster) %.2f; entropy %.2f; occurrence p < 1e-3", sh$pi, sh$entropy)),
  data.table(method = "Dudbridge, Hedges-Olkin", b = de_ho$b, se = de_ho$b.se, n_snps = nrow(clumped),
             note = sprintf("unadjusted slope %.3f; all clumped variants", de_ho$b.raw)),
  data.table(method = "Dudbridge, CWLS", b = de_cw$b, se = de_cw$b.se, n_snps = nrow(clumped),
             note = sprintf("unadjusted slope %.3f; all clumped variants", de_cw$b.raw))))
slopes[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
fwrite(slopes, file.path(OUT, "slopes.csv"))
print(slopes)

# ---- 4. genome-wide adjusted recurrence effects ----
lam <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
adj <- function(b, bse, tag) {
  a <- d[, .(SNP = MARKERNAME, rsid, CHR, BP, A1, A2, eaf, N, b_occ, se_occ, p_occ, b_rec, se_rec, se_rec_wald, p_rec)]
  a[, b_adj := b_rec - b * b_occ][, se_adj := sqrt(se_rec^2 + b^2 * se_occ^2 + bse^2 * b_occ^2 + bse^2 * se_occ^2)]
  a[, p_adj := 2 * pnorm(-abs(b_adj / se_adj))]
  fwrite(a, file.path(OUT, sprintf("spare_pooled_ieb_%s.txt.gz", tag)), sep = "\t")
  a
}
A <- list(slopehunter = adj(sh$b, sh$bse, "slopehunter"), dudbridge = adj(de_ho$b, de_ho$b.se, "dudbridge"))
summ <- rbindlist(lapply(names(A), function(k) { a <- A[[k]]
  data.table(method = k, variants = nrow(a), lambda_raw = round(lam(2 * pnorm(-abs(a$b_rec / a$se_rec))), 3),
             lambda_adj = round(lam(a$p_adj), 3), gw_raw_spa = sum(a$p_rec < 5e-8), gw_adj = sum(a$p_adj < 5e-8),
             suggestive_raw = sum(a$p_rec < 1e-5), suggestive_adj = sum(a$p_adj < 1e-5)) }))
fwrite(summ, file.path(OUT, "summary.csv")); print(summ)
top <- A$slopehunter[p_adj < 1e-5 | p_rec < 1e-5][order(p_adj)]
fwrite(top, file.path(OUT, "top_adjusted.csv"))
cat("UMOD lead (rs77924615):\n"); print(A$slopehunter[rsid == "rs77924615", .(rsid, b_occ, p_occ, b_rec, p_rec, b_adj, p_adj)])
cat("done ->", OUT, "\n")
