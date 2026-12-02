# Figure 2: recurrence Manhattan of the All of Us pooled SPARE scan corrected for index event bias (Dudbridge), with
# insets corrected vs uncorrected (B) and corrected pooled vs corrected per-ancestry MR-MEGA (C). Supplementary: the
# uncorrected pooled scan with inset QQ plot (A) and pooled vs per-ancestry SPARE MR-MEGA (B); plus the inset
# statistics. Inputs: DIR_AOU_GWAS (pooled SPARE and SPARE MR-MEGA sumstats), DIR_RECUR (Dudbridge-corrected scans,
# recurrence_gwas). Outputs (DIR_FIGURES/gwas/): aou_recurrence_meta_dudbridge_manhattan.png (Figure 2),
# aou_recurrence_meta_manhattan.png (+ _qq.png; supplementary), spare_scan_comparison_insets.csv.
# Run from summary_stats/reporting/: Rscript fig02_recurrence_manhattan.R
source("R/gwas_helpers.R")
source("../R/gwas_manhattan.R")

SCANS <- list()
SCANS[["AoU | recurrence | meta"]] <- read_meta("spare_pooled")   # pooled SPARE = the recurrence meta (primary)
REC_MRMEGA <- read_meta("spare_mrmega")                              # per-ancestry SPARE MR-MEGA (sensitivity)
invisible(lapply(SCANS, function(d) setkey(d, CHR, BP)))

# Scan-against-scan insets: each variant's -log10 p in one scan against another, variants in both (matched on CHR, BP
# and the allele pair, orientation-free), counted on a 0.02 x 0.02 grid and drawn as hexagons; points = the x scan's
# suggestive leads (p < P_SUGG, clumped +/- LOCUS_KB) that the y scan tested. Red = 5e-8, blue = 1e-5 (the
# Manhattan's lines), dashed = equal p. Statistics: Spearman rho over all shared variants and over those with
# p < 1e-3 in either scan; counts past the suggestive line; median ratio of -log10 p (y / x) among the x scan's
# suggestive variants.
.pvp_data <- function(x, y, tag, src) {
  f <- file.path(CACHE, sprintf("pvp_%s_binned.rds", tag))
  if (file.exists(f) && all(file.mtime(src) < file.mtime(f))) return(readRDS(f))
  k <- function(z, v) { z <- z[is.finite(P) & P > 0, .(CHR, BP, ALS = .al_sorted(AL), P)][order(P)]
    z <- z[!duplicated(z, by = c("CHR", "BP", "ALS"))]; z[, (v) := -log10(P)][, P := NULL][] }
  d <- merge(k(x, "x"), k(y, "y"), by = c("CHR", "BP", "ALS"))
  leads <- clump(x, P_SUGG)
  ld <- d[leads[, .(CHR, BP, ALS = .al_sorted(AL))], on = c("CHR", "BP", "ALS"), nomatch = 0]
  SG <- -log10(P_SUGG)
  st <- list(n = nrow(d), n_x = nrow(x), n_y = nrow(y), rho_all = cor(d$x, d$y, method = "spearman"),
             rho_1e3 = d[x > 3 | y > 3, cor(x, y, method = "spearman")], n_1e3 = d[x > 3 | y > 3, .N],
             x_sugg = d[x > SG, .N], y_sugg = d[y > SG, .N], both_sugg = d[x > SG & y > SG, .N],
             ratio_sugg = d[x > SG, median(y / x)], leads = nrow(leads), leads_tested = nrow(ld),
             leads_y_sugg = ld[y > SG, .N], leads_above = ld[y > x, .N], max_x = max(d$x), max_y = max(d$y))
  out <- list(bins = d[, .(n = .N), by = .(x = round(x / 0.02) * 0.02, y = round(y / 0.02) * 0.02)], lead = ld[, .(x, y)], stats = st)
  saveRDS(out, f); out
}
.pvp_plot <- function(z, xlab, ylab, inset = TRUE, note = NULL) {
  GW <- -log10(P_SIG); SG <- -log10(P_SUGG); lim <- ceiling(max(z$bins$x, z$bins$y, GW + 0.5))
  ggplot(z$bins, aes(x, y)) +
    geom_hex(aes(weight = n), bins = if (inset) 60 else 100) +
    scale_fill_viridis_c(trans = "log10", option = "mako", direction = -1, name = "Variants per hexagon",
                         breaks = c(1, 100, 1e4, 1e6), labels = c("1", "100", "10k", "1M"), limits = c(1, 1e7), oob = scales::squish) +
    geom_abline(colour = "grey40", linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = c(SG, GW), colour = c("blue", "red"), linewidth = 0.3) +
    geom_vline(xintercept = c(SG, GW), colour = c("blue", "red"), linewidth = 0.3) +
    geom_point(data = z$lead, colour = "black", size = if (inset) 0.5 else 1.2, shape = 16) +
    annotate("text", x = 0.96 * lim, y = 0.04 * lim, hjust = 1, vjust = 0, size = if (inset) 2.6 else 3.8, parse = TRUE,
             label = sprintf("rho == %.2f", z$stats$rho_all)) +
    (if (is.null(note)) NULL else annotate("text", x = 0.04 * lim, y = GW - 0.15, hjust = 0, vjust = 1, label = note,
                                          size = if (inset) 2.4 else 3.6, colour = "grey30")) +
    coord_equal(xlim = c(0, lim), ylim = c(0, lim), expand = FALSE) +
    labs(x = bquote(.(xlab) ~ -log[10](italic(p))), y = bquote(.(ylab) ~ -log[10](italic(p)))) +
    theme_classic(base_size = if (inset) 8 else 11) +
    (if (inset) theme(legend.position = "none") else theme(legend.position = "bottom"))
}
PM <- .pvp_data(SCANS[["AoU | recurrence | meta"]], REC_MRMEGA, "spare_pooled_vs_mrmega",
                AOU_META_SRC[c("spare_pooled", "spare_mrmega")])
fuma_manhattan(SCANS[["AoU | recurrence | meta"]], NULL, "aou_recurrence_meta", PAL$AoU, qq_inset = TRUE,
               inset2 = .pvp_plot(PM, "Pooled", "MR-MEGA"),
               inset2_key = sprintf("pvp-1d|%d|%.4f", PM$stats$n, PM$stats$rho_all))

# ---- The pooled scan corrected for index event bias (Dudbridge): beta_adj = beta_rec - b * beta_occ, SE from
# Dudbridge's equation 4; the recurrence SE is SPA-calibrated (|beta| / z, z from the SPA p-value) ----
IEB_DIR <- DIR_RECUR
# Dudbridge-corrected scan in the scan format (CHR, BP, AL, P, EA, BETA). A1/A2 are the occurrence meta's alleles
# (alphabetical marker), so AL here is an A1>A2 key, not REF>ALT; only CHR, BP and P are plotted.
REC_DUD <- .cache("spare_pooled_ieb_dudbridge", src = file.path(IEB_DIR, "spare_pooled_ieb_dudbridge.txt.gz"),
  fn = function(src) {
    z <- fread(cmd = sprintf("gzcat '%s'", src), select = c("CHR", "BP", "A1", "A2", "b_adj", "se_adj", "p_adj"),
               showProgress = FALSE)
    .finish(z[, .(CHR = as.integer(CHR), BP = as.integer(BP), AL = .al(A1, A2), P = as.numeric(p_adj),
                  EA = toupper(A1), BETA = as.numeric(b_adj), SE = as.numeric(se_adj))])
  })
# Insets: (1) corrected against uncorrected pooled scan; (2) corrected pooled against an MR-MEGA of the four
# per-ancestry SPARE scans each Dudbridge-corrected with its own slope (MR-MEGA's multi-df test cannot be corrected
# directly). x = this Manhattan's scan in both.
IEB_POOLED_FILE <- file.path(IEB_DIR, "spare_pooled_ieb_dudbridge.txt.gz")
REC_MM_DUD_FILE <- file.path(IEB_DIR, "by_ancestry", "spare_mrmega_ieb_dudbridge.txt.gz")
REC_MM_DUD <- .cache("spare_mrmega_ieb_dudbridge_by_ancestry", src = REC_MM_DUD_FILE, fn = function(src) {
  z <- fread(cmd = sprintf("gzcat '%s'", src), select = c("CHR", "BP", "ref", "alt", "p"), showProgress = FALSE)
  .finish(z[, .(CHR = as.integer(CHR), BP = as.integer(BP), AL = .al(ref, alt), P = as.numeric(p))])
})
PD1 <- .pvp_data(REC_DUD, SCANS[["AoU | recurrence | meta"]], "spare_dudbridge_vs_uncorrected",
                 c(IEB_POOLED_FILE, AOU_META_SRC[["spare_pooled"]]))
PD2 <- .pvp_data(REC_DUD, REC_MM_DUD, "spare_dudbridge_vs_mrmega_dudbridge", c(IEB_POOLED_FILE, REC_MM_DUD_FILE))
fuma_manhattan(REC_DUD, NULL, "aou_recurrence_meta_dudbridge", PAL$AoU, qq_inset = TRUE,
               inset2 = list(.pvp_plot(PD1, "Corrected", "Uncorrected"), .pvp_plot(PD2, "Pooled", "MR-MEGA")),
               inset2_key = sprintf("pvp-2g|%d|%.4f|%d|%.4f", PD1$stats$n, PD1$stats$rho_all, PD2$stats$n, PD2$stats$rho_all))

# Recurrence scans compared variant by variant (the Manhattan insets)
.pv_row <- function(z, lab) data.table(comparison = lab, `shared variants` = fmt_n(z$stats$n),
  `Spearman ρ, all` = sprintf("%.2f", z$stats$rho_all), `Spearman ρ, p < 10⁻³ in either` = sprintf("%.2f (n = %s)", z$stats$rho_1e3, fmt_n(z$stats$n_1e3)),
  `p < 10⁻⁵: x / y / both` = sprintf("%d / %d / %d", z$stats$x_sugg, z$stats$y_sugg, z$stats$both_sugg),
  `median −log10 p ratio (y / x), x suggestive` = sprintf("%.2f", z$stats$ratio_sugg),
  `leads tested in y` = sprintf("%d of %d", z$stats$leads_tested, z$stats$leads),
  `leads p < 10⁻⁵ in y` = z$stats$leads_y_sugg, `leads smaller p in y` = z$stats$leads_above)
.pv_tab <- rbind(.pv_row(PM, "Pooled (x) vs MR-MEGA (y), uncorrected"),
                 .pv_row(PD1, "Corrected (x) vs uncorrected (y), pooled"),
                 .pv_row(PD2, "Corrected pooled (x) vs corrected MR-MEGA (y)"))
fwrite(.pv_tab, file.path(OUT, "spare_scan_comparison_insets.csv"))
