# =============================================================================
# 12_ivw_vs_mrmega_scatter.R -- variant-by-variant comparison of the primary IVW-LDSC meta-analysis
# with MR-MEGA on the same LDSC-corrected inputs
# -----------------------------------------------------------------------------
# Input (DIR_META): primary/new_meta_ivw_ldsc.txt.gz (07_primary_ivw_ldsc.R): P = IVW-LDSC (per-cohort +
#         meta-level intercept), P_mrmega = MR-MEGA association p on the same per-cohort-corrected inputs
#         (3 PCs, 4 df, no output GC), P_anc_het = MR-MEGA ancestry-correlated heterogeneity p.
#         primary/loci_primary.csv: the lead variants (500 kb).
# Output: plots/ivw_vs_mrmega_scatter_<mode>.png/.pdf (full range + zoom), plots/ivw_vs_mrmega_counts_<mode>.csv
#         mode = percohort (default, like for like) or final (IVW_MODE=final: the primary p-values as reported)
# Variants MR-MEGA did not test (fewer than 5 cohorts) are left out of the plot and counted.
# Run from this folder: IVW_MODE=percohort Rscript 12_ivw_vs_mrmega_scatter.R (then IVW_MODE=final)
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })
HERE <- getwd()
P_SIG <- 5e-8; GW <- -log10(P_SIG)

d <- fread(file.path(HERE, "primary", "new_meta_ivw_ldsc.txt.gz"),
           select = c("MARKERNAME", "CHR", "BP", "P", "P_mrmega", "P_anc_het"))[CHR %in% 1:22 & is.finite(P) & P > 0]
n_all <- nrow(d)
d <- d[is.finite(P_mrmega) & P_mrmega > 0]
# Like for like: MR-MEGA has the per-cohort LDSC correction only (no output GC), so the IVW p-values are
# put back on the same footing by undoing the meta-level step (every IVW chi2 was divided by the meta
# intercept, a constant): chi2_pre = chi2 x intercept. IVW_MODE=final plots the primary p-values as reported.
MINT <- fread(file.path(HERE, "primary", "primary_summary.csv"))$meta_intercept
MODE <- Sys.getenv("IVW_MODE", "percohort")
d[, x := if (MODE == "final") -log10(P) else
       -pchisq(qchisq(P, 1, lower.tail = FALSE) * MINT, 1, lower.tail = FALSE, log.p = TRUE) / log(10)]
d[, y := -log10(P_mrmega)]
loci <- fread(file.path(HERE, "primary", "loci_primary.csv"))
lead <- d[MARKERNAME %in% loci$MARKERNAME]
HET_LAB <- sprintf("ancestry-heterogeneous (P_anc_het < 0.05/%d)", nrow(loci))   # count from loci_primary.csv
lead[, het := fifelse(P_anc_het < 0.05 / nrow(loci), HET_LAB, "not heterogeneous")]

# ---- counts --------------------------------------------------------------------------------------
cnt <- data.table(
  variants_ivw = n_all, variants_both = nrow(d), not_tested_by_mrmega = n_all - nrow(d),
  sig_both = d[x > GW & y > GW, .N], sig_ivw_only = d[x > GW & y <= GW, .N],
  sig_mrmega_only = d[x <= GW & y > GW, .N],
  spearman_all = cor(d$x, d$y, method = "spearman"),
  spearman_ivw_p_lt_1e5 = d[x > 5, cor(x, y, method = "spearman")],
  median_y_over_x_gw = d[x > GW, median(y / x)],
  leads_tested = nrow(lead), leads_sig_mrmega = lead[y > GW, .N],
  leads_above_diagonal = lead[y > x, .N])
cnt[, ivw_mode := MODE]
fwrite(cnt, file.path(HERE, "plots", sprintf("ivw_vs_mrmega_counts_%s.csv", MODE)))
print(t(cnt))

# ---- plot: hexbin density of every variant, lead variants on top -----------------------------------
lim <- ceiling(max(d$x, d$y) / 10) * 10
base <- function(dd, ll, lim, bins) {
  ggplot(dd, aes(x, y)) +
    geom_hex(bins = bins) +
    scale_fill_viridis_c(trans = "log10", option = "mako", direction = -1, name = "Variants per hexagon",
                         breaks = c(1, 100, 1e4, 1e6), labels = c("1", "100", "10k", "1M")) +
    geom_abline(colour = "grey40", linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = GW, colour = "red", linewidth = 0.3) +
    geom_vline(xintercept = GW, colour = "red", linewidth = 0.3) +
    geom_point(data = ll, aes(colour = het), size = 1.2, shape = 16) +
    scale_colour_manual(values = setNames(c("#d95f02", "black"), c(HET_LAB, "not heterogeneous")),
                        name = sprintf("Lead variants (%d loci)", nrow(loci))) +
    coord_equal(xlim = c(0, lim), ylim = c(0, lim), expand = FALSE) +
    labs(x = if (MODE == "final") expression(IVW ~ "(primary: per-cohort + meta-level LDSC)" ~ -log[10](italic(p)))
             else expression(IVW ~ "(per-cohort LDSC intercept)" ~ -log[10](italic(p))),
         y = expression(MR-MEGA ~ "(per-cohort LDSC intercept)" ~ -log[10](italic(p)))) +
    theme_classic(base_size = 11) + theme(legend.position = "bottom", legend.box = "vertical")
}
g_full <- base(d, lead, lim, 120) + ggtitle("All variants tested by both")
g_zoom <- base(d[x <= 20 & y <= 20], lead[x <= 20 & y <= 20], 20, 80) + ggtitle("Zoom: -log10(p) up to 20")
g <- (g_full | g_zoom) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
for (ext in c("png", "pdf"))
  ggsave(file.path(HERE, "plots", sprintf("ivw_vs_mrmega_scatter_%s.%s", MODE, ext)), g, width = 12, height = 7.5, dpi = 300)
cat(sprintf("written plots/ivw_vs_mrmega_scatter_%s.png/.pdf and plots/ivw_vs_mrmega_counts_%s.csv\n", MODE, MODE))
