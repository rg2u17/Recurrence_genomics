# =============================================================================
# 10_manhattan_primary.R -- Manhattan + QQ for the PRIMARY occurrence GWAS (IVW, LDSC intercept)
# -----------------------------------------------------------------------------
# CMplot, grey/blue chromosomes, dashed line at 5e-8. Lead variants of the loci (primary/loci_primary.csv)
# are highlighted; rs77924615 (UMOD) is labelled. lambda_GC is computed on the full set before thinning.
# Thinning (plot only): every variant with p < 1e-4, plus 150,000 of the rest.
# Output (DIR_META): plots/Rect_Manhtn.primary_ivw_ldsc.{png,pdf}, plots/QQplot.primary_ivw_ldsc.{png,pdf}
# Run from this folder: Rscript 10_manhattan_primary.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressPackageStartupMessages({ library(data.table); library(CMplot) })
setDTthreads(8); set.seed(1)
dir.create("plots", showWarnings = FALSE)
d <- fread("primary/new_meta_ivw_ldsc.txt.gz", select = c("MARKERNAME", "rsid", "CHR", "BP", "P"))
d <- d[is.finite(P) & P > 0 & CHR %in% 1:22]
lam <- median(qchisq(d$P, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
cat(sprintf("%s variants | lambda_GC %.3f | %d at p < 5e-8\n", format(nrow(d), big.mark = ","), lam, sum(d$P < 5e-8)))
w <- rbind(d[P < 1e-4], d[P >= 1e-4][sample(.N, min(.N, 150000))])
w <- w[, .(SNP = MARKERNAME, Chromosome = CHR, Position = BP, P)]   # full ID: one rsID can name several alleles
setorder(w, Chromosome, Position)
leads <- fread("primary/loci_primary.csv")
hl <- leads$MARKERNAME
hl_text <- ifelse(leads$rsid %in% "rs77924615", "rs77924615 (UMOD)", "")

old <- setwd("plots")
for (fmt in c("png", "pdf")) {
  CMplot(as.data.frame(w), plot.type = "m", LOG10 = TRUE, col = c("grey62", "#4197d8"), cex = 0.32,
         points.alpha = 200, threshold = 5e-8, threshold.col = "black", threshold.lty = 2, threshold.lwd = 1,
         highlight = hl, highlight.col = "#d7301f", highlight.cex = 0.6, highlight.text = hl_text,
         highlight.text.cex = 0.9, ylim = c(0, ceiling(-log10(min(w$P))) + 5),
         main = sprintf("Kidney stone occurrence: IVW meta-analysis of 13 cohorts, LDSC-corrected (%d loci; lambda %.2f)", nrow(leads), lam),
         file = fmt, file.name = "primary_ivw_ldsc", file.output = TRUE, width = 14, height = 6, dpi = 300, verbose = FALSE)
  CMplot(as.data.frame(w), plot.type = "q", LOG10 = TRUE, conf.int = TRUE, col = "#4197d8", threshold = 5e-8,
         main = sprintf("QQ, lambda_GC = %.3f", lam),
         file = fmt, file.name = "primary_ivw_ldsc", file.output = TRUE, width = 5.5, height = 5.5, dpi = 300, verbose = FALSE)
}
setwd(old)
print(list.files("plots", pattern = "primary_ivw_ldsc"))
