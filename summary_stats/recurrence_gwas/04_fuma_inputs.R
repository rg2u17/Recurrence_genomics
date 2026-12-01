# =============================================================================
# 04_fuma_inputs.R -- FUMA SNP2GENE uploads for the pooled AoU SPARE recurrence GWAS (suggestive lead threshold)
# -----------------------------------------------------------------------------
# Two uploads, same six-column GRCh38 layout as the occurrence jobs (chromosome, base_pair_location, effect_allele,
# other_allele, beta, p_value):
#   fuma/spare_pooled_uncorrected_fuma_grch38_6col.txt.gz  -- the pooled SPARE scan (all six ancestries), SPA p,
#        beta = log HR of ALT (effect_allele = ALT); the scan the recurrence Manhattan shows
#   fuma/spare_pooled_dudbridge_fuma_grch38_6col.txt.gz    -- the Dudbridge-corrected scan (02_index_event_bias.R,
#        Hedges-Olkin slope, SPA-calibrated SE; used for genome-wide discovery), beta = adjusted log HR of A1;
#        variants in the occurrence meta too
# Both MAF >= 1% (as the Dudbridge scan; this also keeps every variant's minor-allele count far above AoU's 20 limit).
# Outputs below DIR_RECUR. Aggregate summary statistics only. Run from this folder: Rscript 04_fuma_inputs.R
# =============================================================================
source("config_local.R"); setwd(DIR_RECUR)
suppressMessages(library(data.table)); setDTthreads(8)
dir.create("fuma", showWarnings = FALSE)
SPARE <- SPARE_POOLED
summ <- function(x, tag) cat(sprintf("%-12s %s variants | p < 1e-5: %d | p < 5e-8: %d | N %s\n", tag, format(nrow(x), big.mark = ","),
                                     sum(x$p_value < 1e-5), sum(x$p_value < 5e-8), format(14906, big.mark = ",")))
out <- function(x, f) { fwrite(x, f, sep = "\t"); cat("wrote", f, "\n") }

sp <- fread(cmd = sprintf("gzcat '%s'", SPARE), select = c("chromosome", "position", "ref", "alt", "p", "beta", "eaf", "N"))
stopifnot(all(sp$N == 14906))
sp <- sp[is.finite(p) & p > 0 & is.finite(beta) & pmin(eaf, 1 - eaf) >= 0.01 & chromosome %in% 1:22]
u <- sp[, .(chromosome = as.integer(chromosome), base_pair_location = as.integer(position), effect_allele = alt,
            other_allele = ref, beta, p_value = p)][order(chromosome, base_pair_location)]
summ(u, "uncorrected"); out(u, "fuma/spare_pooled_uncorrected_fuma_grch38_6col.txt.gz")
rm(sp, u); invisible(gc())

a <- fread(cmd = "gzcat spare_pooled_ieb_dudbridge.txt.gz", select = c("CHR", "BP", "A1", "A2", "b_adj", "p_adj"))
a <- a[is.finite(p_adj) & p_adj > 0 & CHR %in% 1:22]
a <- a[, .(chromosome = as.integer(CHR), base_pair_location = as.integer(BP), effect_allele = A1, other_allele = A2,
           beta = b_adj, p_value = p_adj)][order(chromosome, base_pair_location)]
summ(a, "Dudbridge"); out(a, "fuma/spare_pooled_dudbridge_fuma_grch38_6col.txt.gz")
