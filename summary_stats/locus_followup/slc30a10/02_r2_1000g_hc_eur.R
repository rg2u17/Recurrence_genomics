# r and r2 of every variant with rs4846607 (chr1:219,919,846 G>A) from the 1000 Genomes high-coverage EUR genotypes
# (01_kg_eur_region.sh), ALT-allele dosages. Input for 06_vep_ld_from_genotypes.py.
# Output: DIR_SLC/results/slc30a10_r2_1000g_hc_eur.csv (bp, ref, alt, r, r2). Run from this folder: Rscript 02_r2_1000g_hc_eur.R
source("../config_local.R"); setwd(DIR_SLC)
suppressPackageStartupMessages(library(data.table))
dir.create("results", showWarnings = FALSE)
kg <- fread("data_public/kg_eur_region.gt.tsv", header = FALSE, sep = "\t")
g <- as.matrix(kg[, 4:ncol(kg)])
dos <- matrix(as.integer(substr(g, 1, 1)) + as.integer(substr(g, 3, 3)), nrow(g))
i <- which(kg$V1 == 219919846 & kg$V2 == "G" & kg$V3 == "A"); stopifnot(length(i) == 1)
r <- suppressWarnings(as.vector(cor(t(dos), dos[i, ])))
fwrite(data.table(bp = kg$V1, ref = kg$V2, alt = kg$V3, r = round(r, 4), r2 = round(r^2, 4)), "results/slc30a10_r2_1000g_hc_eur.csv")
cat("wrote results/slc30a10_r2_1000g_hc_eur.csv:", nrow(kg), "variants\n")
