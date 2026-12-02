# Combines the per-chromosome plink2 results of 01_ksd_gwas_plink2.sh into the UK Biobank occurrence summary
# statistics: plink_wgs_ksd_no_ksd_gwas.txt (every row, covariate terms included) and
# plink_wgs_ksd_no_ksd_gwas_add.txt.gz (the variant terms only, TEST == ADD), read by ukb/prs/ and summary_stats/.
# Column names pass through make.names(), so #CHROM is written as X.CHROM.
# Run: Rscript 02_combine_chromosomes.R (in the working directory holding ukb_chr{1..22}.pheno.glm.logistic.hybrid)
suppressPackageStartupMessages(library(data.table))
files <- sprintf("ukb_chr%d.pheno.glm.logistic.hybrid", 1:22)
miss <- files[!file.exists(files)]
if (length(miss)) stop("missing: ", paste(miss, collapse = ", "))
ss <- rbindlist(lapply(files, fread))
names(ss) <- make.names(names(ss))
fwrite(ss, "plink_wgs_ksd_no_ksd_gwas.txt", sep = "\t")
fwrite(ss[TEST == "ADD"], "plink_wgs_ksd_no_ksd_gwas_add.txt.gz", sep = "\t")
cat(sprintf("%s variants; %s with an estimate\n", format(sum(ss$TEST == "ADD"), big.mark = ","),
            format(sum(ss$TEST == "ADD" & ss$ERRCODE %in% c(".", "")), big.mark = ",")))
