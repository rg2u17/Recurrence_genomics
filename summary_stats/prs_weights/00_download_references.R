# =============================================================================
# 00_download_references.R -- 1000 Genomes phase 3 genotype panel from bigsnpr (GRCh37, ~360 MB)
# -----------------------------------------------------------------------------
# bigsnpr::download_1000G() fetches the unrelated 1000G phase 3 individuals (common variants) as PLINK
# files; snp_readBed2() converts them to bigsnpr's .rds/.bk. Used as the LD reference by the recurrence
# index-event-bias scripts (recurrence_gwas/).
# Output: DIR_RESOURCES/ref_1kg_geno/1000G_phase3_common_norel.{bed,bim,fam,fam2,rds,bk}
# Run from this folder: Rscript 00_download_references.R
# =============================================================================
source("config_local.R")
suppressMessages(library(bigsnpr))
NCORES <- 8L
REF_DIR <- file.path(DIR_RESOURCES, "ref_1kg_geno")
dir.create(REF_DIR, showWarnings = FALSE)
bed <- download_1000G(REF_DIR)
rds <- sub_bed(bed, ".rds"); if (!file.exists(rds)) snp_readBed2(bed, ncores = NCORES)
cat("1000G panel:", rds, "\n")
