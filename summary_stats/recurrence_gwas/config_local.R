# Paths for recurrence_gwas/: the shared summary_stats paths (../config.R) made absolute (relative paths are
# taken from summary_stats/, so every folder shares one KSD_WORK), plus tool and reference locations.
# Source from this folder (source("config_local.R")); scripts then work inside DIR_RECUR.
source(file.path("..", "config.R"))
.abs <- function(p) if (grepl("^(/|~)", p)) path.expand(p) else file.path(dirname(getwd()), p)
for (.v in c("KSD_WORK", grep("^DIR_", ls(), value = TRUE))) assign(.v, .abs(get(.v)))
RG_DIR  <- getwd()                                                     # this folder: reference/ tables
MRMEGA  <- Sys.getenv("MRMEGA", file.path(DIR_TOOLS, "mrmega_src", "MR-MEGA"))   # MR-MEGA v0.2 binary
REF_1KG <- file.path(DIR_RESOURCES, "ref_1kg_geno", "1000G_phase3_common_norel.rds")   # prs_weights/00_download_references.R
OCC_PRIMARY <- file.path(DIR_META, "primary", "new_meta_ivw_ldsc.txt.gz")   # primary occurrence meta (occurrence_meta/)
SPARE_POOLED <- file.path(DIR_AOU_GWAS, "spare_method_compare", "spare_pooled_sumstats.txt.gz")   # step 01
FUMA_SPARE_S2G <- Sys.getenv("FUMA_SPARE_S2G", file.path(DIR_FUMA, "spare_dudbridge_snp2gene"))   # FUMA job download
dir.create(DIR_RECUR, recursive = TRUE, showWarnings = FALSE)
