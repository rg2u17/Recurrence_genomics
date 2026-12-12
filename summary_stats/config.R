# Paths shared by every R script under summary_stats/ (config.py and config.sh hold the same defaults).
# Set KSD_WORK (and optionally the others) in the environment, or edit the defaults; an absolute path is safest.
# Sourced through each folder's config_local.R, or directly as source("../config.R") from reporting/.
KSD_WORK      <- Sys.getenv("KSD_WORK", "ksd_work")                        # all inputs, intermediate files and results
DIR_SUMSTATS  <- Sys.getenv("KSD_SUMSTATS", file.path(KSD_WORK, "sumstats"))  # downloaded third-party GWAS (FinnGen, BBJ, CKB, MVP, Cao)
DIR_AOU_GWAS  <- Sys.getenv("KSD_AOU_GWAS", file.path(KSD_WORK, "aou_gwas"))  # All of Us GWAS exported from the workbench (aou/ notebooks 03, 04)
DIR_UKB_GWAS  <- Sys.getenv("KSD_UKB_GWAS", file.path(KSD_WORK, "ukb_gwas"))  # UK Biobank WGS GWAS
DIR_RESOURCES <- Sys.getenv("KSD_RESOURCES", file.path(KSD_WORK, "resources")) # public references (LD panels, 1000G, eQTL, liftOver chains)
DIR_TOOLS     <- Sys.getenv("KSD_TOOLS", file.path(KSD_WORK, "tools"))         # MR-MEGA, PLINK, PRS-CSx checkout
DIR_META      <- file.path(KSD_WORK, "meta")          # occurrence meta-analysis working directory
DIR_PRS       <- file.path(KSD_WORK, "prs_weights")   # leave-out metas, PRS-CSx / LDpred2 inputs and weights
DIR_CAO       <- file.path(KSD_WORK, "cao2025")       # Cao et al. 2025 replication
DIR_RECUR     <- file.path(KSD_WORK, "recurrence")    # recurrence GWAS meta, index-event bias, FUMA, coloc
DIR_UMOD      <- file.path(KSD_WORK, "umod")          # UMOD rs77924615 follow-up
DIR_SLC       <- file.path(KSD_WORK, "slc30a10")      # SLC30A10 rs4846607 follow-up
DIR_FUMA      <- file.path(KSD_WORK, "fuma")          # downloaded FUMA job results
DIR_AOU_RES   <- Sys.getenv("KSD_AOU_RESULTS", file.path(KSD_WORK, "aou_results"))  # aggregate result files exported from All of Us
DIR_UKB_RES   <- Sys.getenv("KSD_UKB_RESULTS", file.path(KSD_WORK, "ukb_results"))  # aggregate result files from UK Biobank
DIR_FIGURES   <- file.path(KSD_WORK, "figures")

# A relative path is made absolute against the parent of the working folder: summary_stats/ for scripts run from a
# direct subfolder (occurrence_meta/, prs_weights/, recurrence_gwas/, reporting/), but locus_followup/ for scripts
# run from locus_followup/<sub>/, so set an absolute KSD_WORK for the locus follow-ups.
.ss_abs <- function(p) if (grepl("^(/|~)", p)) path.expand(p) else file.path(dirname(getwd()), p)
for (.v in c("KSD_WORK", grep("^DIR_", ls(), value = TRUE))) assign(.v, .ss_abs(get(.v)))
rm(.v)
