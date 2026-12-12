# Paths shared by the shell scripts under summary_stats/ (same defaults as config.R). Set KSD_WORK (and optionally the
# others) in the environment, or edit the defaults. Relative paths are left relative here; each folder's
# config_local.sh, which the scripts source, makes them absolute against summary_stats/.
KSD_WORK=${KSD_WORK:-ksd_work}
DIR_SUMSTATS=${KSD_SUMSTATS:-$KSD_WORK/sumstats}
DIR_AOU_GWAS=${KSD_AOU_GWAS:-$KSD_WORK/aou_gwas}
DIR_UKB_GWAS=${KSD_UKB_GWAS:-$KSD_WORK/ukb_gwas}
DIR_RESOURCES=${KSD_RESOURCES:-$KSD_WORK/resources}
DIR_TOOLS=${KSD_TOOLS:-$KSD_WORK/tools}
DIR_META=$KSD_WORK/meta
DIR_PRS=$KSD_WORK/prs_weights
DIR_CAO=$KSD_WORK/cao2025
DIR_RECUR=$KSD_WORK/recurrence
DIR_UMOD=$KSD_WORK/umod
DIR_SLC=$KSD_WORK/slc30a10
DIR_FUMA=$KSD_WORK/fuma
DIR_AOU_RES=${KSD_AOU_RESULTS:-$KSD_WORK/aou_results}
DIR_UKB_RES=${KSD_UKB_RESULTS:-$KSD_WORK/ukb_results}
DIR_FIGURES=$KSD_WORK/figures
