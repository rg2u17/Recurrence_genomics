"""Paths shared by the Python scripts under summary_stats/ (same defaults as config.R).

Set KSD_WORK (and optionally the others) in the environment, or edit the defaults. Relative paths are left
relative here; locus_followup/config_local.py, which the scripts import, makes them absolute against summary_stats/.
"""
import os

KSD_WORK = os.environ.get("KSD_WORK", "ksd_work")
DIR_SUMSTATS = os.environ.get("KSD_SUMSTATS", os.path.join(KSD_WORK, "sumstats"))
DIR_AOU_GWAS = os.environ.get("KSD_AOU_GWAS", os.path.join(KSD_WORK, "aou_gwas"))
DIR_UKB_GWAS = os.environ.get("KSD_UKB_GWAS", os.path.join(KSD_WORK, "ukb_gwas"))
DIR_RESOURCES = os.environ.get("KSD_RESOURCES", os.path.join(KSD_WORK, "resources"))
DIR_TOOLS = os.environ.get("KSD_TOOLS", os.path.join(KSD_WORK, "tools"))
DIR_META = os.path.join(KSD_WORK, "meta")
DIR_PRS = os.path.join(KSD_WORK, "prs_weights")
DIR_CAO = os.path.join(KSD_WORK, "cao2025")
DIR_RECUR = os.path.join(KSD_WORK, "recurrence")
DIR_UMOD = os.path.join(KSD_WORK, "umod")
DIR_SLC = os.path.join(KSD_WORK, "slc30a10")
DIR_FUMA = os.path.join(KSD_WORK, "fuma")
DIR_AOU_RES = os.environ.get("KSD_AOU_RESULTS", os.path.join(KSD_WORK, "aou_results"))
DIR_UKB_RES = os.environ.get("KSD_UKB_RESULTS", os.path.join(KSD_WORK, "ukb_results"))
DIR_FIGURES = os.path.join(KSD_WORK, "figures")
