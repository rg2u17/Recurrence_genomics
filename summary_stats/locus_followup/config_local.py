"""Paths for locus_followup/: the shared summary_stats paths (../config.py) made absolute.

Relative paths are taken from summary_stats/ (the R config takes them from locus_followup/, so use an absolute
KSD_WORK). Import from a subfolder script after adding this folder to sys.path.
"""
import os
import sys

_SS = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, _SS)
import config as _c  # noqa: E402


def _abs(p):
    p = os.path.expanduser(p)
    return p if os.path.isabs(p) else os.path.join(_SS, p)


KSD_WORK = _abs(_c.KSD_WORK)
DIR_SUMSTATS = _abs(_c.DIR_SUMSTATS)
DIR_AOU_GWAS = _abs(_c.DIR_AOU_GWAS)
DIR_UKB_GWAS = _abs(_c.DIR_UKB_GWAS)
DIR_RESOURCES = _abs(_c.DIR_RESOURCES)
DIR_TOOLS = _abs(_c.DIR_TOOLS)
DIR_META = _abs(_c.DIR_META)
DIR_PRS = _abs(_c.DIR_PRS)
DIR_CAO = _abs(_c.DIR_CAO)
DIR_RECUR = _abs(_c.DIR_RECUR)
DIR_UMOD = _abs(_c.DIR_UMOD)
DIR_SLC = _abs(_c.DIR_SLC)
DIR_FUMA = _abs(_c.DIR_FUMA)
DIR_AOU_RES = _abs(_c.DIR_AOU_RES)
DIR_UKB_RES = _abs(_c.DIR_UKB_RES)
DIR_FIGURES = _abs(_c.DIR_FIGURES)
