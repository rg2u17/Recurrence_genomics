# Paths for locus_followup/ shell steps: the shared summary_stats paths (../../config.sh) made absolute (relative
# paths are taken from summary_stats/; the R config takes them from locus_followup/, so use an absolute KSD_WORK).
# Source from a subfolder (umod/, slc30a10/): . ../config_local.sh
. ../../config.sh
_abs() { case "$1" in /*) printf '%s' "$1" ;; *) printf '%s/%s' "$(cd ../.. && pwd)" "$1" ;; esac; }
for _v in KSD_WORK DIR_SUMSTATS DIR_AOU_GWAS DIR_UKB_GWAS DIR_RESOURCES DIR_TOOLS DIR_META DIR_PRS DIR_CAO \
          DIR_RECUR DIR_UMOD DIR_SLC DIR_FUMA DIR_AOU_RES DIR_UKB_RES DIR_FIGURES; do
  eval "$_v=\$(_abs \"\${$_v}\")"
done
