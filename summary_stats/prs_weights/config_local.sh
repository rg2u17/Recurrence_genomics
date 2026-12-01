# Paths for prs_weights/ shell steps: the shared summary_stats paths (../config.sh) made absolute (relative
# paths are taken from summary_stats/, so every folder shares one KSD_WORK), plus tool locations.
# Source from this folder: . ./config_local.sh
. ../config.sh
_abs() { case "$1" in /*) printf '%s' "$1" ;; *) printf '%s/%s' "$(cd .. && pwd)" "$1" ;; esac; }
for _v in KSD_WORK DIR_SUMSTATS DIR_AOU_GWAS DIR_UKB_GWAS DIR_RESOURCES DIR_TOOLS DIR_META DIR_PRS DIR_CAO \
          DIR_RECUR DIR_UMOD DIR_SLC DIR_FUMA DIR_AOU_RES DIR_UKB_RES DIR_FIGURES; do
  eval "$_v=\$(_abs \"\${$_v}\")"
done
PRSCSX=${PRSCSX:-$DIR_TOOLS/PRScsx/PRScsx.py}                # PRS-CSx checkout (commit bdf5f30 + PRScsx_numpy24_fix.patch)
PRSCSX_PYTHON=${PRSCSX_PYTHON:-$DIR_TOOLS/venv/bin/python}   # Python with numpy, scipy, h5py
REF_1KG=${REF_1KG:-$DIR_RESOURCES/ref_1kg}                   # PRS-CSx 1000 Genomes LD panels
mkdir -p "$DIR_PRS" "$DIR_CAO"
