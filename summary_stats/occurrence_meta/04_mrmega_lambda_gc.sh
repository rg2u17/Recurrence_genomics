#!/bin/bash
# =============================================================================
# 04_mrmega_lambda_gc.sh -- sensitivity analysis S3: MR-MEGA trans-ethnic meta-regression of the
# harmonised cohorts with lambda genomic control on the inputs and the output.
#   --qt          inputs carry BETA (log-odds) + SE
#   --gc --gco    genomic control on each input and on the output (opt-in in MR-MEGA)
#   --pc 3        three axes of genetic variation; needs >= 5 cohorts
# MR-MEGA v0.2 binary: $MRMEGA (default $DIR_TOOLS/mrmega_src/MR-MEGA).
# Output: DIR_META/mrmega/mrmega_primary.result (+ .log: cohort MDS coordinates)
# Run from this folder: bash 04_mrmega_lambda_gc.sh
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
. ./config_local.sh
cd "$DIR_META"
PCS=${PCS:-3}
mkdir -p mrmega
ls "$PWD"/harmonised/*.txt.gz | grep -v rsid_map > mrmega/input_list.in
n=$(wc -l < mrmega/input_list.in | tr -d ' ')
echo "cohorts ($n):"; sed 's#.*/##' mrmega/input_list.in
(( n >= PCS + 2 )) || { echo "MR-MEGA --pc $PCS needs >= $((PCS + 2)) cohorts; have $n" >&2; exit 1; }
(( n == 9 )) || echo "*** expected 9 cohorts (FinnGen, UKB, BBJ + 6 AoU) -- running with $n"
# MR-MEGA reads plain or gzipped files, but splits the list on whitespace: no spaces in paths
grep -q " " mrmega/input_list.in && { echo "paths contain spaces -- MR-MEGA cannot read them" >&2;
  mkdir -p /tmp/new_meta_inputs; while read -r f; do ln -sf "$f" "/tmp/new_meta_inputs/$(basename "$f")"; done < mrmega/input_list.in;
  ls /tmp/new_meta_inputs/*.txt.gz > mrmega/input_list.in; echo "(symlinked inputs to /tmp/new_meta_inputs)"; }
"$MRMEGA" -i mrmega/input_list.in --qt --gc --gco --pc "$PCS" -o mrmega/mrmega_primary
echo "MR-MEGA done: $(($(wc -l < mrmega/mrmega_primary.result) - 1)) markers"
grep -iA12 "PCs" mrmega/mrmega_primary.log | head -16 || true
