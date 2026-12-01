#!/bin/bash
# =============================================================================
# 20_mrmega_leaveout_aou.sh -- sensitivity analysis: MR-MEGA trans-ethnic meta-regression of the
# leave-AoU-out cohorts (leaveout/aou/cohorts.txt from 08_leaveout_metas.R, GC = lambda), for FUMA.
# Same options as 04_mrmega_lambda_gc.sh except the number of axes:
#   --qt          inputs carry BETA (log-odds) + SE
#   --gc --gco    genomic control on each input and on the output
#   --pc 2        two axes of genetic variation. MR-MEGA tests a marker only when it is in >= pc + 3
#                 cohorts, so --pc 2 tests markers in more cohort subsets than --pc 3 and still
#                 separates EUR / EAS / AFR / AMR.
# Output: DIR_META/leaveout/aou/mrmega/mrmega_xaou.result (+ .log: cohort MDS coordinates)
# Run from this folder: bash 20_mrmega_leaveout_aou.sh; then Rscript 21_fuma_leaveout_aou.R
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
. ./config_local.sh
cd "$DIR_META"
PCS=${PCS:-2}
OUT=leaveout/aou/mrmega
mkdir -p "$OUT"
sed "s#^#$PWD/harmonised/#; s#\$#.txt.gz#" leaveout/aou/cohorts.txt > "$OUT/input_list.in"
n=$(wc -l < "$OUT/input_list.in" | tr -d ' ')
echo "cohorts ($n):"; sed 's#.*/##' "$OUT/input_list.in"
grep -q aou_ "$OUT/input_list.in" && { echo "an AoU cohort is in the leave-AoU-out list" >&2; exit 1; }
(( n >= PCS + 3 )) || { echo "MR-MEGA --pc $PCS needs >= $((PCS + 3)) cohorts per marker; have $n cohorts" >&2; exit 1; }
# MR-MEGA splits the list on whitespace: no spaces in paths
grep -q " " "$OUT/input_list.in" && { echo "paths contain spaces -- MR-MEGA cannot read them";
  mkdir -p /tmp/new_meta_inputs_xaou; while read -r f; do ln -sf "$f" "/tmp/new_meta_inputs_xaou/$(basename "$f")"; done < "$OUT/input_list.in";
  ls /tmp/new_meta_inputs_xaou/*.txt.gz > "$OUT/input_list.in"; echo "(symlinked inputs to /tmp/new_meta_inputs_xaou)"; }
"$MRMEGA" -i "$OUT/input_list.in" --qt --gc --gco --pc "$PCS" -o "$OUT/mrmega_xaou"
echo "MR-MEGA done: $(($(wc -l < "$OUT/mrmega_xaou.result") - 1)) markers"
grep -iA8 "PCs" "$OUT/mrmega_xaou.log" | head -12 || true
grep "GCO Lambda" "$OUT/mrmega_xaou.log" || true
