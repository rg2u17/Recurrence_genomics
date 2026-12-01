#!/bin/bash
# =============================================================================
# 07_run_prscsx_newma.sh -- new-MA PRS-CSx, all ancestries, leave-target-out (LDSC-corrected metas)
# -----------------------------------------------------------------------------
# Every ancestry in prscsx_ldsc/<TARGET>/inputs_info.tsv goes in together (EUR, EAS, AFR, AMR; +SAS for
# UKB when it has enough cases), with 1000 Genomes LD ($REF_1KG), phi = auto, and --meta=True: the
# population-specific posteriors are combined by IVW, so no weights are tuned in the target.
# One job per chromosome; PRS-CSx's default MCMC is 1000 x (number of populations) iterations.
# Output (DIR_PRS): prscsx_ldsc/<TARGET>/out/newma_x<TARGET>_META_pst_eff_a1_b0.5_phiauto_chr<N>.txt
# Run from this folder: TARGET=aou JOBS=8 bash 07_run_prscsx_newma.sh   (then TARGET=ukb; resumes finished chromosomes)
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
. ./config_local.sh
cd "$DIR_PRS"
TARGET=${TARGET:-aou}; JOBS=${JOBS:-8}
C=$DIR_CAO
PX=prscsx_ldsc; TAG=${PX#prscsx}
D=$PX/$TARGET; OUT=$D/out; mkdir -p "$OUT" logs
SST=$(awk -v d="$D" 'NR>1{printf "%s%s/%s", (n++?",":""), d, $2}' "$D/inputs_info.tsv")
NG=$(awk 'NR>1{printf "%s%s", (n++?",":""), $3}' "$D/inputs_info.tsv")
POP=$(awk 'NR>1{printf "%s%s", (n++?",":""), $1}' "$D/inputs_info.tsv")
for p in ${POP//,/ }; do lp=$(echo "$p" | tr 'A-Z' 'a-z'); [[ -d "$REF_1KG/ldblk_1kg_$lp" ]] || { echo "missing 1000G LD panel for $p ($REF_1KG/ldblk_1kg_$lp)" >&2; exit 1; }; done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONUNBUFFERED=1
echo "$(date '+%H:%M:%S') PRS-CSx new MA ($PX), target $TARGET left out | pops $POP | N $NG | $JOBS jobs"
run_chr() {
  c=$1
  ls "$OUT"/*_META_*chr${c}.txt > /dev/null 2>&1 && { echo "chr$c already done"; return 0; }
  "$PRSCSX_PYTHON" "$PRSCSX" --ref_dir="$REF_1KG" --bim_prefix="$C/prscsx_input/hm3_all" \
    --sst_file="$SST" --n_gwas="$NG" --pop="$POP" --chrom=$c --meta=True --seed=1 \
    --out_dir="$OUT" --out_name="newma_x$TARGET" > "logs/prscsx_newma${TAG}_${TARGET}_chr${c}.log" 2>&1 \
    && echo "$(date '+%H:%M:%S') chr$c done" || echo "$(date '+%H:%M:%S') chr$c FAILED (logs/prscsx_newma${TAG}_${TARGET}_chr${c}.log)"
}
export -f run_chr; export OUT SST NG POP C TARGET TAG PRSCSX PRSCSX_PYTHON REF_1KG
printf "%s\n" $(seq 1 22) | xargs -P "$JOBS" -I{} bash -c 'run_chr {}'
echo "$(date '+%H:%M:%S') finished: $(ls "$OUT"/*_META_*.txt 2>/dev/null | wc -l | tr -d ' ') of 22 chromosomes"
