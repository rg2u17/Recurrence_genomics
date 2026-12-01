#!/bin/bash
# =============================================================================
# 04_run_prscsx_grid.sh -- PRS-CSx for the UKB-EUR and Cao scores
# -----------------------------------------------------------------------------
#   RUN=ukb_eur  UKB WGS EUR alone (one population: PRS-CSx reduces to PRS-CS), EUR 1000G LD
#   RUN=cao_ckb  Cao replication inputs: FinnGen R8 EUR + BBJ/CKB EAS, --meta=True (IVW-combined posterior)
# phi = auto, seed 1, 1000 Genomes LD panels ($REF_1KG) and HapMap3 bim from DIR_CAO/prscsx_input.
# Output (DIR_PRS): prscsx/<RUN>/out/<RUN>_{EUR,META}_pst_eff_a1_b0.5_phiauto_chr<N>.txt
# Run from this folder: RUN=ukb_eur JOBS=8 bash 04_run_prscsx_grid.sh   (resumes: finished chromosomes are skipped)
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
. ./config_local.sh
cd "$DIR_PRS"
RUN=${RUN:?set RUN=ukb_eur or RUN=cao_ckb}; JOBS=${JOBS:-8}
C=$DIR_CAO
if [[ "$RUN" == "ukb_eur" ]]; then
  D=prscsx/ukb_eur; SST=$D/input_eur.txt; POP=EUR
  NG=$(awk 'NR>1{print $3}' $D/inputs_info.tsv); META=""; PAT="_EUR_"
elif [[ "$RUN" == "cao_ckb" ]]; then   # EAS = BBJ + CKB, as Cao
  D=prscsx/cao_ckb; SST=$C/prscsx_input/eur_finngen_r8.txt,$C/prscsx_input/eas_bbj_ckb.txt; POP=EUR,EAS
  NG=$(awk 'NR>1{printf "%s%s", (n++?",":""), $3}' prscsx/cao_ckb_inputs_info.tsv); META="--meta=True"; PAT="_META_"
else
  echo "RUN must be ukb_eur or cao_ckb" >&2; exit 1
fi
OUT=$D/out; mkdir -p "$OUT" logs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONUNBUFFERED=1
echo "$(date '+%H:%M:%S') PRS-CSx $RUN | pops $POP | N $NG | $JOBS jobs"
run_chr() {
  c=$1
  ls "$OUT"/*${PAT}*chr${c}.txt > /dev/null 2>&1 && { echo "chr$c already done"; return 0; }
  "$PRSCSX_PYTHON" "$PRSCSX" --ref_dir="$REF_1KG" --bim_prefix="$C/prscsx_input/hm3_all" \
    --sst_file="$SST" --n_gwas="$NG" --pop="$POP" --chrom=$c $META --seed=1 \
    --out_dir="$OUT" --out_name="$RUN" > "logs/prscsx_${RUN}_chr${c}.log" 2>&1 \
    && echo "$(date '+%H:%M:%S') chr$c done" || echo "$(date '+%H:%M:%S') chr$c FAILED (logs/prscsx_${RUN}_chr${c}.log)"
}
export -f run_chr; export OUT SST NG POP C RUN META PAT PRSCSX PRSCSX_PYTHON REF_1KG
printf "%s\n" $(seq 1 22) | xargs -P "$JOBS" -I{} bash -c 'run_chr {}'
echo "$(date '+%H:%M:%S') finished: $(ls "$OUT"/*${PAT}*.txt 2>/dev/null | wc -l | tr -d ' ') of 22 chromosomes"
