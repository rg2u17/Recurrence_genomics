#!/bin/bash
# Scores UK Biobank with the Updated MA, UK Biobank left out (LDSC-corrected):
#   ldp  LDpred2-auto, EUR (06_fit_ldpred2_newma_xukb_rap.R)      -> LDpred2_newMA_xUKB_EUR_score
#   csx  PRS-CSx META, all ancestries (summary_stats/prs_weights) -> PRSCSx_newMA_xUKB_score
# Both weight files are CHR POS A1 A0 BETA on GRCh38 and are matched to the bfile by chromosome, position and
# the two alleles in either order (as 05_score_ldpred2_rap.sh), so the bfile's ID convention does not matter.
# In : ldpred2_newma_xukb_ldsc_eur_weights.txt, prscsx_newma_xukb_ldsc_meta.txt (working directory, else
#      downloaded from the RAP project), the genome-wide GRCh38 bfile used by 05_score_ldpred2_rap.sh (GENO)
# Out: one .sscore per score (one score per participant, no phenotype), uploaded to the project; download
#      them into the working directory of 09_lowrisk_replication.R
# Run: on the UK Biobank RAP, GENO=<bfile stem> bash 07_score_newma_xukb_rap.sh (SOURCES="ldp" or "csx" for one)
set -euo pipefail
GENO=${GENO:-ukb_wgs_merged}
SOURCES=${SOURCES:-"ldp csx"}
for e in bed bim fam; do [[ -f "${GENO}.${e}" ]] || { echo "${GENO}.${e} not found" >&2; exit 1; }; done

for SRC in $SOURCES; do
  case "$SRC" in
    ldp) W=ldpred2_newma_xukb_ldsc_eur_weights.txt; OUT=LDpred2_newMA_xUKB_EUR_score ;;
    csx) W=prscsx_newma_xukb_ldsc_meta.txt;         OUT=PRSCSx_newMA_xUKB_score ;;
    *)   echo "unknown source $SRC (ldp or csx)" >&2; exit 1 ;;
  esac
  [[ -f "$W" ]] || dx download "$W"
  echo "== ${SRC}: ${W} -> ${OUT}"

  # CHR POS A1 A0 BETA  x  bim (chr id cm pos a1 a2)  ->  ID A1 BETA
  awk 'function key(c, p, a, b) { sub(/^chr/, "", c); return c ":" p ":" (a < b ? a ":" b : b ":" a) }
       BEGIN { OFS = "\t" }
       NR == FNR { if (FNR > 1) w[key($1, $2, toupper($3), toupper($4))] = toupper($3) OFS $5; next }
       { k = key($1, $4, toupper($5), toupper($6)); if (k in w) { print $2, w[k]; delete w[k] } }' \
      "$W" "${GENO}.bim" > "weights_ukb_ids_${SRC}.txt"

  n_w=$(( $(wc -l < "$W") - 1 )); n_m=$(wc -l < "weights_ukb_ids_${SRC}.txt")
  echo "matched ${n_m} of ${n_w} variants to ${GENO}.bim"
  if (( n_m * 100 < n_w * 80 )); then
    echo "under 80% matched -- check the bfile is GRCh38 and its chromosome codes" >&2; exit 1
  fi

  if command -v plink2 > /dev/null; then
    plink2 --bfile "$GENO" --score "weights_ukb_ids_${SRC}.txt" 1 2 3 cols=+scoresums --out "$OUT"
    RES="${OUT}.sscore"
  else
    plink --bfile "$GENO" --score "weights_ukb_ids_${SRC}.txt" 1 2 3 sum --out "$OUT"
    RES="${OUT}.profile"
  fi
  echo "wrote ${RES}: $(( $(wc -l < "$RES") - 1 )) participants"
  dx upload "$RES" --brief > /dev/null && echo "uploaded ${RES} to the project -- download it into the working directory of the R steps"
done
