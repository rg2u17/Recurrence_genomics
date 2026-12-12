#!/bin/bash
# Scores UK Biobank with the LDpred2-auto weights from 03 / 04, one score per weight set: eur = AoU European,
# afr / amr / eas = AoU ancestry-specific (1000 Genomes LD), ukb = UK Biobank European (in-sample).
# Weights are matched to the bfile by chromosome, GRCh38 position and the two alleles in either order, so the
# bfile's variant-ID convention does not matter. Score = SUM(weight x effect-allele dosage) per participant.
# In : ldpred2_aou_{eur,afr,amr,eas}_weights.txt, ldpred2_ukb_eur_weights.txt (working directory, else
#      downloaded from the RAP project),
#      the genome-wide GRCh38 bfile used for the C+T profiles (GENO)
# Out: LDpred2_AoU_{EUR,AFR,AMR,EAS}_score.sscore, LDpred2_UKB_EUR_score.sscore (.profile with PLINK 1.9),
#      uploaded to the current project folder (dx pwd); dx download them into the working directory of
#      06_ct_evaluation.Rmd and recurrence_models/04_prognostic_accuracy_with_prs.Rmd
# Run: on the UK Biobank RAP, GENO=<bfile stem> bash 05_score_ldpred2_rap.sh
set -euo pipefail
GENO=${GENO:-ukb_wgs_merged}                     # the bfile behind the C+T profiles
SOURCES=${SOURCES:-"eur afr amr eas ukb"}
for e in bed bim fam; do [[ -f "${GENO}.${e}" ]] || { echo "${GENO}.${e} not found" >&2; exit 1; }; done

for SRC in $SOURCES; do
  case "$SRC" in
    ukb) W=ldpred2_ukb_eur_weights.txt; OUT=LDpred2_UKB_EUR_score ;;   # in-sample in UK Biobank
    *)   W=ldpred2_aou_${SRC}_weights.txt; OUT=LDpred2_AoU_$(echo "$SRC" | tr '[:lower:]' '[:upper:]')_score ;;
  esac
  [[ -f "$W" ]] || dx download "$W"
  echo "== ${SRC}: ${W} -> ${OUT}"

  # CHR POS A1 A0 BETA  x  bim (chr id cm pos a1 a2)  ->  ID A1 BETA
  awk 'function key(c, p, a, b) { sub(/^chr/, "", c); return c ":" p ":" (a < b ? a ":" b : b ":" a) }
       BEGIN { OFS = "\t" }
       NR == FNR { if (FNR > 1) w[key($1, $2, $3, $4)] = $3 OFS $5; next }
       { k = key($1, $4, $5, $6); if (k in w) { print $2, w[k]; delete w[k] } }' \
      "$W" "${GENO}.bim" > "ldpred2_weights_ukb_ids_${SRC}.txt"

  n_w=$(( $(wc -l < "$W") - 1 )); n_m=$(wc -l < "ldpred2_weights_ukb_ids_${SRC}.txt")
  echo "matched ${n_m} of ${n_w} LDpred2 variants to ${GENO}.bim"
  if (( n_m * 100 < n_w * 80 )); then
    echo "under 80% matched -- check the bfile is GRCh38 and its chromosome codes" >&2; exit 1
  fi

  if command -v plink2 > /dev/null; then
    plink2 --bfile "$GENO" --score "ldpred2_weights_ukb_ids_${SRC}.txt" 1 2 3 cols=+scoresums --out "$OUT"
    RES="${OUT}.sscore"
  else                                           # PLINK 1.9: `sum` -> SCORESUM
    plink --bfile "$GENO" --score "ldpred2_weights_ukb_ids_${SRC}.txt" 1 2 3 sum --out "$OUT"
    RES="${OUT}.profile"
  fi
  echo "wrote ${RES}: $(( $(wc -l < "$RES") - 1 )) participants"
  dx upload "$RES" --brief > /dev/null && echo "uploaded ${RES} to the project -- download it into the working directory of the R steps"
done
