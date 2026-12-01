#!/bin/bash
# C+T (clumping and thresholding) scoring of UK Biobank with PLINK 1.9, on the UK Biobank RAP.
# In : the genome-wide UK Biobank bfile (GENO) and, per weight set, the PLINK-ready weights
#      (<set>_ksd_for_prs.txt), SNP p-value file (<set>_ksd_SNP.pvalue) and range list (<set>_range_list)
#      written by the weight-preparation chunks of 02_ct_evaluation.Rmd.
# Out: <PREFIX>_score_{250,500}kb.<p>.profile for every p-value threshold, in the working directory; copy
#      them to the working directory of 02_ct_evaluation.Rmd.
# Run: in a working directory holding the weight files, GENO=<bfile stem> bash 01_ct_plink.sh [aou_eur] [ukb_eur]
set -euo pipefail
GENO=${GENO:-ukb_wgs_merged}      # the genome-wide bfile behind every C+T profile
SETS=${*:-"aou_eur ukb_eur"}

for SET in $SETS; do
  case "$SET" in
    aou_eur) W=aou_v9_eur_ksd_for_prs.txt; PV=aou_v9_eur_ksd_SNP.pvalue; RL=aou_v9_eur_range_list
             CL=aou_eur; OUT=AoU_EUR_score ;;    # All of Us European occurrence GWAS
    ukb_eur) W=ukb_eur_ksd_for_prs.txt;    PV=ukb_eur_ksd_SNP.pvalue;    RL=ukb_eur_range_list
             CL=ukb_eur; OUT=UKB_EUR_score ;;    # UK Biobank European occurrence GWAS (in-sample)
    *) echo "unknown weight set ${SET} (aou_eur or ukb_eur)" >&2; exit 1 ;;
  esac
  # PLINK 1.9 --score without `sum` writes SCORE as the per-allele mean, the column 02_ct_evaluation.Rmd reads
  for kb in 250 500; do
    plink --bfile ${GENO} --clump ${W} --clump-p1 1 --clump-r2 0.1 --clump-kb ${kb} \
          --clump-snp-field SNP --clump-field P --out ${CL}_${kb}kb
    awk 'NR!=1 && NF>0 {print $3}' ${CL}_${kb}kb.clumped > ${CL}_${kb}kb.valid.snp
    plink --bfile ${GENO} --score ${W} 1 2 4 header \
          --q-score-range ${RL} ${PV} --extract ${CL}_${kb}kb.valid.snp \
          --out ${OUT}_${kb}kb
  done
done
