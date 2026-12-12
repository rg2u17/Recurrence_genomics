#!/bin/bash
# KSD vs no-KSD GWAS in UK Biobank (European ancestry) on the WGS BGEN files, one chromosome at a time, on the
# UK Biobank RAP. Same model and filters as the All of Us occurrence GWAS (aou/notebooks/04_ksd_gwas.ipynb):
# plink2 --glm logistic regression with Firth fallback, adjusted for age at recruitment, sex and PCs 1-10,
# variants filtered within the analysed samples (--geno 0.05, --maf 0.01, --mac 20, --hwe 1e-6).
# In : pheno_allsf_nsf.txt (FID, IID, pheno 1 = KSD / 0 = no KSD, covariates; see ukb/README.md), KEEP (the
#      European-ancestry participants, FID IID), and the DRAGEN WGS BGEN + .sample file per chromosome
#      (ukb24309_c{CHR}_b0_v1, in the project's mounted DRAGEN BGEN folder; override with BGEN_DIR / BGEN_PREFIX).
#      PHENO, KEEP and THREADS (default: all cores) can also be set in the environment.
# Out: ukb_chr{CHR}.pheno.glm.logistic.hybrid (+ .log) in the working directory, combined by 02_combine_chromosomes.R.
# Run: bash 01_ksd_gwas_plink2.sh [first chr] [last chr]
set -euo pipefail
BGEN_DIR=${BGEN_DIR:-"/mnt/project/Bulk/DRAGEN WGS/DRAGEN population level WGS variants, BGEN format [500k release]"}
BGEN_PREFIX=${BGEN_PREFIX:-"ukb24309_c{CHR}_b0_v1"}
PHENO=${PHENO:-pheno_allsf_nsf.txt}
KEEP=${KEEP:-ukb_eur_keep.txt}
THREADS=${THREADS:-$(nproc)}
MAF=0.01; GENO=0.05; MAC=20; HWE=1e-6
COVARS="age_at_recruitment,sex"
for i in $(seq 1 10); do COVARS+=",genetic_principal_components_array_${i}"; done

for chr in $(seq "${1:-1}" "${2:-22}"); do
  f="${BGEN_DIR}/${BGEN_PREFIX//\{CHR\}/${chr}}"
  plink2 --bgen "${f}.bgen" ref-first \
    --sample "${f}.sample" \
    --keep "${KEEP}" \
    --pheno "${PHENO}" --pheno-name pheno --1 \
    --covar "${PHENO}" --covar-name "${COVARS}" \
    --covar-variance-standardize \
    --geno "${GENO}" --maf "${MAF}" --mac "${MAC}" --hwe "${HWE}" \
    --glm firth-fallback cols=+a1freq \
    --threads "${THREADS}" \
    --out "ukb_chr${chr}"
done
