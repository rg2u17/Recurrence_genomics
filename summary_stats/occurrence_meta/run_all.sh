#!/bin/bash
# =============================================================================
# run_all.sh -- occurrence meta-analysis in run order.
# FUMA jobs are submitted by hand at the marked points; their result folders go in DIR_FUMA as
# FUMA_job<ID> (SNP2GENE) and FUMA_gene2func<ID> (GENE2FUNC). Set the job numbers below.
# Run from this folder: bash run_all.sh
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
. ./config_local.sh
PYTHON=${PYTHON:-python3}                 # needs numpy and h5py
IVW_JOB=${IVW_JOB:-790327}                # SNP2GENE: primary IVW + LDSC
G2F_JOB=${G2F_JOB:-790496}                # GENE2FUNC: mapped genes of IVW_JOB
MRMEGA_JOB=${MRMEGA_JOB:-790545}          # SNP2GENE: MR-MEGA on LDSC-corrected inputs (sensitivity)

# ---- harmonise, LD scores, LDSC intercepts ----
Rscript 01_harmonise.R
"$PYTHON" -I 02_ld_scores_1kg.py "$DIR_RESOURCES/ref_1kg" "$DIR_META/ldsc"
Rscript 03_ldsc_intercepts.R

# ---- meta-analyses: lambda GC (S1, S3), LDSC (S2), primary IVW + LDSC, leave-target-out ----
bash 04_mrmega_lambda_gc.sh
Rscript 05_ivw_lambda_gc.R
Rscript 06_meta_ldsc_gc.R
Rscript 07_primary_ivw_ldsc.R
GC=ldsc Rscript 08_leaveout_metas.R
GC=lambda Rscript 08_leaveout_metas.R
Rscript 09_sensitivity_occurrence.R
Rscript 10_manhattan_primary.R

# ---- FUMA (by hand): SNP2GENE on DIR_META/fuma/new_meta_ivw_ldsc_fuma_grch38_6col.txt.gz (input build
# GRCh38) -> DIR_FUMA/FUMA_job$IVW_JOB; GENE2FUNC on its mapped genes -> DIR_FUMA/FUMA_gene2func$G2F_JOB.
# 13_manhattan_fuma_style.R also reads DIR_FUMA/FUMA_job783288 and FUMA_job786559, the jobs whose
# locus numbers the hand relabels refer to.
JOB=FUMA_job$IVW_JOB Rscript 11_loci_table.R
IVW_MODE=percohort Rscript 12_ivw_vs_mrmega_scatter.R
IVW_MODE=final Rscript 12_ivw_vs_mrmega_scatter.R
JOB=FUMA_job$IVW_JOB Rscript 13_manhattan_fuma_style.R
S2G_JOB=$IVW_JOB G2F_JOB=$G2F_JOB Rscript 14_fuma_results.R
S2G_JOB=$IVW_JOB Rscript 15_magma_genesets_table.R
JOB=$IVW_JOB Rscript 16_fuma_loci_table.R

# ---- MR-MEGA sensitivity loci ----
Rscript 17_fuma_mrmega_ldsc.R
# FUMA (by hand): SNP2GENE on DIR_META/fuma/new_meta_mrmega_ldsc_fuma_grch38_6col.txt.gz -> DIR_FUMA/FUMA_job$MRMEGA_JOB
MRMEGA_JOB=$MRMEGA_JOB IVW_JOB=$IVW_JOB Rscript 18_mrmega_fuma_loci_het.R
Rscript 19_mrmega_het_table.R

# ---- leave-AoU-out MR-MEGA (sensitivity) ----
bash 20_mrmega_leaveout_aou.sh
Rscript 21_fuma_leaveout_aou.R
# FUMA (by hand): SNP2GENE on DIR_META/leaveout/aou/mrmega/mrmega_xaou_fuma_grch38_6col.txt.gz
