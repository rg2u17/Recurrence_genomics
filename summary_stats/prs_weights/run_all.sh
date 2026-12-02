#!/bin/bash
# =============================================================================
# run_all.sh -- PRS weight files in run order.
# Needs occurrence_meta/ up to 08_leaveout_metas.R (both GC settings): DIR_META/harmonised/,
# leaveout_ldsc/ and leaveout/. PRS-CSx steps resume finished chromosomes.
# Run from this folder: bash run_all.sh
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
JOBS=${JOBS:-8}

# ---- reference panel used by recurrence_gwas/ ----
Rscript 00_download_references.R

# ---- Cao et al. 2025 replication: PRS-CSx inputs (also the HapMap3 bim for every PRS-CSx run), C+T ----
Rscript 01_prepare_cao_sumstats.R
Rscript 02_cao_clump_plink.R

# ---- UKB-EUR PRS-CS, Cao PRS-CSx, Cao LDpred2 input ----
Rscript 03_grid_inputs.R
RUN=ukb_eur JOBS=$JOBS bash 04_run_prscsx_grid.sh
RUN=cao_ckb JOBS=$JOBS bash 04_run_prscsx_grid.sh
Rscript 05_prscsx_grid_weights.R

# ---- new MA (leave-target-out, LDSC-corrected): PRS-CSx, C+T and LDpred2 inputs ----
Rscript 06_prscsx_newma_inputs.R
TARGET=aou JOBS=$JOBS bash 07_run_prscsx_newma.sh
TARGET=ukb JOBS=$JOBS bash 07_run_prscsx_newma.sh
TARGET=aou Rscript 08_prscsx_newma_weights.R
TARGET=ukb Rscript 08_prscsx_newma_weights.R
Rscript 09_prscsx_pop_weights.R
Rscript 10_upload_newma_aou.R
Rscript 11_upload_newma_aou_anc.R
Rscript 12_upload_newma_ukb.R
