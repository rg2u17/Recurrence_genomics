# PRS weights

This folder builds the polygenic score weight files that are scored in All of Us (`aou/notebooks/05_prs_ct_build`, `08_ldpred2_weights`, `09_prs_case_control`) and UK Biobank (`ukb/prs/`). It uses GWAS summary statistics only and runs on a local machine; the weight files are then uploaded to the All of Us workspace bucket and the UK Biobank RAP.

## Scores

- **New meta-analysis, leave-target-out.** The leave-target-out metas come from `../occurrence_meta/08_leaveout_metas.R` with `GC=ldsc`.
  - Each target gets a meta-analysis without its own cohorts, so no score is evaluated in sample:
    - All of Us: FinnGen R12, UKB, BBJ, CKB and MVP;
    - UK Biobank: FinnGen R12, BBJ, CKB, All of Us and MVP.
  - Weights come from the IVW metas. MR-MEGA has no per-variant effect, so it is not used for weights.
  - **C+T:** the all-ancestry leave-out IVW (`newma_xaou_ldsc_ivw_38.txt.gz`). Clumping and thresholding run in the AoU notebook.
  - **LDpred2-auto:** the EUR leave-out IVW with an effective N, fitted with the EUR HapMap3 LD reference. For All of Us, the EAS, AFR and AMR leave-out IVW metas are also fitted, each with 1000 Genomes LD of the same ancestry (`08_ldpred2_weights` Part E).
  - **PRS-CSx:** the per-ancestry leave-out IVW metas (each ancestry with ≥ 1,000 cases), 1000 Genomes LD, `phi` auto and `--meta=True`. Both the IVW-combined posterior and each population's posterior are written; `09_prs_case_control` combines the population posteriors with weights learned in its training set.
- **Cao et al. 2025 replication.**
  - **PRS-CSx:** FinnGen R8 (EUR) and an IVW meta of BBJ + CKB (EAS, genomic control on each), as Cao.
  - **C+T:** Cao's published trans-ancestry meta (Zenodo 14790324), clumped with PLINK on the 1000G EAS panel (r² 0.1, 250 kb). That meta contains UK Biobank, so it is scored in All of Us only. The AoU key `ext_cao_ct_p1e6` is the p < 1e-6 file.
  - **LDpred2-auto:** an input built from the same Zenodo meta, with the effective N estimated from the data.
- **UK Biobank EUR PRS-CS:** PRS-CSx with one population, run on the UK Biobank WGS GWAS.

## Before you start

- Complete the one-off set-up in `../README.md`, including PLINK 1.9 and the patched PRS-CSx checkout.
- Run `../occurrence_meta/` up to `08_leaveout_metas.R` (both `GC` settings): `DIR_META/harmonised/`, `leaveout_ldsc/` and `leaveout/` must exist.
- Run every script from this folder. `config_local.R` / `config_local.sh` read the shared `../config.R` / `../config.sh` and make the paths absolute.
- Each step works in one folder:
  - the Cao steps in `DIR_CAO` (`prscsx_input/`, `ct_plink/`);
  - the other steps in `DIR_PRS` (`prscsx/`, `prscsx_ldsc/`, `upload_aou/`, `upload_aou_ldsc/`, `upload_aou_ldsc_anc/`, `upload_ukb_ldsc/`, `logs/`).

### Prepared inputs

| Location | Content | Source |
|---|---|---|
| `DIR_SUMSTATS/finngen_R8_N14_CALCUKIDUR.gz` | FinnGen R8, endpoint N14_CALCUKIDUR | FinnGen public results, https://www.finngen.fi/en/access_results |
| `DIR_SUMSTATS/hum0197.v3.BBJ.Uro.v1.zip` | BioBank Japan urolithiasis | https://humandbs.dbcls.jp/en/hum0197-v3 |
| `DIR_SUMSTATS/n20.tsv` | China Kadoorie Biobank N20 (decrypted) | CKB, on application (https://www.ckbiobank.org); **may not be redistributed** |
| `DIR_SUMSTATS/cao2025_trans_metal_zenodo14790324.txt.gz` | Cao et al. 2025 trans-ancestry METAL meta | https://zenodo.org/records/14790324 |
| `DIR_RESOURCES/ref_1kg/` | PRS-CSx 1000G LD panels `ldblk_1kg_{eur,eas,afr,amr}` and `snpinfo_mult_1kg_hm3` | https://github.com/getian107/PRScsx |
| `DIR_RESOURCES/ref_1kg_eas_full/g1000_eas.{bed,bim,fam}` | Full 1000 Genomes phase 3 EAS panel | MAGMA auxiliary files, https://cncr.nl/research/magma/ |
| `DIR_META/harmonised/`, `leaveout_ldsc/`, `leaveout/` | Harmonised cohorts and leave-out metas | `../occurrence_meta/` |

Everything built with CKB may not be redistributed without CKB's permission. That covers:
- the BBJ + CKB EAS input, the Cao PRS-CSx weights and every EAS population posterior;
- the leave-out metas and all new-MA weights.

## Steps

`bash run_all.sh` runs Steps 1–8 in order (`JOBS`, default 8, sets the PRS-CSx parallel jobs). The steps below are the same commands, one at a time, from `summary_stats/prs_weights/`.

### Step 1. Download the 1000 Genomes genotype panel (`00_download_references.R`)

bigsnpr 1000G phase 3 panel, the LD reference of the recurrence index-event-bias scripts.
- **Inputs:** none (downloads ~360 MB).
- **Run:**
  ```bash
  cd summary_stats/prs_weights && Rscript 00_download_references.R
  ```
- **Outputs:** `DIR_RESOURCES/ref_1kg_geno/1000G_phase3_common_norel.{bed,bim,fam,fam2,rds,bk}`.

### Step 2. Build the Cao inputs and C+T weights (`01_prepare_cao_sumstats.R`, `02_cao_clump_plink.R`)

Cao PRS-CSx inputs (FinnGen R8; BBJ + CKB IVW) and the HapMap3 pseudo-bim used by every PRS-CSx run; then Cao C+T weights from the Zenodo meta.
- **Inputs:** FinnGen R8, BBJ, CKB and the Zenodo meta in `DIR_SUMSTATS`; `DIR_RESOURCES/ref_1kg/snpinfo_mult_1kg_hm3`; `DIR_RESOURCES/ref_1kg_eas_full/g1000_eas`; `PLINK`.
- **Run:**
  ```bash
  Rscript 01_prepare_cao_sumstats.R
  Rscript 02_cao_clump_plink.R
  ```
- **Outputs:** `DIR_CAO/prscsx_input/` (`eur_finngen_r8.txt`, `eas_bbj_ckb.txt`, `hm3_all.bim`, `rsid_grch38.txt`, `inputs_info.tsv`); `DIR_CAO/ct_plink/cao_full_eas/ct_cao_full_p<Pt>.txt`, `nb13_ct_cao_full_p<Pt>.txt`, `n_variants.csv`.

### Step 3. Build the grid inputs (`03_grid_inputs.R`)

UKB-EUR PRS-CS input, Cao PRS-CSx effective N, Cao LDpred2 input.
- **Inputs:** `DIR_META/harmonised/` (`ukb_wgs_eur`, `rsid_map`), `DIR_CAO/prscsx_input/hm3_all.bim`, the Zenodo meta.
- **Run:** `Rscript 03_grid_inputs.R`
- **Outputs:** `DIR_PRS/prscsx/ukb_eur/`, `prscsx/cao_ckb_inputs_info.tsv`, `upload_aou/cao2025_meta_ldpred2.txt.gz`.

### Step 4. Run PRS-CSx for the UKB-EUR and Cao scores (`04_run_prscsx_grid.sh`, `05_prscsx_grid_weights.R`)

PRS-CSx, `RUN=ukb_eur` and `RUN=cao_ckb` (chromosomes already finished are skipped when the script runs again); then their weights on GRCh38 + upload manifest.
- **Inputs:** Steps 2–3; `PRSCSX`, `PRSCSX_PYTHON`, `REF_1KG` (default `DIR_RESOURCES/ref_1kg`).
- **Run:**
  ```bash
  RUN=ukb_eur JOBS=8 bash 04_run_prscsx_grid.sh
  RUN=cao_ckb JOBS=8 bash 04_run_prscsx_grid.sh
  Rscript 05_prscsx_grid_weights.R
  ```
- **Outputs:** `DIR_PRS/prscsx/<RUN>/out/`; `upload_aou/prscsx_ukb_eur.txt`, `upload_aou/prscsx_cao_ckb_meta.txt`, `upload_aou/MANIFEST.tsv`.

### Step 5. Build the new-MA PRS-CSx inputs (`06_prscsx_newma_inputs.R`)

New-MA PRS-CSx inputs from the LDSC-corrected leave-out metas.
- **Inputs:** `DIR_META/leaveout_ldsc/`.
- **Run:** `Rscript 06_prscsx_newma_inputs.R`
- **Outputs:** `DIR_PRS/prscsx_ldsc/<target>/input_<anc>.txt`, `inputs_info.tsv`.

### Step 6. Run the new-MA PRS-CSx (`07_run_prscsx_newma.sh`, `08_prscsx_newma_weights.R`)

New-MA PRS-CSx, `TARGET=aou` and `TARGET=ukb`; then their weights on GRCh38.
- **Inputs:** Step 5; `DIR_META/harmonised/rsid_map.txt.gz`.
- **Run:**
  ```bash
  TARGET=aou JOBS=8 bash 07_run_prscsx_newma.sh
  TARGET=ukb JOBS=8 bash 07_run_prscsx_newma.sh
  TARGET=aou Rscript 08_prscsx_newma_weights.R
  TARGET=ukb Rscript 08_prscsx_newma_weights.R
  ```
- **Outputs:** `DIR_PRS/prscsx_ldsc/<target>/out/`; `upload_aou_ldsc/prscsx_newma_xaou_ldsc_meta.txt`, `upload_ukb_ldsc/prscsx_newma_xukb_ldsc_meta.txt`.

### Step 7. Write the population-specific PRS-CSx weights (`09_prscsx_pop_weights.R`)

PRS-CSx population-specific posteriors (Updated MA: EUR, EAS, AFR, AMR; Cao: EUR, EAS) on GRCh38, for the learned and ancestry-matched combinations in `09_prs_case_control`.
- **Inputs:** Steps 4 and 6.
- **Run:** `Rscript 09_prscsx_pop_weights.R`
- **Outputs:** `DIR_PRS/upload_aou_ldsc/prscsx_pop/prscsx_{newma_xaou_ldsc,cao_ckb}_<pop>.txt`, `MANIFEST.tsv`.

### Step 8. Write the upload files (`10_upload_newma_aou.R`, `11_upload_newma_aou_anc.R`, `12_upload_newma_ukb.R`)

AoU C+T source and EUR LDpred2-auto input; AoU LDpred2-auto inputs for the EAS, AFR and AMR parts (`08_ldpred2_weights` Part E); UK Biobank LDpred2-auto input and checksums. The AoU files are also split into 90 MiB parts for the workbench upload.
- **Inputs:** `DIR_META/leaveout_ldsc/{aou,ukb}/` (and `leaveout/aou/cohorts.txt`, which must list the same cohorts); Step 6 (`TARGET=ukb`).
- **Run:**
  ```bash
  Rscript 10_upload_newma_aou.R
  Rscript 11_upload_newma_aou_anc.R
  Rscript 12_upload_newma_ukb.R
  ```
- **Outputs:** `DIR_PRS/upload_aou_ldsc/newma_xaou_ldsc_{ivw_38,eur_ldpred2}.txt.gz` (+ `parts/`); `upload_aou_ldsc_anc/newma_xaou_ldsc_{eas,afr,amr}_ldpred2.txt.gz`, `inputs_info.tsv` (+ `parts/`); `upload_ukb_ldsc/newma_xukb_ldsc_eur_ldpred2.txt.gz` (md5 and size printed for it and `prscsx_newma_xukb_ldsc_meta.txt`).

## Outputs passed on

To the All of Us workspace bucket (upload to the Jupyter home folder, join any `parts/` with `cat <file>.part_* > <file>`, then `wb gsutil cp` to the bucket; see `../README.md`):

| Local file | Bucket path | Read by |
|---|---|---|
| `DIR_PRS/upload_aou_ldsc/newma_xaou_ldsc_ivw_38.txt.gz` | `data/sumstats_newma/` | `05_prs_ct_build` |
| `DIR_PRS/upload_aou_ldsc/newma_xaou_ldsc_eur_ldpred2.txt.gz`, `upload_aou_ldsc_anc/newma_xaou_ldsc_{eas,afr,amr}_ldpred2.txt.gz` | `data/sumstats_newma/` | `08_ldpred2_weights` |
| `DIR_PRS/upload_aou/cao2025_meta_ldpred2.txt.gz` | `data/sumstats_cao/` | `08_ldpred2_weights` |
| `DIR_PRS/upload_aou_ldsc/prscsx_newma_xaou_ldsc_meta.txt`, `upload_aou/prscsx_ukb_eur.txt`, `upload_aou/prscsx_cao_ckb_meta.txt` | `data/prs_external/` | `09_prs_case_control` |
| `DIR_PRS/upload_aou_ldsc/prscsx_pop/*.txt` | `data/prs_external/prscsx_pop/` | `09_prs_case_control` |
| `DIR_CAO/ct_plink/cao_full_eas/nb13_ct_cao_full_p{1e-06,5e-08,1e-04}.txt` | `data/prs_external/` | `09_prs_case_control` (`ext_cao_ct_*`) |

To the UK Biobank RAP project, for `ukb/prs/07_fit_ldpred2_newma_xukb_rap.R` and `08_score_newma_xukb_rap.sh`:

```bash
cd "$KSD_WORK/prs_weights/upload_ukb_ldsc"
dx upload newma_xukb_ldsc_eur_ldpred2.txt.gz prscsx_newma_xukb_ldsc_meta.txt
```

`DIR_RESOURCES/ref_1kg_geno/` (Step 1) → `../recurrence_gwas/`.

## Requirements

- R with `data.table` and `bigsnpr`.
- PLINK 1.9 (https://www.cog-genomics.org/plink/): `PLINK`, default `DIR_TOOLS/plink19/plink`.
- PRS-CSx (https://github.com/getian107/PRScsx) at commit `bdf5f30`, with `prscsx_numpy24_fix.patch` applied (`git apply`). The patch indexes shape-(1,) arrays so the code runs under NumPy ≥ 2.4; the results are unchanged. The checkout goes in `PRSCSX` (default `DIR_TOOLS/PRScsx/PRScsx.py`), and `PRSCSX_PYTHON` (default `DIR_TOOLS/venv/bin/python`) must have `numpy`, `scipy` and `h5py`.
- `openssl` (upload manifest) and `split`.

## Notes

- Cohort case and control counts for the effective N are written into `03_grid_inputs.R`, `06_prscsx_newma_inputs.R` and `10`–`12`; other cohort releases need them changed.
