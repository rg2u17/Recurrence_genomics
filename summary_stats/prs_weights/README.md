# PRS weights

This folder builds the polygenic score weight files that are scored in All of Us (`aou/notebooks/05_prs_ct_build`, `08_ldpred2_weights`, `09_prs_case_control`) and UK Biobank (`ukb/prs/`). It uses GWAS summary statistics only.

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

## Running

Run every script from this folder after `../occurrence_meta/` up to `08_leaveout_metas.R` (both `GC` settings). `bash run_all.sh` runs the steps in order. `config_local.R` / `config_local.sh` read the shared `../config.R` / `../config.sh` and make the paths absolute.

Each step works in one folder:
- the Cao steps in `DIR_CAO` (`prscsx_input/`, `ct_plink/`);
- the other steps in `DIR_PRS` (`prscsx/`, `prscsx_ldsc/`, `upload_aou/`, `upload_aou_ldsc/`, `upload_aou_ldsc_anc/`, `upload_ukb_ldsc/`, `logs/`).

| Step | Script | What it does |
|---|---|---|
| 0 | `00_download_references.R` | bigsnpr 1000G phase 3 panel (`DIR_RESOURCES/ref_1kg_geno`), the LD reference of the recurrence index-event-bias scripts |
| 1 | `01_prepare_cao_sumstats.R` | Cao PRS-CSx inputs (FinnGen R8; BBJ + CKB IVW) and the HapMap3 pseudo-bim used by every PRS-CSx run |
| 2 | `02_cao_clump_plink.R` | Cao C+T weights from the Zenodo meta |
| 3 | `03_grid_inputs.R` | UKB-EUR PRS-CS input, Cao PRS-CSx effective N, Cao LDpred2 input |
| 4 | `04_run_prscsx_grid.sh` | PRS-CSx, `RUN=ukb_eur` and `RUN=cao_ckb` |
| 5 | `05_prscsx_grid_weights.R` | Their weights on GRCh38 + upload manifest |
| 6 | `06_prscsx_newma_inputs.R` | New-MA PRS-CSx inputs from the LDSC-corrected leave-out metas |
| 7 | `07_run_prscsx_newma.sh` | New-MA PRS-CSx, `TARGET=aou` and `TARGET=ukb` |
| 8 | `08_prscsx_newma_weights.R` | Their weights on GRCh38 |
| 9 | `09_prscsx_pop_weights.R` | PRS-CSx population-specific posteriors (Updated MA: EUR, EAS, AFR, AMR; Cao: EUR, EAS) on GRCh38, for the learned and ancestry-matched combinations in `09_prs_case_control` |
| 10 | `10_upload_newma_aou.R` | AoU C+T source and EUR LDpred2-auto input, split for upload |
| 11 | `11_upload_newma_aou_anc.R` | AoU LDpred2-auto inputs for the EAS, AFR and AMR parts (`08_ldpred2_weights` Part E), split for upload |
| 12 | `12_upload_newma_ukb.R` | UK Biobank LDpred2-auto input and checksums |

## Prepared inputs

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

## Requirements

- R with `data.table` and `bigsnpr`.
- PLINK 1.9 (https://www.cog-genomics.org/plink/): `PLINK`, default `DIR_TOOLS/plink19/plink`.
- PRS-CSx (https://github.com/getian107/PRScsx) at commit `bdf5f30`, with `prscsx_numpy24_fix.patch` applied (`git apply`). The patch indexes shape-(1,) arrays so the code runs under NumPy ≥ 2.4; the results are unchanged. The checkout goes in `PRSCSX` (default `DIR_TOOLS/PRScsx/PRScsx.py`), and `PRSCSX_PYTHON` (default `DIR_TOOLS/venv/bin/python`) must have `numpy`, `scipy` and `h5py`.
- `openssl` (upload manifest) and `split`.
