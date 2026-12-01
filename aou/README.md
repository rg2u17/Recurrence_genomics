# All of Us

These notebooks run on the All of Us Researcher Workbench against the v9 Controlled Tier dataset (srWGS ACAF callset, EHR). They cover:

- the stone cohort and recurrence phenotype;
- the KSD occurrence GWAS and the SPARE recurrent-event GWAS;
- polygenic scores;
- external validation of the UK Biobank recurrence models;
- the UMOD and SLC30A10 locus follow-ups.

Participant-level data never leave the workbench. Exported files are aggregate results, with counts below 20 suppressed under the All of Us Data and Statistics Dissemination Policy.

## Set-up

1. Upload every file in `lib/` to the Jupyter home folder (`~/`). The notebooks load or source them from there:
   - `stone_cohort.py`: code lists and cohort SQL.
   - `recurrence_event_covariates.R`
   - `four_model_tables.R`, `prs_splits.R`, `prs_splits_dca.R`, `prs_lowrisk_5y.R`, `score_pair_compare.R`, `score_ratio_compare.R`, `rec_model_set.R`: model comparison and PRS-coding functions. Notebooks 09, 15 and 16 also carry inline copies.
   - `gwas_sample_sizes_aou.R`: case/control and recurrence counts for every GWAS.
   - `export_aou_ksd_sumstats.py`: per-ancestry occurrence summary statistics for the meta-analysis. It keeps variants with MAF ≥ 1% and minor allele count ≥ 20.
2. In each notebook's setup cell, set the workspace parameters:
   - `CDR` / `CDR_INDEX`: the workspace's v9 CDR BigQuery dataset.
   - The census date. It must match `CENSUS_TS` in `stone_cohort.py`.
   
   The workspace bucket is resolved at run time with the `wb` CLI.
3. Run every notebook from the same Jupyter home folder. Several notebooks read local files left there by earlier ones, as listed below.

Requirements:
- **Runtime and tools:** Workbench `wb` CLI and `gsutil`; R via `rpy2`; `dsub` 0.5.7 for the GWAS and scoring jobs (`03`, `04`, `09`, `13`); `plink2` and `bcftools` (`12`, `15`, `16`).
- **R packages:** tidyverse, data.table, survival, coxme, pROC, dcurves, timeROC, bigsnpr, arrow, gtsummary/gt, patchwork; xgboost, randomForest and randomForestSRC (`07`).
- **SPARE** (`JasperHof/SPARE`) in the conda environment built by `03`.
- **`pandas_profiling` (`01`):** not in recent workbench images; install it, or remove the profiling call.

## Prepared inputs

**`data/ksd_cases.csv` and `data/ksd_exclude.csv`** (one column, `person_id`): read by `04_ksd_gwas`.
- Kidney stone disease is identified from diagnostic and procedure codes (ICD-9/10, SNOMED) as defined in Geraghty et al., *BJU Int* 2026 (Appendix S2; code lists in `lib/stone_cohort.py`).
- Cases are participants with a kidney stone code other than renal colic or urinary tract obstruction alone.
- `ksd_exclude.csv` lists every participant with any stone-related code, including renal colic and obstruction. Non-cases in it are removed from the control pool, so controls are stone-free.

**From `summary_stats/` (uploaded to the bucket by hand):**
- `data/sumstats_newma/newma_xaou_ldsc_ivw_38.txt.gz` and `newma_xaou_ldsc_eur_ldpred2.txt.gz`: the leave-All-of-Us-out meta-analysis.
- `data/prs_external/`: PRS-CSx weights and Cao et al. 2025 C+T weights.
- `data/sumstats_cao/cao2025_meta_ldpred2.txt.gz`

**UK Biobank summary data (uploaded by hand):**
- the UK Biobank WGS European occurrence GWAS (`plink_wgs_ksd_no_ksd_gwas_add.txt.gz`);
- the UK Biobank + BioBank Japan + FinnGen meta (`ma_ukb_bbj_fg_38.txt.gz`).

**UK Biobank model bundles** from `ukb/ml/` (slim bundles, no participant data): `models_slim_sets/<model set>/` in the bucket.

## Notebooks, in run order

| # | Notebook | Purpose | Needs |
|---|---|---|---|
| 01 | `01_eau_risk` | Condition and procedure history of the stone cohort, for European Association of Urology (EAU) risk factors | CDR |
| 02 | `02_recurrence_phenotype` | Symptomatic episodes, recurrence transitions, EAU high risk at each stone, AG/PWP frames; recurrence analyses (KM, discrimination, DCA, grid search, frailty, MCF); ancestry | 01 |
| 03 | `03_spare_gwas` | SPARE recurrent-event GWAS: stone-former BEDs, covariates, null models, pooled (primary) and per-ancestry scans, top-up of ancestry-common variants | 02 |
| 04 | `04_ksd_gwas` | KSD vs no-KSD GWAS per ancestry (plink2), chrX | prepared case lists |
| 05 | `05_prs_ct_build` | Clumping-and-thresholding scores for every discovery source; grid fit against recurrence | 02, 03, 04 |
| 06 | `06_ml_prs_frozen` | The frozen UK Biobank PRS used by the ML models, plus a p < 1e-4 alternative | 05 |
| 07 | `07_ml_external_validation` | External validation of the UK Biobank recurrence models (discrimination, calibration, ΔC over EAU, DCA, tiers, category comparison, paired model sets) | 02, 05, 06, UK Biobank bundles |
| 08 | `08_ldpred2_weights` | LDpred2-auto weights: UK Biobank EUR; AoU EUR; leave-AoU-out meta (EUR); Cao 2025; AoU AFR/AMR/EAS with 1000 Genomes LD | 02, 03, 05 |
| 09 | `09_prs_case_control` | Scores every weight set on the case-control sample; occurrence and recurrence by ancestry; four-model tables, paired comparisons, PRS splits, decision curves, risk groups, curves | 02, 03, 04, 05, 08 |
| 10 | `10_prs_recurrence_by_ancestry` | Recurrence by ancestry for the C+T scores (sensitivity analysis) | 05, 08, 09 |
| 11 | `11_ct_recurrence_tuning` | C+T tuning for 5-year recurrence (sensitivity analysis) | 02, 03, 04, 05 |
| 12 | `12_recurrence_genetic_subanalyses` | Genetic rules (chr16 locus, PRS) on the recurrence classifiers; predicted-pathogenic UMOD carriers; PRS and age at first stone | 02, 09, 11 |
| 13 | `13_spare_split_prs` | Split-sample SPARE GWAS in EUR (70/30): LDpred2 and C+T recurrence PRS evaluated in the held-out set | 02, 03, 08, 09 |
| 14 | `14_ldpred2_on_ml` | Whether the LDpred2 score adds to the non-PRS ML models | 07, 08 |
| 15 | `15_umod` | rs77924615 / UMOD: recurrence by genotype, conditional and per-ancestry models, UTI mediation, uromodulin phenotype, rare variants, prognostic value over EAU | 02, 09, 12 |
| 16 | `16_slc30a10` | rs4846607 / SLC30A10: joint models with neighbouring signals, in-sample LD, calcium-axis labs, prognostic value over EAU, rare variants | 02, 03, 09 |

```mermaid
flowchart LR
  01 --> 02
  02 --> 03 --> 05
  04 --> 05
  02 --> 05 --> 06 --> 07
  05 --> 08 --> 09
  04 --> 09
  09 --> 10
  05 --> 11 --> 12
  09 --> 12
  09 --> 13
  07 --> 14
  08 --> 14
  12 --> 15
  09 --> 15
  09 --> 16
```

### Files that leave the workbench

| From | Files | Used by |
|---|---|---|
| 03 | per-chromosome SPARE results (pooled, top-up, AFR/AMR/EAS/EUR); the All of Us IVW and MR-MEGA metas are built from them locally | `summary_stats/recurrence_gwas/01_aou_spare_ksd_metas.R` |
| 04 | per-ancestry plink2 results; chrX results and QC'd chrX summary statistics | `summary_stats/occurrence_meta`, `summary_stats/recurrence_gwas` |
| `lib/export_aou_ksd_sumstats.py` | per-ancestry occurrence summary statistics (MAF ≥ 1%, MAC ≥ 20) | `summary_stats/occurrence_meta/01_harmonise.R` |
| `lib/gwas_sample_sizes_aou.R` | case, control and recurrence counts per GWAS and ancestry | `summary_stats/recurrence_gwas` |
| 07 | aggregate validation results, one folder per model set | `ukb/ml/reporting/` |
| 09, 13, 15, 16 | aggregate PRS and locus results (four-model tables, splits, curves, locus tables) | `summary_stats/reporting/`, `summary_stats/locus_followup/` |
