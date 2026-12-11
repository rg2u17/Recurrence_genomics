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
   - `four_model_tables.R`, `prs_splits.R`, `prs_splits_dca.R`, `prs_lowrisk_5y.R`, `score_pair_compare.R`, `score_ratio_compare.R`, `rec_model_set.R`: model comparison and PRS-coding functions.
   - `gwas_sample_sizes_aou.R`: case/control and recurrence counts for every GWAS.
   - `export_aou_ksd_sumstats.py`: per-ancestry occurrence summary statistics for the meta-analysis. It keeps variants with MAF ≥ 1% and minor allele count ≥ 20.
2. In each notebook's setup cell, set `CDR` / `CDR_INDEX`, the workspace's v9 CDR BigQuery dataset. The census date is `CENSUS_TS` in `stone_cohort.py`, read by every notebook that needs it, and the workspace bucket is resolved at run time with the `wb` CLI.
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
- `data/sumstats_newma/newma_xaou_ldsc_ivw_38.txt.gz`, `newma_xaou_ldsc_eur_ldpred2.txt.gz` and `newma_xaou_ldsc_{eas,afr,amr}_ldpred2.txt.gz`: the leave-All-of-Us-out meta-analysis.
- `data/prs_external/`: PRS-CSx weights (`--meta` posteriors, and the population posteriors in `prscsx_pop/`) and Cao et al. 2025 C+T weights.
- `data/sumstats_cao/cao2025_meta_ldpred2.txt.gz`

**UK Biobank summary data (uploaded by hand):**
- the UK Biobank WGS European occurrence GWAS (`plink_wgs_ksd_no_ksd_gwas_add.txt.gz`);
- the UK Biobank + BioBank Japan + FinnGen meta (`ma_ukb_bbj_fg_38.txt.gz`).

**UK Biobank model bundles** from `ukb/ml/` (slim bundles, no participant data): `models_slim_sets/<model set>/` in the bucket.

## Notebooks, in run order

| # | Notebook | Stage | Purpose | Needs |
|---|---|---|---|---|
| 01 | `01_eau_risk` | Phenotype | Condition and procedure history of the stone cohort, for European Association of Urology (EAU) risk factors | CDR |
| 02 | `02_recurrence_phenotype` | Phenotype | Symptomatic episodes, recurrence transitions, EAU high risk at each stone, AG/PWP frames; recurrence analyses (KM, discrimination, DCA, grid search, frailty, MCF); ancestry | 01 |
| 03 | `03_spare_gwas` | GWAS | SPARE recurrent-event GWAS: stone-former BEDs, covariates, null models, pooled (primary) and per-ancestry scans, top-up of ancestry-common variants | 02 |
| 04 | `04_ksd_gwas` | GWAS | KSD vs no-KSD GWAS per ancestry (plink2), chrX | prepared case lists |
| 05 | `05_prs_ct_build` | PRS | Clumping-and-thresholding scores for every discovery source; grid fit against recurrence | 02, 03, 04; `summary_stats/` meta; UK Biobank GWAS |
| 06 | `06_ml_prs_frozen` | ML validation | The frozen UK Biobank PRS used by the ML models, plus a p < 1e-4 alternative | 05; UK Biobank bundles |
| 07 | `07_ml_external_validation` | ML validation | External validation of the UK Biobank recurrence models (discrimination: stratified gap-time Harrell's ΔC over EAU (primary), with Uno's C and Kim's recurrent-event C as sensitivity analyses; calibration, including the count scale and calibration CIs; DCA with bootstrap CIs, tiers, category comparison, paired model sets) | 02, 05, 06; UK Biobank bundles |
| 08 | `08_ldpred2_weights` | PRS | LDpred2-auto weights: UK Biobank EUR; AoU EUR; leave-AoU-out meta (EUR); Cao 2025; AoU AFR/AMR/EAS and the leave-AoU-out meta's EAS/AFR/AMR parts with 1000 Genomes LD | 02, 03, 05; `summary_stats/` meta |
| 09 | `09_prs_case_control` | PRS | Scores every weight set on the case-control sample; occurrence and recurrence by ancestry; 70/30 training/test split with C+T tuning and learned ancestry weights in training; test-set four-model tables, paired comparisons, PRS splits, decision curves (with bootstrap CIs of the de-escalation rules), risk groups, curves, probabilistic bias analysis of stone-free status | 02 (incl. event_covariates_aou.csv), 03, 04, 05, 08; `summary_stats/` PRS-CSx weights; 13's EUR split if present |
| 10 | `10_prs_recurrence_by_ancestry` | PRS (sensitivity) | Recurrence by ancestry for the C+T scores | 05, 08, 09 |
| 11 | `11_ct_recurrence_tuning` | PRS (sensitivity) | C+T tuning for 5-year recurrence | 02, 03, 04, 05 |
| 12 | `12_recurrence_genetic_subanalyses` | Locus follow-up | Genetic rules (chr16 locus, PRS) on the recurrence classifiers; predicted-pathogenic UMOD carriers; PRS and age at first stone | 02, 09, 11 |
| 13 | `13_spare_split_prs` | PRS | Split-sample SPARE GWAS in EUR (70/30): LDpred2 and C+T recurrence PRS evaluated in the held-out set | 02, 03, 08, 09 |
| 14 | `14_ldpred2_on_ml` | ML validation | Whether the LDpred2 score adds to the non-PRS ML models | 07, 08 |
| 15 | `15_umod` | Locus follow-up | rs77924615 / UMOD: recurrence by genotype, conditional and per-ancestry models, UTI mediation, uromodulin phenotype, rare variants, prognostic value over EAU | 02, 09, 12 |
| 16 | `16_slc30a10` | Locus follow-up | rs4846607 / SLC30A10: joint models with neighbouring signals, in-sample LD, calcium-axis labs, prognostic value over EAU, rare variants | 02, 03, 09 |

Notebook 04's summary statistics go into the meta-analysis in `summary_stats/`, whose leave-All-of-Us-out meta and PRS weights come back for 05, 08 and 09. Arrows show which notebook's outputs each notebook reads; dashed arrows are files moved in or out of the workbench.

```mermaid
flowchart TB
  cases[/"Prepared case lists"/]
  ss[/"summary_stats/: meta-analysis, PRS weights"/]
  ukb[/"UK Biobank: GWAS, ML model bundles"/]

  subgraph PH["Phenotype"]
    n01["01 EAU risk"] --> n02["02 Recurrence phenotype"]
  end
  subgraph GW["GWAS"]
    n03["03 SPARE recurrence GWAS"]
    n04["04 KSD occurrence GWAS"]
  end
  subgraph PRS["PRS"]
    n05["05 C+T build"]
    n08["08 LDpred2 weights"]
    n09["09 PRS case-control"]
    n10["10 By ancestry (sensitivity)"]
    n11["11 C+T tuning (sensitivity)"]
    n13["13 Split-sample SPARE PRS"]
  end
  subgraph ML["ML validation"]
    n06["06 Frozen ML PRS"]
    n07["07 External validation"]
    n14["14 LDpred2 on ML"]
  end
  subgraph LF["Locus follow-up"]
    n12["12 Genetic sub-analyses"]
    n15["15 UMOD"]
    n16["16 SLC30A10"]
  end

  cases -.-> n04
  n04 -. "export" .-> ss
  ss -.-> n05 & n08 & n09
  ukb -.-> n05 & n06 & n07

  n02 --> n03 & n05
  n03 --> n05
  n04 --> n05 & n09
  n05 --> n06 --> n07 --> n14
  n05 --> n08 --> n09 & n14
  n05 --> n11 --> n12
  n09 --> n10 & n12 & n13 & n15 & n16
  n12 --> n15
```

### Files that leave the workbench

| From | Files | Used by |
|---|---|---|
| 03 | per-chromosome SPARE results (pooled, top-up, AFR/AMR/EAS/EUR); the All of Us IVW and MR-MEGA metas are built from them locally | `summary_stats/recurrence_gwas/01_aou_spare_ksd_metas.R` |
| 04 | per-ancestry plink2 results; chrX results and QC'd chrX summary statistics | `summary_stats/occurrence_meta`, `summary_stats/recurrence_gwas` |
| `lib/export_aou_ksd_sumstats.py` | per-ancestry occurrence summary statistics (MAF ≥ 1%, MAC ≥ 20) | `summary_stats/occurrence_meta/01_harmonise.R` |
| `lib/gwas_sample_sizes_aou.R` | case, control and recurrence counts per GWAS and ancestry | `summary_stats/recurrence_gwas` |
| 07 | aggregate validation results, one folder per model set | `ukb/ml/reporting/` |
| 08 | LDpred2-auto hyperparameters of each weight set: `ldpred2_params_aou.csv`, `ldpred2_params_aou_1000g.csv` and, for the leave-All-of-Us-out meta's per-ancestry fits with 1000 Genomes LD, `ldpred2_params_aou_newma_anc_1000g.csv` | supplementary methods (reported by hand) |
| 09, 13, 15, 16 | aggregate PRS and locus results (four-model tables, splits, curves, locus tables); 09's training-set C+T selection (`prs_train_selection_aou.csv`) and learned ancestry weights (`prs_train_weights_aou.csv`) | `summary_stats/reporting/`, `summary_stats/locus_followup/` |
