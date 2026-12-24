# All of Us

These notebooks run on the **All of Us Researcher Workbench** against the v9 Controlled Tier dataset (srWGS ACAF callset, EHR). They cover:

- the stone cohort and recurrence phenotype;
- the KSD occurrence GWAS and the SPARE recurrent-event GWAS;
- polygenic scores;
- external validation of the UK Biobank recurrence models;
- the UMOD and SLC30A10 locus follow-ups.

Participant-level data never leave the workbench. Exported files are aggregate results, with counts below 20 suppressed under the All of Us Data and Statistics Dissemination Policy.

## Before you start

### 1. Workspace and Jupyter environment

- Create a **Controlled Tier workspace** on the Researcher Workbench with the **v9 CDR** (`C2025Q4R6`) and the v9 controlled data collection, which the notebooks resolve through the `wb` CLI as the resource `vwb-aou-datasets-controlled-v9` (srWGS BGEN, PLINK and PGEN files, genomic auxiliary files).
- Start one **Jupyter** app and run every notebook from its home folder (`~/`). Several notebooks read local files left there by earlier ones (listed under each step), and the workspace bucket holds the rest.
- **Environment size.** `08_ldpred2_weights` needs at least 64 GB RAM, 16 vCPUs and 150 GB disk (the LD matrix is held in memory); `13_spare_split_prs` reuses its LD reference when both run on the same disk. `05_prs_ct_build` Step R shares the VM's cores, RAM and disk between discovery sources, so a larger VM runs more sources at once. The other notebooks state no size.
- **R through rpy2.** The first code cell of `01`–`04`, `07`, `12`, `15` and `16` installs `rpy2` on the v9 image if it is missing; restart the kernel once after the install, then run the notebook. The R packages each notebook needs are installed in its first cells or listed under [Requirements](#requirements).
- **`plink2`** must be on the PATH of the Jupyter VM for `05`, `08`, `12`, `13`, `15` and `16`; `12`, `15` and `16` install `pysam` if missing and read ClinVar and CADD v1.7 over the internet.
- **dsub jobs.** `03`, `04`, `09` and `13` submit Google Batch jobs through the wrapper `~/aou_dsub.bash` (written by `03` cell 1b, or by `04`, `09` and `13` if absent). `04` Step 2X-a installs dsub 0.5.7. A submit cell returns before its jobs finish, so do not use Run All in these notebooks: run them cell by cell and wait until the jobs have finished before the next cell that reads their outputs, for example with

  ```bash
  dstat --provider google-batch --project "$GOOGLE_PROJECT" --location us-central1 \
        --users "$(echo "$OWNER_EMAIL" | cut -d@ -f1)" --status '*'
  ```

  Re-running a submit cell skips finished chromosomes.

### 2. Upload the library files

Upload every file in `lib/` to the Jupyter home folder (`~/`), with the Jupyter file browser or from a clone of this repository, and copy `stone_cohort.py` to the bucket root as well (`01`, `02`, `15` and `16` fetch it from there if it is not in the working folder):

```bash
cp aou/lib/* ~/                                   # or upload them with the file browser
wb gsutil cp ~/stone_cohort.py "$(wb resource resolve --id=bucket)/"
```

| File | Used by | What it does |
|---|---|---|
| `stone_cohort.py` | `01`, `02`, `15`, `16` | Code lists, cohort SQL and the census date `CENSUS_TS` |
| `recurrence_event_covariates.R` | `02` | Presentation and EAU high-risk status re-ascertained at every stone event |
| `four_model_tables.R`, `prs_splits.R`, `prs_splits_dca.R`, `prs_lowrisk_5y.R`, `score_pair_compare.R`, `score_ratio_compare.R`, `rec_model_set.R` | `09`, `13`, `15`, `16` | Model comparison and PRS-coding functions |
| `gwas_sample_sizes_aou.R` | run by hand after `03` and `04` | Case/control and recurrence counts for every GWAS |
| `export_aou_ksd_sumstats.py` | run by hand after `05` Step 1a | Per-ancestry occurrence summary statistics for sharing; keeps variants with MAF ≥ 1% and minor allele count ≥ 20 |

### 3. Set the workspace parameters

The workspace bucket is resolved at run time (`wb resource resolve --id=bucket`); nothing else about the bucket needs setting. Set these before running:

| Where | Parameter | Value |
|---|---|---|
| `01`, `02` (setup cell), `15`, `16` (configuration cell) | `CDR`, `CDR_INDEX` | The workspace's v9 CDR BigQuery dataset (`<google-project>.C2025Q4R6`) and its Dataset Builder index dataset |
| `07` (cell 1) | `CDR` | As above |
| `03`, `04` (setup cell) | `CDR_RESOURCE_ID` | The `wb` resource id of the v9 CDR (`C2025Q4R6` if the CDR was added under that id) |
| `lib/stone_cohort.py` | `CENSUS_TS` | The Dataset Builder census timestamp of the CDR; read by every notebook that needs it |
| `05` (configuration cell, Step R) | `ACTIVE`, `RUN_SOURCES` | The discovery source(s) to build; see Step 5 |
| `07` (section 1b) | `MODEL_SET` | The model set to validate; see Step 7 |
| `12`, `15` (rare-variant cells) | `PV_SET` | `"gene"`, then `"region"`; see Steps 12 and 15 |

### 4. Place the inputs that come from outside the workbench

See [Files that enter the workbench](#files-that-enter-the-workbench) for every file, its bucket path and where it comes from. In short:

- `data/ksd_cases.csv` and `data/ksd_exclude.csv`: prepared case lists for `04` (defined below).
- The leave-All-of-Us-out meta-analysis and the PRS weights built locally in `summary_stats/prs_weights/`.
- The UK Biobank occurrence GWAS and the UKB + BioBank Japan + FinnGen meta-analysis (summary statistics).
- The UK Biobank slim ML model bundles, exported on the UK Biobank Research Analysis Platform (RAP) by `ukb/ml/`.

Files larger than the file-browser upload limit are split into 90 MiB parts by `summary_stats/prs_weights/10_upload_newma_aou.R` and `11_upload_newma_aou_anc.R`. Upload the parts, join and check them, then copy to the bucket, for example:

```bash
BUCKET="$(wb resource resolve --id=bucket)"
cat newma_xaou_ldsc_ivw_38.txt.gz.part_* > newma_xaou_ldsc_ivw_38.txt.gz
md5sum newma_xaou_ldsc_ivw_38.txt.gz            # compare with the local file
gzip -t newma_xaou_ldsc_ivw_38.txt.gz
wb gsutil cp newma_xaou_ldsc_ivw_38.txt.gz "$BUCKET/data/sumstats_newma/"
```

**Prepared case lists: `data/ksd_cases.csv` and `data/ksd_exclude.csv`** (one column, `person_id`), read by `04_ksd_gwas`. No released code builds them.
- Kidney stone disease is identified from diagnostic and procedure codes (ICD-9/10, SNOMED) as defined in Geraghty et al., *BJU Int* 2026 (Appendix S2; code lists in `lib/stone_cohort.py`).
- Cases are participants with a kidney stone code other than renal colic or urinary tract obstruction alone.
- `ksd_exclude.csv` lists every participant with any stone-related code, including renal colic and obstruction. Non-cases in it are removed from the control pool, so controls are stone-free. Without it, `04` runs but controls are not stone-filtered.

## Notebooks, in run order

| # | Notebook | Stage | Purpose | Needs |
|---|---|---|---|---|
| 01 | `01_eau_risk` | Phenotype | Condition and procedure history of the stone cohort, for European Association of Urology (EAU) risk factors | CDR |
| 02 | `02_recurrence_phenotype` | Phenotype | Symptomatic episodes, recurrence transitions, EAU high risk at each stone, AG/PWP frames; recurrence analyses (KM, discrimination, DCA, grid search, frailty, MCF); ancestry | 01 |
| 03 | `03_spare_gwas` | GWAS | SPARE recurrent-event GWAS: stone-former BEDs, covariates, null models, pooled (primary) and per-ancestry scans, top-up of ancestry-common variants | 02 |
| 04 | `04_ksd_gwas` | GWAS | KSD vs no-KSD GWAS per ancestry (plink2), chrX | prepared case lists; CDR |
| 05 | `05_prs_ct_build` | PRS | Clumping-and-thresholding scores for every discovery source; grid fit against recurrence | 02, 03, 04; `summary_stats/` meta; UK Biobank GWAS |
| 06 | `06_ml_prs_frozen` | ML validation | The frozen UK Biobank PRS used by the ML models, plus a p < 1e-4 alternative | 05; UK Biobank bundles |
| 07 | `07_ml_external_validation` | ML validation | External validation of the UK Biobank recurrence models (discrimination: stratified gap-time Harrell's ΔC over EAU (primary), with Uno's C and Kim's recurrent-event C as sensitivity analyses; calibration, including the count scale and calibration CIs; DCA with bootstrap CIs, tiers, category comparison, paired model sets) | 02, 05, 06; UK Biobank bundles |
| 08 | `08_ldpred2_weights` | PRS | LDpred2-auto weights: UK Biobank EUR; AoU EUR; leave-AoU-out meta (EUR); Cao 2025; AoU AFR/AMR/EAS and the leave-AoU-out meta's EAS/AFR/AMR parts with 1000 Genomes LD | 02, 03, 05, 06; `summary_stats/` meta |
| 09 | `09_prs_case_control` | PRS | Scores every weight set on the case-control sample; occurrence and recurrence by ancestry; 70/30 training/test split with C+T tuning and learned ancestry weights in training; test-set four-model tables, paired comparisons, PRS splits, decision curves (with bootstrap CIs of the de-escalation rules), risk groups, curves, EAU × PRS groups, accuracy of the de-escalation rules and follow-up policies, crude recurrence rates and gap times, Nagelkerke's R², probabilistic bias analysis of stone-free status | 02 (incl. `event_covariates_aou.csv`), 03, 04, 05, 08; `summary_stats/` PRS-CSx weights; 13's EUR split if present |
| 10 | `10_prs_recurrence_by_ancestry` | PRS (sensitivity) | Recurrence by ancestry for the C+T scores | 02, 03, 04, 05, 08, 09 |
| 11 | `11_ct_recurrence_tuning` | PRS (sensitivity) | C+T tuning for 5-year recurrence | 02, 03, 04, 05 |
| 12 | `12_recurrence_genetic_subanalyses` | Locus follow-up | Genetic rules (chr16 locus, PRS) on the recurrence classifiers; predicted-pathogenic UMOD carriers; PRS and age at first stone | 02, 09, 11 |
| 13 | `13_spare_split_prs` | PRS | Split-sample SPARE GWAS in EUR (70/30): LDpred2 and C+T recurrence PRS evaluated in the held-out set | 02, 03, 08, 09 |
| 14 | `14_ldpred2_on_ml` | ML validation | Whether the LDpred2 score adds to the non-PRS ML models | 02, 06, 07, 08 |
| 15 | `15_umod` | Locus follow-up | rs77924615 / UMOD: recurrence by genotype, conditional and per-ancestry models, UTI mediation, uromodulin phenotype, rare variants, prognostic value over EAU | 02, 09, 12 |
| 16 | `16_slc30a10` | Locus follow-up | rs4846607 / SLC30A10: joint models with neighbouring signals, in-sample LD, calcium-axis labs, prognostic value over EAU, rare variants | 02, 03, 09 |

Notebook 04's summary statistics go into the meta-analysis in `summary_stats/`, whose leave-All-of-Us-out meta and PRS weights come back for 05, 08 and 09. Arrows show which notebook's outputs each notebook reads (02 feeds almost every later notebook; those arrows are left out); dashed arrows are files moved in or out of the workbench.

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
  ukb -.-> n05 & n06 & n07 & n08

  n02 --> n03 & n05
  n03 --> n05 & n13 & n16
  n04 --> n05 & n09
  n05 --> n06 --> n07 --> n14
  n06 --> n08 & n14
  n05 --> n08 --> n09 & n10 & n13 & n14
  n05 --> n11 --> n12
  n09 --> n10 & n12 & n13 & n15 & n16
  n12 --> n15
```

## Steps

Each step opens the notebook in the Jupyter home folder and runs its cells in order, after the parameters above are set. "Bucket" paths are relative to the workspace bucket; "working folder" is the Jupyter home folder.

### Step 1. Run `01_eau_risk`

Extracts the complete condition and procedure history of the stone cohort from the v9 CDR for the EAU risk factors.

- **Inputs:** `~/stone_cohort.py`; the CDR (`CDR`, `CDR_INDEX`).
- **Run:** set `CDR` and `CDR_INDEX` in the setup cell, then run all cells (restart the kernel once if the first cell installs `rpy2`).
- **Outputs:** `eau_risk.parquet` and `eau_risk.csv` in the working folder and the bucket root (participant-level; workspace only).

### Step 2. Run `02_recurrence_phenotype`

Builds symptomatic stone episodes, recurrence transitions, Andersen-Gill / PWP frames and EAU high-risk status, runs the recurrence analyses and writes the hand-off files for later notebooks.

- **Inputs:** `~/stone_cohort.py`, `~/recurrence_event_covariates.R`; `eau_risk.csv` (bucket root, Step 1); the CDR; the v9 ancestry predictions and the chr16 PLINK files (genetic ancestry section).
- **Run:** set `CDR` and `CDR_INDEX` in the setup cell, then run all cells.
- **Outputs (workspace only, participant-level):**
  - bucket root: `prs_pheno_aou.csv` (for `05`), `ag_pheno_aou.csv` (for `03` and later);
  - bucket `aou_phenotype/`: `aou_*.parquet` phenotype frames and `aou_ag_intervals.parquet` (for `07` and later);
  - bucket `data/event_covariates_aou.csv` (for `09`);
  - working folder: `transitions_long_aou.csv`, `cohort_ancestry_aou.csv`, `cohort_locus_chr16_20381010_aou.csv`, `ancestry_preds.tsv`, `overall_person_df.parquet` and the other session frames read by `07`, `08`, `11`, `12` and `14`.
- **Outputs (aggregate, for download):** the recurrence-analysis CSVs (`*_aou.csv`, e.g. `prognostic_accuracy_grid_search_results_aou.csv`, `eau_cindex_aou.csv`, `pwp_stratum_cindex_aou.csv`, `pwp_dca_aou.csv`, `recurrent_event_mcf_*_aou.csv`, `inter_event_time_km_summary_aou.csv`, `virtual_stone_clinic_recurrence_rates_aou.csv`) and figures.

### Step 3. Run `03_spare_gwas`

SPARE recurrent-event GWAS of stone formers: the pooled scan with the top-up of ancestry-common variants (primary) and per-ancestry scans.

- **Inputs:** `ag_pheno_aou.csv` (bucket root, Step 2); the v9 ACAF BGENs and genomic auxiliary files (ancestry, flagged samples, QC metrics, relatedness); the CDR `person` table.
- **Run:** cell by cell, waiting for each set of dsub jobs:
  1. Step 1: keep-lists, `~/aou_dsub.bash`, and one dsub job per chromosome for the pooled stone-former BED (1c) and the per-ancestry BEDs (1c-ii). Wait for the jobs.
  2. Step 2: `covar_file.txt` and the `coxme` null models (pooled `obj_null.rds` and one per ancestry).
  3. Step 3: build and pack the SPARE conda environment (`data/spare_env.tar.gz`), then the pooled (3d) and per-ancestry (3e) scans, one task per chromosome. Wait for the jobs, then run the top-up (3g-i to 3g-iii), waiting after each submit cell.
  4. Step 4: copy and report the results.
- **Outputs (workspace):** bucket `data/`: `keep_ksd_only.txt`, `keep_ksd_<anc>.txt`, the BEDs `bed_filter_ksd_only_maf_0.01/` and `bed_filter_ksd_<anc>_maf_0.01/`, `covar_file.txt`, `obj_null*.rds`, `anc_null_summary.csv`, `spare_env.tar.gz`; bucket `scripts/spare_per_chr.R`; working folder `ag_pheno_regwas.tsv`.
- **Outputs (for download):** the per-chromosome SPARE results in `data/spare_results/` (pooled), `data/spare_results_topup/` and `data/spare_results_<anc>/`.

### Step 4. Run `04_ksd_gwas`

Case-control GWAS of kidney stone disease per genetic ancestry (AFR, AMR, EAS, EUR, SAS, MID) with plink2, including chrX.

- **Inputs:** `data/ksd_cases.csv` and `data/ksd_exclude.csv` (prepared, bucket); the v9 ACAF BGENs and genomic auxiliary files; the CDR `person` table.
- **Run:** cell by cell: Step 1 writes the phenotype and covariate files; Step 2 submits one dsub task per chromosome (wait for the jobs); Step 2X-a installs dsub 0.5.7 and Step 2X-b submits one chrX job per ancestry (wait); Step 3X post-processes chrX; Step 3 copies the autosomal results and runs the QC.
- **Outputs (workspace):** bucket `data/ksd_pheno.txt` and `data/covar_ksd_<anc>.txt` (read by `05`, `09`, `10`, `11`).
- **Outputs (for download):** per-ancestry plink2 results `data/ksd_gwas/<anc>/chr<N>_<anc>.KSD.glm.logistic.hybrid`; chrX results `data/ksd_xwas/<anc>/`; QC'd chrX summary statistics and tables `data/ksd_xwas_out/` (including `ksd_xwas_sumstats_aou.txt.gz`).

After Steps 3 and 4, run `source("~/gwas_sample_sizes_aou.R")` in an R cell from the same folder to write `gwas_sample_sizes_aou.csv` (aggregate; counts from 1 to 20 written as "<=20").

### Step 5. Run `05_prs_ct_build`

Clumping-and-thresholding scores for the stone-former cohort from each discovery GWAS, over a grid of clumping windows (250, 500 kb; r² 0.1) and p-value thresholds, evaluated against recurrence.

- **Inputs:** `prs_pheno_aou.csv` (Step 2); `data/ksd_pheno.txt`, `data/covar_ksd_<anc>.txt` and the plink2 results (Step 4); the stone-former BEDs and `data/keep_ksd_<anc>.txt` (Step 3); the discovery summary statistics per source:
  - `ukb_eur`: `data/ldpred2/plink_wgs_ksd_no_ksd_gwas_add.txt.gz` (bucket);
  - `ukb_ksd`: `ma_ukb_bbj_fg_38.txt.gz` in the working folder (or set `SUMSTATS_PATH` in Step 1);
  - `newma_xaou`: `data/sumstats_newma/newma_xaou_ldsc_ivw_38.txt.gz` (bucket);
  - `aou_ksd`, `aou_ksd_<anc>`: built from Step 4's results by Step 1a.
- **Run:** run the configuration cell, Step 0b and Step 0d. Then either save the notebook and run the Step R cell, which runs every source in `RUN_SOURCES` in its own headless copy of the notebook (`~/nb3_runs/<source>/`; the next cell reports progress), or set `ACTIVE` in the configuration cell and run Steps 1a–11 for one source at a time. `06` needs the `ukb_ksd` source, which adds the p < 0.001 threshold.
- **Outputs (workspace):** bucket `data/pheno_all_stone_formers.tsv`, `data/keep_stone_formers.txt`, `data/hwe_fail_ksd_only_maf_0.01/`, `data/sumstats/<tag>.txt`, `data/sumstats_aou_ksd/aou_ksd_{ivw,<anc>}.txt.gz`, and per source `data/prs/<tag>/{clumped,scores,merged}/` (merged per-participant scores).
- **Outputs (aggregate):** `prs_ct_results_<tag>_aou.csv`, the Step 9b ancestry grid and plots, uploaded to `data/prs/<tag>/results/`.

After Step 1a, `python3 ~/export_aou_ksd_sumstats.py` writes `~/aou_downloads/aou_ksd_sumstats.zip` (per-ancestry occurrence summary statistics, MAF ≥ 1%, MAC ≥ 20).

### Step 6. Run `06_ml_prs_frozen`

Reproduces in All of Us the `PRS_cont` variable the UK Biobank recurrence models were trained on (UKB + BBJ + FinnGen weights, C+T 250 kb, p < 0.001), and the same weights at p < 1e-4.

- **Inputs:** `data/prs/ukb_ksd_vs_nonksd/merged/` (Step 5, source `ukb_ksd`) and `data/prs/aou_ksd_ivw/merged/` (Step 5, for orientation in Step 11b); `prs_cutpoints.csv` from a UK Biobank `models_slim/` bundle, in the working folder or at bucket `models_slim/prs_cutpoints.csv`.
- **Run:** run all cells.
- **Outputs (workspace):** `aou_prs_genetics_ukbprs_recurrence.csv`, `prs_provenance.json` and `aou_prs_genetics_ukbprs_recurrence_p1e-4.csv` in bucket `prs_external_validation/results/`; `aou_phenotype/aou_prs.parquet` (read by `07`).

### Step 7. Run `07_ml_external_validation`

Applies the UK Biobank-trained recurrence models to All of Us without refitting, one model set per run.

- **Inputs:** the slim model bundles in bucket `models_slim_sets/<model set>/` (from the RAP, see below); `aou_phenotype/aou_*.parquet` and `aou_ag_intervals.parquet` (Step 2); `aou_phenotype/aou_prs.parquet` (Step 6) for the `ma` arm, or `data/prs/aou_ksd_ivw/merged/` (Step 5) for the `aou` arm; `cohort_ancestry_aou.csv` (Step 2, working folder); laboratory and physical measurements and death dates from the CDR.
- **Run:** set `CDR` (cell 1) and `MODEL_SET` (section 1b: `original_ma`, `icd_pair_ma`, `original_aou` or `icd_pair_aou`), save the notebook (section 15 re-reads its cells from disk), then Restart & Run All. Repeat for each model set; section 16 compares each pair of sets already run (`original_ma` with `icd_pair_ma`, `original_aou` with `icd_pair_aou`). `EXTRA_POPULATIONS` (default `["eur"]`) and `LOOKBACK_YEARS` are optional settings.
- **Outputs (workspace):** `ev_pred/<model set>/` predictions (participant-level); the previous set's local outputs are moved to `ev_archive_<set>_<time>/` when a new set is staged.
- **Outputs (aggregate, for download):** `aou_*.csv` (and `*_eur` versions), `aou_*.pdf`, `pwp_mcf_*.pdf`, `recurrent_event_*.csv`, `model_set.txt`, `aou_model_set_paired_<first>_vs_<second>.csv` and `aou_model_set_paired_k23_original_ma_vs_icd_pair_ma.csv`; section 12r adds `aou_calibration_recal_{ci,bins}.csv`, `aou_recalibration_coefs_binary.csv`, `aou_tier_counts_recal.csv` and `aou_{mcf,km}_by_tier_curves_recal.csv`, section 12r-b adds `aou_calibration_recal_{ci,bins}_all.csv` and `aou_recalibration_coefs_binary_all.csv`, section 12s adds `aou_recal_discrimination.{csv,pdf}`, `aou_recal_strat_{counts,km5,km_curves,mcf_curves,tertile_cuts}.csv` and `aou_recal_strat_{km,mcf}.pdf`, section 12s-b adds `aou_recal_discrimination_recmodels.csv`, section 12t adds `aou_sens_spec_tiers.csv`, `aou_tier_lr.csv` and `aou_brier_recal.csv`, and section 12u adds `aou_riskregression_check.csv` (a `riskRegression::Score` cross-check of the IPCW AUC and Brier score; point estimates, aggregate only). In the tier and group count files (`aou_km_by_tier_5yr_risk.csv`, `aou_tier_counts_recal.csv`, `aou_recal_strat_counts.csv`), a tier or group of 1–19 is written "<20" and the next-smallest in the same group or panel is written "suppressed (complementary)", so the small one cannot be recovered from a published total.

### Step 8. Run `08_ldpred2_weights`

Fits LDpred2-auto weights from occurrence GWAS summary statistics with an LD reference of the GWAS ancestry and aligns them to the stone-former target.

- **Inputs:** the stone-former BEDs (Step 3); `transitions_long_aou.csv` and `cohort_ancestry_aou.csv` (Step 2, working folder); `prs_external_validation/results/aou_prs_genetics_ukbprs_recurrence_p1e-4.csv` (Step 6); the summary statistics per part:
  - Part A: `data/ldpred2/plink_wgs_ksd_no_ksd_gwas_add.txt.gz` (UK Biobank);
  - Part C: `data/sumstats_aou_ksd/aou_ksd_eur.txt.gz` (Step 5), `data/sumstats_newma/newma_xaou_ldsc_eur_ldpred2.txt.gz`, `data/sumstats_cao/cao2025_meta_ldpred2.txt.gz`;
  - Part D: `data/sumstats_aou_ksd/aou_ksd_{afr,amr,eas}.txt.gz` (Step 5);
  - Part E: `data/sumstats_newma/newma_xaou_ldsc_{eas,afr,amr}_ldpred2.txt.gz`.
  The Privé HapMap3 European LD reference (figshare 19213299, 7.7 GB) and the 1000 Genomes phase 3 panels are downloaded by the notebook.
- **Run:** on a Jupyter environment of at least 64 GB RAM, 16 vCPUs and 150 GB disk, run all cells. The GWAS case and control counts are written in the code: UK Biobank in the setup cell, All of Us (from `gwas_sample_sizes_aou.csv`) and the Updated MA in Parts C and D.
- **Outputs (workspace):** bucket `data/ldpred2/`: `ldpred2_weights_ukb_eur.txt`, `ldpred2_aou_{eur,newma_xaou_ldsc_eur,cao_meta}_weights.txt`, `ldpred2_aou_{afr,amr,eas}_weights.txt`, `ldpred2_aou_newma_xaou_ldsc_{eas,afr,amr}_weights.txt` and `aou_prs_ldpred2_ukb_eur.csv` (participant-level).
- **Outputs (aggregate):** `ldpred2_eval_*_aou.*`; `ldpred2_params_aou.csv`, `ldpred2_params_aou_1000g.csv`, `ldpred2_params_aou_newma_anc_1000g.csv`.

### Step 9. Run `09_prs_case_control`

Scores every participant in the `04` case-control sample with each weight set and evaluates each score for occurrence and recurrence; sections 9–10 report the test set of a 70/30 training/test split.

- **Inputs:** `data/ksd_pheno.txt`, `data/covar_ksd_<anc>.txt` (Step 4); `data/pheno_all_stone_formers.tsv`, `data/sumstats/`, `data/prs/<tag>/clumped/` (Step 5); `data/ldpred2/*_weights.txt` (Step 8); `data/prs_external/` and `data/prs_external/prscsx_pop/` (from `summary_stats/prs_weights/`); `aou_phenotype/aou_ag_intervals.parquet`, `ag_pheno_aou.csv`, `data/event_covariates_aou.csv` (Step 2); `data/covar_file.txt` (Step 3); `~/four_model_tables.R`, `~/score_pair_compare.R`, `~/prs_splits.R`, `~/prs_splits_dca.R`, `~/prs_lowrisk_5y.R`, `~/score_ratio_compare.R`. Sources missing from the bucket are skipped and listed.
- **Run:** cell by cell. Section 3 submits one dsub task per chromosome (64 vCPU / 256 GB workers); wait for the jobs, then run sections 5–7b. To keep `13_spare_split_prs`'s split of the EUR stone formers (as reported), run `13` sections 1–2 first, so that `spare_split_work/eur_split.csv` exists in the same folder before section 8b. Then run section 8b and sections 9–10 in order (10f and 10g after 10d; 10i–10m need only section 6, 8b and 10a).
- **Outputs (workspace):** bucket `data/prs_cc/occurrence/` (scores, including `prs_cc_scores_all.csv`); working folder `prs_cc_work/` (participant-level).
- **Outputs (aggregate, for download):** `prs_cc_nvariants_all_aou.csv`, `prs_summary_table_aou.csv`, `four_model_*_aou.csv`, `four_model_pair_compare*_aou.csv`, `prs_splits_*_aou.csv` (including `prs_splits_dca_recurrence_aou.csv`, `prs_splits_dca_rule_boot_recurrence_aou.csv`, `prs_splits_lowrisk5y_recurrence_aou.csv`, `prs_splits_highrisk5y_recurrence_aou.csv`, `prs_splits_stonefree_qba_recurrence_aou.csv`, `prs_splits_rule_accuracy_recurrence_aou.csv`, `prs_splits_eauprs_{metrics,pwp,pwpdca,mcf,counts}_recurrence_aou.csv`, `prs_splits_eauprs_nacurve_recurrence_aou.csv`, `prs_splits_riskgroups_boot_recurrence_aou.csv`, `prs_splits_eauprs_pwp_boot_recurrence_aou.csv`, `prs_splits_eauprs_2plus_counts_recurrence_aou.csv`, `prs_splits_followup_accuracy_boot_recurrence_aou.csv`, `prs_splits_crude_rate_recurrence_aou.csv`, `prs_splits_gap_median_recurrence_aou.csv`, `prs_splits_nagelkerke_r2_aou.csv`), `prs_train_selection_aou.csv`, `prs_train_weights_aou.csv`, and the figures.

### Step 10. Run `10_prs_recurrence_by_ancestry`

Recurrence predicted by the occurrence-GWAS C+T scores in each ancestry, against its own and external weights.

- **Inputs:** `data/prs/<tag>/merged/` (Step 5); `aou_phenotype/aou_ag_intervals.parquet`, `ag_pheno_aou.csv` (Step 2); `data/covar_file.txt` (Step 3); `data/covar_ksd_<anc>.txt` (Step 4); `prs_cc_work/prs_cc_scores_all.csv` (Step 9, working folder), else `data/ldpred2/aou_prs_ldpred2_ukb_eur.csv` (Step 8).
- **Run:** run all cells.
- **Outputs (aggregate):** `prs_recurrence_summary*_aou` tables and figures, uploaded to bucket `data/prs/comparison/`.

### Step 11. Run `11_ct_recurrence_tuning`

C+T tuning for 5-year recurrence over every clumping window × threshold of the Updated MA and UK Biobank EUR scores.

- **Inputs:** `data/prs/{newma_xaou_ldsc_ksd,ukb_eur_ksd_vs_nonksd}/merged/` (Step 5); `transitions_long_aou.csv` (Step 2, working folder), `aou_phenotype/aou_ag_intervals.parquet`, `ag_pheno_aou.csv` (Step 2); `data/covar_ksd_<anc>.txt` (Step 4); `data/covar_file.txt` (Step 3).
- **Run:** run all cells.
- **Outputs:** `prs_ct_recurrence_{binary,recurrent,selection}_aou.csv` and `prs_ct_recurrence_tuning_aou.pdf` (aggregate); bucket `data/prs/aou_prs_ct_tuned.csv` (participant-level, for `12`).

### Step 12. Run `12_recurrence_genetic_subanalyses`

Genetic OR-rules on the EAU-based recurrence classifiers, predicted-pathogenic UMOD carrier rules, and the PRS against age at first stone.

- **Inputs:** from Step 2 in the working folder: `aou_transitions_long.parquet`, `aou_age_at_first_stone_df.parquet`, `overall_person_df.parquet`, `cohort_ancestry_aou.csv`, `cohort_locus_chr16_20381010_aou.csv`, `transitions_long_aou.csv`, `ancestry_preds.tsv`; `data/prs_cc/occurrence/prs_cc_scores_all.csv` (Step 9); `data/prs/aou_prs_ct_tuned.csv` (Step 11); the v9 exome and ACAF genotypes; ClinVar and CADD v1.7 (internet).
- **Run:** run all cells, then set `PV_SET <- "region"` in the carrier OR-rules cell and run that cell and the figures cell again (the first pass uses `"gene"`).
- **Outputs:** `cohort_region_pathogenic_aou.csv` (participant-level, working folder; read by `15`); aggregate `genetic_rules_*_aou.csv`, `umod_pv_<set>_rules_*_aou.csv`, `prs_age_onset*_aou.*`.

### Step 13. Run `13_spare_split_prs`

Split-sample SPARE recurrence PRS in European-ancestry stone formers: a SPARE GWAS on a 70% training set gives LDpred2 and C+T scores, evaluated in the held-out 30%.

- **Inputs:** `ag_pheno_aou.csv`, `aou_phenotype/aou_ag_intervals.parquet` (Step 2); `data/covar_file.txt`, `data/spare_env.tar.gz`, `scripts/spare_per_chr.R` and the stone-former BEDs (Step 3); the European HapMap3 LD reference (reused from `08`'s `ldpred2_work/` if present, else downloaded); `data/ldpred2/aou_prs_ldpred2_ukb_eur.csv` (Step 8); `data/prs_cc/occurrence/prs_cc_scores_all.csv` (Step 9); `~/four_model_tables.R`, `~/prs_splits.R`.
- **Run:** cell by cell. Section 2 writes the split (`spare_split_work/eur_split.csv`, also used by `09` section 8b) and the training-set null model; section 3 submits the SPARE scan (one dsub task per chromosome); run section 4 again until it reports all 22 chromosomes finished; then run the remaining sections in order (section 8 onwards needs `09` section 5).
- **Outputs (workspace):** `spare_split_work/` and bucket `data/spare_results_eur_train/` (participant-level split, null model, scores).
- **Outputs (aggregate, for download):** `spare_split_*_eur` tables and figures (including `spare_split_four_model*_eur.csv`, `spare_split_prs_splits*_eur.csv`).

### Step 14. Run `14_ldpred2_on_ml`

Whether the UK Biobank LDpred2-auto score adds to the non-PRS recurrence models scored by `07`.

- **Inputs:** `aou_predictions__r2py.parquet` and `models_slim/manifest_slim.csv` in the folder `07` ran in (`NB5_DIR`, the working folder by default; the model set `07` ran last); `data/ldpred2/aou_prs_ldpred2_ukb_eur.csv` (Step 8); `prs_external_validation/results/aou_prs_genetics_ukbprs_recurrence_p1e-4.csv` (Step 6, optional); `transitions_long_aou.csv`, `cohort_ancestry_aou.csv` (Step 2, working folder).
- **Run:** run all cells.
- **Outputs (aggregate):** `ldpred2_on_ml_aou.csv`, `ldpred2_on_ml_dca_aou.csv` and two PDF figures.

### Step 15. Run `15_umod`

Participant-level follow-up of rs77924615 (UMOD).

- **Inputs:** `aou_phenotype/aou_transitions_long.parquet`, `aou_phenotype/aou_event_dates_long.parquet`, `ag_pheno_aou.csv` (Step 2); `cohort_region_pathogenic_aou.csv` (Step 12, working folder; section 10); `data/prs_cc/occurrence/prs_cc_scores_all.csv` (Step 9; section 11c); `stone_cohort.py`, `~/four_model_tables.R`, `~/rec_model_set.R`; the v9 ACAF and exome genotypes; the CDR; ClinVar and CADD v1.7 (internet).
- **Run:** set `CDR` and `CDR_INDEX` in the configuration cell and run all cells; run the two section 10 cells again with `PV_SET <- "region"`.
- **Outputs (aggregate):** `umod_*_aou.csv` and PDF figures, every count below 20 suppressed; participant-level frames (`*.parquet`, `cohort_*`) stay in the working folder.

### Step 16. Run `16_slc30a10`

Participant-level follow-up of rs4846607 (SLC30A10).

- **Inputs:** as Step 15 for the recurrence frames and library files; `data/keep_ksd_<anc>.txt` (Step 3); `data/prs_cc/occurrence/prs_cc_scores_all.csv` (Step 9); the v9 ACAF and exome genotypes; the CDR; ClinVar and CADD v1.7.
- **Run:** set `CDR` and `CDR_INDEX` in the configuration cell and run all cells.
- **Outputs (aggregate):** `slc30a10_*_aou.csv` and figures; `slc30a10_ld_<set>.{ld.bin,pvar,afreq}` (in-sample LD for SuSiE); participant-level frames (`*.parquet`) stay in the working folder.

## Files that enter the workbench

| File | Bucket path (or folder) | Comes from | Read by |
|---|---|---|---|
| `lib/*` | Jupyter home folder; `stone_cohort.py` also at the bucket root | this repository, `aou/lib/` | see the library table |
| `ksd_cases.csv`, `ksd_exclude.csv` | `data/` | prepared case lists (above) | `04` |
| `newma_xaou_ldsc_ivw_38.txt.gz` | `data/sumstats_newma/` | local: `summary_stats/prs_weights/10_upload_newma_aou.R` (`upload_aou_ldsc/`) | `05` (`newma_xaou`) |
| `newma_xaou_ldsc_eur_ldpred2.txt.gz` | `data/sumstats_newma/` | local: `summary_stats/prs_weights/10_upload_newma_aou.R` | `08` Part C |
| `newma_xaou_ldsc_{eas,afr,amr}_ldpred2.txt.gz` | `data/sumstats_newma/` | local: `summary_stats/prs_weights/11_upload_newma_aou_anc.R` | `08` Part E |
| `cao2025_meta_ldpred2.txt.gz` | `data/sumstats_cao/` | local: `summary_stats/prs_weights/03_grid_inputs.R` (`upload_aou/`) | `08` Part C |
| `nb13_ct_cao_full_{p1e-06,p5e-08,p1e-04}.txt` | `data/prs_external/` | local: `summary_stats/prs_weights/02_cao_clump_plink.R` | `09` |
| `prscsx_ukb_eur.txt`, `prscsx_cao_ckb_meta.txt` | `data/prs_external/` | local: `summary_stats/prs_weights/05_prscsx_grid_weights.R` | `09` |
| `prscsx_newma_xaou_ldsc_meta.txt` | `data/prs_external/` | local: `summary_stats/prs_weights/08_prscsx_newma_weights.R` (`TARGET=aou`) | `09` |
| `prscsx_newma_xaou_ldsc_{eur,eas,afr,amr}.txt`, `prscsx_cao_ckb_{eur,eas}.txt` | `data/prs_external/prscsx_pop/` | local: `summary_stats/prs_weights/09_prscsx_pop_weights.R` | `09` section 8b |
| `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` (UK Biobank WGS European occurrence GWAS, ADD rows) | `data/ldpred2/` | RAP: `ukb/occurrence_gwas/` (`dx download`), then uploaded | `05` (`ukb_eur`), `08` Part A |
| `ma_ukb_bbj_fg_38.txt.gz` (UKB + BioBank Japan + FinnGen meta-analysis, GRCh38) | Jupyter home folder (not the bucket) | prepared summary statistics | `05` (`ukb_ksd`) |
| slim ML model bundles | `models_slim_sets/<model set>/` (`original_ma`, `icd_pair_ma`, `original_aou`, `icd_pair_aou`) | RAP: `ukb/ml/` step 5, `outputs_<def>/models_slim/` (`dx download`), then uploaded with `wb gsutil cp -r` | `07` |
| `prs_cutpoints.csv` | `models_slim/` (bucket root) or the working folder | the same `models_slim/` bundle (e.g. copy it from `models_slim_sets/icd_pair_ma/`) | `06` |

The model bundles contain no participant-level data. For example:

```bash
BUCKET="$(wb resource resolve --id=bucket)"
wb gsutil -m cp -r models_slim/* "$BUCKET/models_slim_sets/icd_pair_ma/"
wb gsutil cp models_slim/prs_cutpoints.csv "$BUCKET/models_slim/"
```

## Files that leave the workbench

Download aggregate files only (from the Jupyter file browser, after copying them from the bucket with `wb gsutil cp` where needed) and check them for cells below 20 before download.

| From | Files | Goes to | Used by |
|---|---|---|---|
| `02` | `recurrent_event_*_aou.csv` | UK Biobank RAP, working directory of the recurrence-model step (`dx upload`) | `ukb/recurrence_models/recurrent_event_joint.R` |
| `02` | `inter_event_time_km_summary_aou.csv`, `virtual_stone_clinic_recurrence_rates_aou.csv` | RAP, `ukb/ml/` working directory | `ukb/ml/reporting/01_recurrence_levels.R` |
| `02` | the other recurrence-analysis CSVs and figures | local | reported directly |
| `03` | per-chromosome SPARE results (pooled, top-up, AFR/AMR/EAS/EUR); the All of Us IVW and MR-MEGA metas are built from them locally | local `DIR_AOU_GWAS/`: `POOLED_SPARE/`, `POOLED_TOPUP_SPARE/`, `<ANC>_SPARE/` (as `spare_chr<N>.txt.gz` and the chromosome-joined `spare_<anc>_autosomes.txt.gz`, `spare_pooled_autosomes.txt.gz`, `spare_pooled_topup_autosomes.txt.gz`) | `summary_stats/recurrence_gwas/01_aou_spare_ksd_metas.R`, `summary_stats/locus_followup/`, `summary_stats/reporting/` |
| `04` | per-ancestry plink2 results | local `DIR_AOU_GWAS/<ANC>/` (as `chr<N>_<anc>.KSD.glm.logistic.hybrid[.gz]` and the chromosome-joined `ksd_<anc>_autosomes.txt.gz`) | `summary_stats/occurrence_meta/01_harmonise.R`, `summary_stats/recurrence_gwas/01_aou_spare_ksd_metas.R` |
| `04` | EUR plink2 results `chr{1..22}_eur.KSD.glm.logistic.hybrid.gz` | RAP (via local) | `ukb/prs/01_ct_weights.R`, `04_fit_ldpred2_local.R` |
| `04` | chrX results and QC'd chrX summary statistics and tables (`data/ksd_xwas_out/`) | local | reported directly |
| `lib/export_aou_ksd_sumstats.py` | `aou_ksd_sumstats.zip`: per-ancestry occurrence summary statistics (MAF ≥ 1%, MAC ≥ 20) | local | shareable summary statistics |
| `lib/gwas_sample_sizes_aou.R` | `gwas_sample_sizes_aou.csv`: case, control and recurrence counts per GWAS and ancestry | local `DIR_AOU_RES/` | `summary_stats/recurrence_gwas` |
| `07` | aggregate validation results of each model set, renamed `<name>__<model set>.csv`; the paired file | RAP (via local), `ukb/ml/aou_results/<model set>/` and `aou_results/paired/` | `ukb/ml/reporting/` |
| `08` | `data/ldpred2/ldpred2_aou_{eur,afr,amr,eas}_weights.txt` (weights, no participant data), as `ldpred2_aou_<anc>_weights_workbench.txt` | RAP (via local) | `ukb/prs/03_convert_workbench_weights.R` |
| `08` | LDpred2-auto hyperparameters of each weight set: `ldpred2_params_aou.csv`, `ldpred2_params_aou_1000g.csv` and, for the leave-All-of-Us-out meta's per-ancestry fits with 1000 Genomes LD, `ldpred2_params_aou_newma_anc_1000g.csv` | local | supplementary methods (reported by hand) |
| `09` | `prs_splits_dca_recurrence_aou.csv`, `prs_splits_dca_rule_boot_recurrence_aou.csv` | RAP (via local), `ukb/ml/aou_results/prs/` | `ukb/ml/reporting/24_low_risk_summary.R` |
| `09`, `13`, `15`, `16` | aggregate PRS and locus results (four-model tables, splits, curves, EAU × PRS groups, rule and policy accuracy, crude rates and gap times, stone-free bias analysis, Nagelkerke's R², locus tables); 09's training-set C+T selection (`prs_train_selection_aou.csv`) and learned ancestry weights (`prs_train_weights_aou.csv`) | local `DIR_AOU_RES/` | `summary_stats/reporting/`, `summary_stats/locus_followup/` |
| `10`, `11`, `12`, `14` | aggregate sensitivity-analysis tables and figures | local | reported directly |

The chromosome-joined files can be written on the workbench before download, for example for the EUR SPARE scan:

```bash
for c in $(seq 1 22); do
  f="spare_results_eur/spare_chr${c}.txt"
  if [ "$c" -eq 1 ]; then cat "$f"; else tail -n +2 "$f"; fi
done | gzip > spare_eur_autosomes.txt.gz
```

## Outputs passed on

- To `summary_stats/` (local): the per-ancestry occurrence GWAS (`04`) for the meta-analysis, whose leave-All-of-Us-out meta and PRS weights return to `05`, `08` and `09`; the SPARE scans (`03`) and GWAS sample sizes for `recurrence_gwas/`; aggregate PRS and locus results (`09`, `13`, `15`, `16`) for `reporting/` and `locus_followup/`.
- To the UK Biobank RAP (via local): the EUR occurrence GWAS (`04`) and the AoU LDpred2 weights (`08`) for `ukb/prs/`; the external-validation exports (`07`) and PRS decision-curve exports (`09`) for `ukb/ml/reporting/`; the recurrence-phenotype exports (`02`) for `ukb/recurrence_models/` and `ukb/ml/reporting/`.

## Requirements

- **Runtime and tools:** Researcher Workbench `wb` CLI and `gsutil`; R via `rpy2`; `dsub` 0.5.7 for the GWAS and scoring jobs (`03`, `04`, `09`, `13`); `plink2` on the Jupyter VM (`05`, `08`, `12`, `13`, `15`, `16`); `pysam` (`12`, `15`, `16`, installed if missing).
- **R packages:** tidyverse, data.table, survival, coxme, pROC, dcurves, timeROC, bigsnpr, arrow, gtsummary/gt, patchwork; xgboost, randomForest, randomForestSRC, riskRegression and rms (`07`).
- **SPARE** (`JasperHof/SPARE`) in the conda environment built by `03`.
- **`pandas_profiling` (`01`):** not in recent workbench images; install it, or remove the import.
- **External resources:** Privé et al. HapMap3 LD reference (figshare 19213299), 1000 Genomes phase 3, ClinVar (GRCh38 VCF) and CADD v1.7, downloaded by the notebooks.

## Notes

- `05` Step R and `07` section 15 read cells from the saved notebook file, so save the notebook before running them.
- `07` writes its exports without the model-set suffix; add `__<model set>` to each file name when copying them to `ukb/ml/aou_results/<model set>/`.
- `14` reads the predictions of the model set `07` ran last in the same folder.
- Re-running a dsub submit cell skips chromosomes whose outputs are complete.
