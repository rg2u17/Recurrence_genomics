# UK Biobank analyses

Code for the UK Biobank (UKB) part of the project: stone episodes and recurrence, EAU high-risk
ascertainment, the recurrent-event (PWP, frailty, Andersen–Gill) and prognostic-accuracy models,
the KSD occurrence GWAS, polygenic scores, the recurrence machine-learning models and the SPARE recurrent-event
GWAS.
Participant-level data are not included and stay within the UKB Research Analysis Platform (RAP) or the
approved analysis environment.

## Layout

| Folder | Contents |
|---|---|
| `phenotype/` | Metabolic syndrome (ATP III), stone episodes and recurrence (both definitions), EAU criteria at every stone, per-stone covariates, presentation export |
| `recurrence_models/` | Prognostic-accuracy grid search and recurrent-event models, PWP sensitivity analyses, PRS + EAU recurrent-event models, shared helpers |
| `occurrence_gwas/` | KSD vs no-KSD GWAS in European-ancestry participants on the RAP (plink2, WGS BGEN) |
| `prs/` | C+T and LDpred2 scoring in UKB, C+T evaluation and recurrence tuning, four-model tables, low-risk replication (see `prs/README.md`) |
| `ml/` | Recurrence machine-learning pipeline (see `ml/README.md`) |
| `spare_gwas/` | SPARE recurrent-event GWAS on the RAP |
| `rap/` | `run_all.R` (runs the grid, sensitivity and PRS recurrence steps in order) and `install_packages.R` |

## Working directories

The scripts contain no local file paths. UK Biobank files are derived on the RAP and uploaded to the
environment that runs the analysis (for example an RStudio project, or a JupyterLab or RStudio session on
the RAP). Every script reads and writes its data files by bare file name in the current working
directory, and sources other scripts by bare file name.

For each step below, place the scripts it lists in one working directory alongside its input files, and
run them there. A step's outputs land in the same directory; copy the hand-off files that a later step
needs into that step's working directory. Two exceptions:

- `ml/` keeps its own layout (`R/`, `python/`, `reporting/`) and is run from a copy of the `ml/` folder;
  see `ml/README.md`.
- The RAP shell scripts (`occurrence_gwas/01`, `prs/02`, `05`, `08`, `spare_gwas/02`) read the RAP's standard bulk-data
  locations where needed, set as named variables at the top of each script.

## Recurrence definitions

`phenotype/02_recurrence_identification.R` builds stone episodes (codes within 182.5 days of an
episode's first code form one episode) under one of two definitions, chosen with the environment
variable `RECURRENCE_DEFINITION`:

- `original` (default): ICD codes and in-patient diagnosis dates are split into separate long tables
  and joined on participant, so each code takes every diagnosis date the participant has.
- `icd_pair`: each ICD code is dated by the date array at the same position, and all ICD-9 date arrays
  are used.

Both are reported and validated externally (see `ml/`). Run the grid analysis once per definition, each
in its own working directory, e.g. `RECURRENCE_DEFINITION=icd_pair Rscript run_all.R grid`. Then copy each
run's hand-off files into `original/` or `icd_pair/` inside the ML working directory. The PRS analyses
(`prs/`, `recurrence_models/04`) use the original definition.

## Steps

### 1. Grid analysis (recurrence identification, EAU ascertainment, recurrent-event models)

The grid Rmd sources `phenotype/01`–`04` in order; they use the extracts and objects it loads.

- **Place in the working directory.**
  - Scripts: `01_prognostic_accuracy_grid_search.Rmd` and `pwp_reporting.R` (from `recurrence_models/`);
    `01_metabolic_syndrome_atp3.R`, `02_recurrence_identification.R`, `03_pmhx_ascertainment.R`,
    `04_recurrence_event_covariates.R` and `05_export_event_presentation.R` (from `phenotype/`).
  - Inputs: `diet_data_updated__participant.csv`, `gp_data_gp_clinical.csv`, `data_hesin.csv`,
    `data_hesin_diag.csv`, `data_hesin_critical.csv`, `data_hesin_oper.csv`,
    `icd10_upto196_participant.csv`, `icd10_morethan196_participant.csv`, `icd10_extra_participant.csv`,
    `icd9_participant.csv`, `biochem_participant.csv` (see "Prepared inputs").
- **Run:** `Rscript -e 'rmarkdown::render("01_prognostic_accuracy_grid_search.Rmd")'`, or
  `Rscript run_all.R grid` (see "rap/" below). `Rscript 05_export_event_presentation.R` rewrites
  `event_presentation_ukb.csv` without re-knitting the Rmd.
- **Writes.**
  - Hand-offs (participant level): `event_dates_long_ukb.csv`, `transitions_long_ukb.csv`,
    `dates_detailed_ukb.csv`, `event_covariates_ukb.rds`, `pmhx_cleaned_1.rds` … `pmhx_cleaned_4.rds`,
    `age_at_first_stone_df.rds`, `event_presentation_ukb.csv`, `eau_conditions_index_ukb.csv`.
  - Aggregate tables: `prognostic_accuracy_grid_search_results.csv`, `brier_by_definition.csv`,
    `calibration_{brier,groups}_*.csv`, `component_count_*.csv`, `frailty_*_ukb.csv`,
    `pwp_{eau,dca,optimism,per_condition,ph_check,stratum_cindex,stratum_cindex_by_definition,stratum_structure,truncation_sensitivity,lp_horizon_auc}_ukb.csv`,
    `pwp_time_dependent_auc_*.csv`, `recurrent_event_*_ukb.csv` (the UKB files paired in
    `recurrent_event_joint.R`, plus `recurrent_event_mcf_by_components_ukb.csv`), `diet_*_ukb.csv`,
    `age_*_ukb.csv`, `mets_by_age_*.csv`, `eau_metabolic_syndrome_arms_*.csv`,
    `table2_demographics_*.csv`, `supp_table1_components_ukb.csv`, `followup_coverage_ukb.csv`,
    `km_5y_recurrence_by_event_count.csv`, `recurrent_disease_whole_dataset_cindex.csv`,
    `inter_event_time_summary.csv`, `inter_event_time_km_summary.csv`,
    `virtual_stone_clinic_recurrence_rates.csv`.
  - Figures (PDF): `grid_search_*`, `recurrent_disease_*`, `pwp_mcf_*`, `pwp_dca_ukb`,
    `pwp_lp_horizon_auc_ukb`, `diet_*`, `frailty_multivariable_eau_forest_ukb`, `age_*`; and the
    rendered HTML.

`recurrent_event_joint.R` (from `recurrence_models/`) binds the `recurrent_event_*_ukb.csv` files with
their All of Us counterparts (`recurrent_event_*_aou.csv` from `aou/notebooks/02_recurrence_phenotype.ipynb`)
when both sets are in the working directory: `source("recurrent_event_joint.R"); re <- load_recurrent_event()`.

### 2. PWP sensitivity analyses

In the grid step's working directory, after step 1.

- **Place in the working directory:** `02_pwp_uncapped_sensitivity.R`, `03_pwp_presentation_effect.R`,
  `pwp_reporting.R`, and the hand-offs `event_dates_long_ukb.csv`, `transitions_long_ukb.csv`,
  `dates_detailed_ukb.csv`, `event_covariates_ukb.rds`.
- **Run:** `Rscript 02_pwp_uncapped_sensitivity.R`, `Rscript 03_pwp_presentation_effect.R`
  (`PWP_B` sets the bootstrap replicates, default 500).
- **Writes:** `pwp_uncapped_sensitivity_ukb.csv`, `pwp_uncapped_sensitivity_metrics_ukb.csv`,
  `presentation_effect_{hr,by_stone,km,metrics}_ukb.csv`.

### 3. KSD occurrence GWAS (RAP)

The same model and variant filters as the All of Us occurrence GWAS (`aou/notebooks/04_ksd_gwas.ipynb`).

- **Place in the working directory:** `01_ksd_gwas_plink2.sh`, `02_combine_chromosomes.R`, `pheno_allsf_nsf.txt`
  and `ukb_eur_keep.txt` (see "Prepared inputs").
- **Run:** `bash 01_ksd_gwas_plink2.sh`, which reads the DRAGEN WGS BGEN files (`ukb24309_c{CHR}_b0_v1.bgen` and
  `.sample`) from the mounted DRAGEN BGEN bulk folder (set `BGEN_DIR` if the folder differs); then
  `Rscript 02_combine_chromosomes.R`.
- **Writes:** `ukb_chr{1..22}.pheno.glm.logistic.hybrid`; `plink_wgs_ksd_no_ksd_gwas.txt` (every term) and
  `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` (variant terms), used by `prs/` and `summary_stats/`.

### 4. Polygenic scores and the PRS recurrence models

The scoring and evaluation steps are in `prs/` (scripts, inputs and outputs per step in
`prs/README.md`). Then `recurrence_models/04_prognostic_accuracy_with_prs.Rmd`:

- **Place in the working directory.**
  - Scripts: `04_prognostic_accuracy_with_prs.Rmd`, `pwp_reporting.R`, `pwp_prs_delta_c.R`,
    `prs_recurrence_summary.R` (from `recurrence_models/`).
  - Hand-offs (original definition): `transitions_long_ukb.csv`, `dates_detailed_ukb.csv`,
    `event_dates_long_ukb.csv`, `event_covariates_ukb.rds`, `pmhx_cleaned_1.rds`,
    `age_at_first_stone_df.rds`.
  - Inputs: `pheno_allsf_nsf.txt`, `UMOD_collapsed_genotype.csv`, `AoU_score.<p>.profile` and
    `MA_score.<p>.profile`; the C+T grids `AoU_score_{250,500}kb.<p>.profile`,
    `MA_score_{250,500}.<p>.profile`, `AoU_EUR_score_{250,500}kb.<p>.profile`,
    `UKB_EUR_score_{250,500}kb.<p>.profile`; `LDpred2_AoU_EUR_score.sscore`,
    `LDpred2_UKB_EUR_score.sscore`; and `prs_ct_recurrence_selection_ukb.csv` from
    `prs/06_ct_evaluation.Rmd`. Score sets that are missing are skipped.
- **Run:** `Rscript -e 'rmarkdown::render("04_prognostic_accuracy_with_prs.Rmd")'` or `Rscript run_all.R prs`.
- **Writes (aggregate):** `prs_metrics_*_ukb.csv`, `prs_per_event_{metrics,pairs}_*_ukb.csv`,
  `prs_tuned_ct_source_ukb.csv`, `prs_ldpred2_source_ukb.csv`, `prs_pwp_eur_ukb.csv`,
  `prs_recurrence_summary_ukb.csv`, `prs_recurrence_summary_hyperparameters_ukb.csv`,
  `prs_recurrence_mcf_ukb.csv`, `prs_threshold_sensitivity_ukb.csv`, `prs_censoring_aware_metrics_ukb.csv`,
  `prs_age_onset_ukb.csv`, `prs_age_onset_deciles_ukb.csv`, `prs_recurrent_event_*_ukb.csv`,
  `prs_rate_*_ukb.csv`, `pwp_{model_comparison,pairwise_comparison,eau_prs_per_dich}_ukb.csv`,
  `pwp_{dca,optimism,ph_check,stratum_cindex,stratum_structure,truncation_sensitivity}_prs.csv`,
  `pwp_mcf_*_rr.csv`, `frailty_hr_eau_prs_ukb.csv`, `umod_collapsed_*_ukb.csv`, and the PDF figures
  `prs_*`, `pwp_*prs*`, `frailty_hr_forest_ukb`, `umod_collapsed_*`.

### 5. Recurrence machine learning

The pipeline in `ml/`, run from a copy of the `ml/` folder (see `ml/README.md`). It reads the grid
hand-offs of both definitions from `original/` and `icd_pair/` inside that folder.

### 6. SPARE recurrent-event GWAS (RAP)

- **Place in the working directory:** `01_phenotype_and_null_model.R`, `02_genotypes_to_bed.sh`,
  `03_run_spare.R`, and the hand-offs `event_dates_long_ukb.csv` and `transitions_long_ukb.csv` (step 1
  downloads them from the RAP project folder `spare_gwas_ukb/` when they are not in the working
  directory). Set the environment variable `UKB_DATASET` to the project's `.dataset` record.
- **Run:** `Rscript 01_phenotype_and_null_model.R`; `bash 02_genotypes_to_bed.sh` (one Swiss Army Knife
  job per chromosome; genotypes from `GENO_DIR`, by default the RAP bulk folder
  `/mnt/project/Bulk/DRAGEN WGS/DRAGEN population level WGS variants, PLINK format [500k release]`);
  `Rscript 03_run_spare.R`.
- **Writes:** `ukb_spare_covars_raw.csv`, `ag_pheno_ukb.tsv`, `ukb_spare_eids.txt`,
  `obj_null_ukb_eur.rds`, `null_model_summary_ukb.csv` (step 1); `ukb_spare_chr{1..22}.bed/.bim/.fam`
  (step 2, in the project folder `spare_gwas_ukb/bed/`); `spare_ukb_eur_chr{1..22}.txt` and
  `spare_ukb_eur.txt.gz` (step 3). Steps 1 and 3 upload their outputs to `spare_gwas_ukb/` in the RAP
  project, from which the next step reads them.

### rap/: steps 1, 2 and 4 in one working directory

`run_all.R` runs the four `recurrence_models` steps (`grid`, `sensitivity`, `presentation`, `prs`), each in
its own R process, after checking that their inputs are in the working directory. Place `run_all.R` and
`install_packages.R` in a working directory that holds the scripts and inputs of steps 1, 2 and 4, all side by
side, then:

```bash
Rscript install_packages.R                         # once per instance
Rscript run_all.R grid sensitivity presentation    # ~6.5 h; logs in logs/
Rscript run_all.R prs                              # after the prs/ scoring steps
```

The C+T / LDpred2 scoring (`prs/`) and the SPARE GWAS (`spare_gwas/`) are run by hand.

## Hand-off files

Participant-level files must stay on the RAP or in the approved environment.

| File | Written by | Read by | Level |
|---|---|---|---|
| `event_dates_long_ukb.csv` (participant_id, event_num, event_date) | recurrence_models/01 | recurrence_models/02, 03, 04; prs/06, 09, 10; ml; spare_gwas/01 | participant |
| `transitions_long_ukb.csv` (participant_id, transition, from_event_num, time_to_next_years, had_next_event, prior_gap_months, eau_risk, last_date, ...) | recurrence_models/01 | recurrence_models/02, 03, 04; prs/06, 09, 10; ml; spare_gwas/01 | participant |
| `dates_detailed_ukb.csv` (index_date ... fifth_date, n_recurrences) | recurrence_models/01 | recurrence_models/02, 03, 04; ml | participant |
| `event_covariates_ukb.rds` (`m6`, `w30`: per-stone EAU, presentation, interventions, age) | recurrence_models/01 | recurrence_models/02, 03, 04; ml | participant |
| `pmhx_cleaned_1.rds` … `pmhx_cleaned_4.rds` (EAU criteria as of stones 1–4) | recurrence_models/01 | recurrence_models/04; ml | participant |
| `age_at_first_stone_df.rds` | recurrence_models/01 | recurrence_models/04; prs/06, 09, 10; ml | participant |
| `event_presentation_ukb.csv` | recurrence_models/01 (or phenotype/05) | ml | participant |
| `eau_conditions_index_ukb.csv` | recurrence_models/01 | not read by released code | participant |
| `ag_pheno_ukb.tsv`, `ukb_spare_eids.txt`, `obj_null_ukb_eur.rds` | spare_gwas/01 (RAP project folder `spare_gwas_ukb/`) | spare_gwas/02, 03 | participant |
| `*.profile`, `*.sscore` | prs/02, 05, 08 (RAP) | prs/06, 09, 10; recurrence_models/04; ml | participant |
| `prs_ct_recurrence_selection_ukb.csv` | prs/06 | recurrence_models/04 | aggregate |
| `recurrent_event_*_ukb.csv`, `prs_recurrent_event_*_ukb.csv` | recurrence_models/01, 04 | `recurrent_event_joint.R` | aggregate |
| `plink_wgs_ksd_no_ksd_gwas.txt`, `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` | occurrence_gwas/02 | prs/01, 04; `summary_stats/` | aggregate |
| `spare_ukb_eur.txt.gz` | spare_gwas/03 | released summary statistics | aggregate |

Aggregate CSV/PDF/HTML outputs may leave the RAP under the UK Biobank rules; check tables for small cells
first.

## Prepared inputs (no released code produces them)

**UK Biobank Table Exporter / record-table extracts** (column names are those the exporter writes; the R
code applies `janitor::clean_names()` where noted in the scripts):

| File | Contents (UK Biobank field) |
|---|---|
| `diet_data_updated__participant.csv` | participant id, sex (31), year (34) and month (52) of birth, age at recruitment (21022), touchscreen diet at instance 0: water (1528), salt added (1478), fresh fruit (1309), cooked vegetables (1289), salad / raw vegetables (1299), beef (1369), lamb (1379), pork (1389), processed meat (1349), oily fish (1329), cheese (1408), tea (1488), coffee (1498) |
| `biochem_participant.csv` | participant id, sex (31), waist circumference (48), BMI (21001), HDL cholesterol (30760), triglycerides (30870), instances 0–3, headers `<Field> \| Instance N` |
| `gp_data_gp_clinical.csv` | primary-care clinical events (42040): participant_id, date_clinical_code_was_entered, read_v2_code, ctv3_read_v3_code, value_recorded_1..3 |
| `data_hesin.csv`, `data_hesin_diag.csv`, `data_hesin_critical.csv`, `data_hesin_oper.csv` | HES record tables; `data_hesin_oper.csv` supplies participant_id, date_of_operation, operative_procedures_opcs3, operative_procedures_opcs4 (the other three are loaded by the grid Rmd) |
| `icd10_upto196_participant.csv`, `icd10_morethan196_participant.csv` | diagnoses ICD-10 (41270) as one `\|`-separated field, with date of first in-patient diagnosis (41280) arrays, split over two exports |
| `icd10_extra_participant.csv` | main ICD-10 diagnoses (41202) with date arrays (41262) |
| `icd9_participant.csv` | ICD-9 diagnoses (41271) with dates (41281) and main ICD-9 diagnoses (41203) with dates (41263) |

**Other prepared inputs**

- `pheno_allsf_nsf.txt`: whole-cohort stone-former phenotype with covariates — `FID`, `IID`,
  `pheno` (1 = stone former, 0 = not), `age_at_recruitment`, `sex`, `genetic_principal_components_array_1`
  … `_10`, `missingness`, `genotype_measurement_batch`, `genetic_sex`.
- `UMOD_collapsed_genotype.csv`: per-participant UMOD rare-variant carrier status — an id column
  (`participant_id`, `eid`, `iid`, `f.eid` or `id`), `LikelyPathogenic_carrier`, `VUS_high_interest_carrier`
  (≥ 1 = carrier).
- `ukb_eur_keep.txt`: the European-ancestry participants of the occurrence GWAS (`FID`, `IID`).
- Genotypes on the RAP: DRAGEN WGS BGEN files per chromosome (occurrence GWAS), DRAGEN WGS PLINK 2 files per
  chromosome (`ukb24308_c{CHR}_b0_v1`, SPARE GWAS) and
  the genome-wide GRCh38 PLINK bfile used for scoring (`prs/`).
- C+T score files with no producing commands here: `AoU_score.<p>.profile`, `MA_score.<p>.profile`,
  `AoU_score_<clump>kb.<p>.profile`, `MA_score_<clump>.<p>.profile` (see `prs/README.md` for the full
  list of score and weight inputs).
- The project `.dataset` record on the RAP (`UKB_DATASET`), from which `spare_gwas/01` extracts sex,
  genetic sex, birth year/month, genetic ethnic grouping (22006), PCA use (22020), heterozygosity outlier
  (22027), PCs 1–5 (22009), date of death (40000) and date lost to follow-up (191).

## Requirements

- R with the packages in `rap/install_packages.R`; `prs/` and `ml/` list their own. pandoc for
  rendering the Rmd files (bundled with RStudio).
- SPARE (<https://github.com/JasperHof/SPARE>), installed from GitHub by `spare_gwas/01` and `03`.
- On the RAP: the `dx` toolkit, Swiss Army Knife, PLINK 1.9 / 2.
- Memory: the grid step peaks at about 40 GB RAM (the per-stone EAU ascertainment is the slowest part, about
  4 of 6.5 hours); use an instance with at least 64 GB (128 GB, e.g. `mem3_ssd1_v2_x16`, is safer) and enough
  local disk for the GP extract. `awk` must be on the PATH (GP BMI pre-filter in `phenotype/01`).
