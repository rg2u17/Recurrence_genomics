# UK Biobank recurrence ML models

Develops and internally validates the kidney stone recurrence prediction models in UK Biobank, exports the
models that are externally validated in All of Us (`aou/notebooks/07_ml_external_validation.ipynb`), and
draws the reported figures and tables from the UK Biobank results and the aggregate All of Us exports. Every
step, the reporting scripts included, runs on the UK Biobank Research Analysis Platform (RAP). The pipeline is
run once per recurrence definition:

| Definition | Config (`ML_SIDE_CONFIG`) | Hand-offs read from | Folders written |
|---|---|---|---|
| Original | `config_original.R` | `original/` | `inputs_original/`, `cache_original/`, `ml_cache_original/`, `outputs_original/` |
| ICD-pair | `config_icd_pair.R` | `icd_pair/` | `inputs_icd_pair/`, `cache_icd_pair/`, `ml_cache_icd_pair/`, `outputs_icd_pair/` |

The two runs differ only in the recurrence definition. Both fix the PRS threshold at p < 0.001 and run
prediction instability outside the knit.

## Layout

```
ml/
├── recurrence_ml_pipeline.Rmd   the pipeline (one knit per definition)
├── config.R                     settings shared by both definitions
├── config_original.R            original definition
├── config_icd_pair.R            ICD-pair definition
├── R/ml_00 … ml_30, ml_dr.R     pipeline stages and analysis/figure functions
├── R/run_*.R                    post-knit runners
├── R/slim_model_bundles.R, make_prs_cutpoints.R, export_pwp_baseline.R
│                                model export for All of Us
├── R/ss_validation_tte.R        external-validation sample size (time-to-event)
├── python/dl_weights.py         DeepHit/DeepSurv weight extraction and numpy scoring
└── reporting/                   figure and table scripts for the reported results
                                 (26_top_predictors_xlsx.py needs Python with openpyxl)
```

## Before you start

### Session and packages

- A RAP JupyterLab or RStudio session set up as in [`ukb/README.md`](../README.md) ("Before you start"),
  with `BASE`, `CODE` and `PROJ` set. The model fits use `cfg$NTHREAD` = all cores but one.
- R with: tidyverse, data.table, survival, randomForestSRC, randomForest, ranger,
  xgboost, caret, mice, recipes, pROC, timeROC, cutpointr, coxme, glmnet, Boruta, uwot, fastshap, iml,
  gt, kableExtra, knitr, rmarkdown, cli, reticulate, survivalmodels, dcurves, pmsampsize, pmvalsampsize,
  ggrepel, patchwork, scales; for the reporting figures also ggh4x, gtable, hexbin and ragg. `load_ml_packages()`
  installs missing CRAN packages from the pipeline's list when it can.
- DeepHit/DeepSurv: a conda environment named `r-pycox` (used through reticulate) with `pycox`, `torch`,
  `torchtuples` and `numpy<2`. If it cannot be set up, `cfg$RUN_DL` is set to `FALSE` and those cells are
  skipped.
- `python/dl_weights.py` is run as a subprocess by the scorer and the export. It needs `numpy`, plus
  `torch` to extract weights. The Python used is `RETICULATE_PYTHON`, else
  `~/.virtualenvs/r-reticulate/bin/python`, else `python3`.
- `reporting/26_top_predictors_xlsx.py` needs Python with `openpyxl`.

### Working directory

Run everything from a copy of the `ml/` folder: that copy is the working directory. The code is sourced
relative to it (`config*.R`, `R/`, `python/`, `reporting/`), and the scripts contain no file paths.
Data files are read by bare name from the working directory or from the relative subfolders below, and
every cache and output is written to relative subfolders that the pipeline creates. `ML_SIDE_CONFIG`
(`config_original.R` or `config_icd_pair.R`) chooses the recurrence definition's settings; the runners need
it set (except `run_eau_head_to_head_ukb.R` and `run_calibration_ci_ukb.R`, which read both definitions).

Before running, the working directory holds:

```
ml/                                   (the copy of this folder)
├── diet_data_updated__participant.csv, diet_data_updated__death.csv, fluid_table.csv,
│   extra_fluid_participant.csv, biochem_participant.csv, additional_bloods_participant.csv,
│   pheno_allsf_nsf.txt                                            UK Biobank extracts
├── MA_score.<p>.profile, AoU_score.<p>.profile (REC_score.<p>.profile optional)   PRS profiles
├── original/                         grid hand-offs, original definition
├── icd_pair/                         grid hand-offs, ICD-pair definition
├── aou_results/<model set>/, aou_results/paired/                 All of Us exports, for reporting
├── aou_results/prs/                  polygenic score results, for reporting/24
└── inter_event_time_km_summary_aou.csv, virtual_stone_clinic_recurrence_rates_aou.csv,
    thesis_anyevent_tdauc5y.csv                                    aggregate tables, for reporting
```

Set it up (the extracts and profiles come from `$PROJ/extracts/`, the hand-offs from the two grid runs of
`ukb/README.md` step 1):

```bash
cp -r $CODE/ml $BASE/ml && cd $BASE/ml
for f in diet_data_updated__participant.csv diet_data_updated__death.csv fluid_table.csv \
         extra_fluid_participant.csv biochem_participant.csv additional_bloods_participant.csv \
         pheno_allsf_nsf.txt; do dx download "$PROJ/extracts/$f"; done
dx download "$PROJ/extracts/MA_score.*.profile" "$PROJ/extracts/AoU_score.*.profile"
for DEF in original icd_pair; do
  mkdir -p $DEF
  dx download $PROJ/grid_$DEF/{transitions_long_ukb.csv,dates_detailed_ukb.csv,event_dates_long_ukb.csv,event_presentation_ukb.csv,event_covariates_ukb.rds,pmhx_cleaned_1.rds,pmhx_cleaned_2.rds,pmhx_cleaned_3.rds,pmhx_cleaned_4.rds,age_at_first_stone_df.rds} -o $DEF/
done
```

In a later session, also restore the folders already written: `dx download -r $PROJ/ml/<folder>` for each of
`inputs_<def>`, `cache_<def>`, `ml_cache_<def>` and `outputs_<def>` (saved at the end of step 9).

### Inputs

- **UK Biobank extracts**, in the working directory:
  - `diet_data_updated__participant.csv`: diet; also year/month of birth and age at recruitment.
  - `diet_data_updated__death.csv`
  - `fluid_table.csv`
  - `extra_fluid_participant.csv`
  - `biochem_participant.csv`
  - `additional_bloods_participant.csv`
- **PRS profiles** (PLINK `--score` output), in the working directory. These are prepared inputs: no
  released code produces them (see `ukb/README.md`, "Prepared inputs").
  - `MA_score.<p>.profile` for p = 0.001, 0.05, 0.1, 0.3: the meta-analysis score used for training.
  - `AoU_score.<p>.profile` for p = 0.001, 0.05, 0.1, 0.2: the All of Us-discovered score, used for the
    test-set portability check.
  - `REC_score.<p>.profile` files are used only if present.
- **Hand-offs from the grid analysis** (`ukb/recurrence_models/01_prognostic_accuracy_grid_search.Rmd`), run
  once per definition (see `ukb/README.md`): each definition's `transitions_long_ukb.csv`,
  `dates_detailed_ukb.csv`, `event_dates_long_ukb.csv`, `event_presentation_ukb.csv`, `event_covariates_ukb.rds`,
  `pmhx_cleaned_1.rds` … `pmhx_cleaned_4.rds` and `age_at_first_stone_df.rds`, in `original/` and
  `icd_pair/`. The knit copies these files, the PRS profiles and `pheno_allsf_nsf.txt` into
  `inputs_<definition>/`, and copies them again whenever the source is newer.

### Prepared inputs (no released code produces these)

| File | Location | Used by |
|---|---|---|
| `pheno_allsf_nsf.txt` (stone-former phenotype file) | working directory | copied by `bootstrap_inputs()`; no stage reads it |
| `thesis_anyevent_tdauc5y.csv`: 5-year cumulative/dynamic AUC, UKB test and All of Us, any-event and 1st stone. Columns `definition, analysis, model, label, UKB_holdout_tdAUC5y, UKB_n, UKB_events, AoU_tdAUC5y, AoU_n, AoU_events` | working directory | `reporting/09_anyevent_tdauc.R` |
| All of Us external-validation exports from `07_ml_external_validation` (aggregate, small cells suppressed): `<name>{_eur}__<model set>.csv` for each model set, including the EAU head-to-head exports `aou_eau_head_to_head{,_reclass}`, and `aou_model_set_paired_<original set>_vs_<ICD-pair set>.csv` | `aou_results/<model set>/` (one subfolder per model set, e.g. `aou_results/original_ma/`), and `aou_results/paired/` for the paired file | `reporting/06`–`13`, `18`–`25`, `29`, `30`, `34`, `35` |
| Polygenic score results: `prs_splits_dca_recurrence_aou.csv` and `prs_splits_dca_rule_boot_recurrence_aou.csv` from `aou/notebooks/09_prs_case_control.ipynb` (sections 10c, 10h), and `recurrence_riskgroups_5y_values.csv` from `summary_stats/reporting/fig07a_risk_groups_5y.R` | `aou_results/prs/` (`PRS_AOU_DIR`, `PRS_RISK5_FILE` in `reporting/config_local.R`) | `reporting/24_low_risk_summary.R` |
| All of Us recurrence-phenotype exports from `02_recurrence_phenotype`: `inter_event_time_km_summary_aou.csv`, `virtual_stone_clinic_recurrence_rates_aou.csv` | working directory | `reporting/01_recurrence_levels.R` |
| `phantom_events_icd10_chapters.csv`, `phantom_events_top_icd10_codes.csv`, `nelson_aalen_1_vs_2plus_ukb_both_defs.{csv,pdf}`, `mcf_from_1st_stone_ukb_vs_aou.csv`: aggregate tables comparing the two definitions | `figures_adhoc/` | not read by any script |

The model-set labels of the All of Us exports (the `aou_results/` subfolder names) are set in
`reporting/config_local.R` (`AOU_MODEL_SETS`: `original_ma`, `icd_pair_ma`).

## Steps

All commands run in the working directory (`$BASE/ml`). Set the definition once, e.g.
`export ML_SIDE_CONFIG=config_original.R`, run steps 1–7 and 9, then repeat with `config_icd_pair.R`; step 8
runs once both definitions are done, and step 10 last. `<def>` below is `original` or `icd_pair`.

### Step 1. Knit the pipeline

Builds the features and outcomes, fits every model cell, validates on the hold-out splits and exports the
full model bundles.

**Inputs:** the UK Biobank extracts, the PRS profiles, `pheno_allsf_nsf.txt` and the hand-offs in `<def>/`.

**Run:**

```bash
export ML_SIDE_CONFIG=config_original.R          # then config_icd_pair.R
Rscript -e 'rmarkdown::render("recurrence_ml_pipeline.Rmd", output_file = paste0("recurrence_ml_pipeline_", sub("^config_(.*)[.]R$", "\\1", Sys.getenv("ML_SIDE_CONFIG")), ".html"))'
```

**Outputs:** `inputs_<def>/` (copies of the inputs), the stage caches `cache_<def>/01_…`–`11_…`
(e.g. `04_ag_intervals.csv`, `07_clean.csv`, `07b_clean_dr.csv`, `09_registry.rds`,
`10_holdout_metrics.csv`, `10_cindex_comparison.csv`, `11_predictions.rds`), model cells
`ml_cache_<def>/cvres_*.rds`, figures and tables in `outputs_<def>/` (including
`effect_sizes_pwp_logistic.csv`), full model bundles in `outputs_<def>/models/`, DeepHit/DeepSurv
checkpoints in `outputs_<def>/dl_checkpoints/`, and `recurrence_ml_pipeline_<def>.html`.

### Step 2. Collect predictions

**Inputs:** `cache_<def>/` (`04_ag_intervals.csv`, `07_clean.csv`, `07b_clean_dr.csv`, `09_registry.rds`).

**Run:**

```bash
Rscript R/run_collect_predictions.R
```

**Outputs:** `cache_<def>/11_predictions.rds` (every registry cell, test split).

### Step 3. Draw the decision curves

Every UK Biobank decision curve with the EAU comparators and the best 2–3 models; refits nothing.

**Inputs:** `cache_<def>/` (including `11_predictions.rds`).

**Run:**

```bash
Rscript R/run_dca_ukb.R
```

**Outputs:** `outputs_<def>/dca_per_event.*`, `dca_any_event.*`, `*_model_rank.csv`, `pwp_dca.*`,
`two_vs_one_cut_dca.pdf` and `cache_<def>/25_two_vs_one_cut_dca.csv`.

### Step 4. Run the primary analysis and the two-threshold risk groups

**Inputs:** `cache_<def>/` (`07b_clean_dr.csv`, `04_ag_intervals.csv`, `09_registry.rds`,
`10_holdout_metrics.csv`).

**Run:**

```bash
Rscript R/run_primary.R
```

**Outputs:** `cache_<def>/25_*.csv` (e.g. `25_primary_delta_cindex.csv`, `25_two_vs_one_cut.csv`,
`25_two_threshold_cuts.csv`) and `outputs_<def>/primary_delta_cindex.pdf`, `two_vs_one_cut*.pdf`.

### Step 5. Export the slim bundles for All of Us

Makes the model bundles small and free of participant rows (see "Notes", export), adds the PRS cut-points
(`R/make_prs_cutpoints.R`, run by `slim_all_bundles()`) and the PWP baseline cumulative hazards.

**Inputs:** `outputs_<def>/models/` and `cache_<def>/` (`10_holdout_metrics.csv`, `25_two_threshold_cuts.csv`,
`03_genetics.csv`, `04_outcomes.csv`, `06_best_prs.txt`).

**Run:**

```bash
Rscript -e 'source("config.R"); source(Sys.getenv("ML_SIDE_CONFIG")); source("R/ml_00_utils.R"); source("R/ml_09_modelling.R"); source("R/slim_model_bundles.R"); slim_all_bundles()'
Rscript R/export_pwp_baseline.R
```

**Outputs:** `outputs_<def>/models_slim/`: the slim bundles, `manifest_slim.csv`, the feature and genetics
contracts, `operating_points.csv`, `tier_cuts.csv`, `two_threshold_cuts.csv`, `prs_cutpoints.csv`,
`pwp_baseline_cumhaz.csv` and the shared R/Python helpers. This folder goes to the All of Us workspace bucket
as `models_slim_sets/<model set>/` (`original_ma`, `icd_pair_ma`; `*_aou` for the sets trained with the
All of Us-discovered PRS), where `07_ml_external_validation` reads it. It is saved to the project with the rest
of `outputs_<def>/` at the end of step 9 and downloaded from there (`ukb/README.md`, "Outputs passed on").

### Step 6. Estimate prediction instability

Runs every instability refit for the definition: the primary model `pwp_gt_all_portable_prs_ag` (bootstrap,
B = `cfg$INSTAB_B` = 200), the per-outcome tree winners (out-of-bag, B = 200) and the other tree models
shipped to All of Us (out-of-bag, B = `cfg$INSTAB_B_AOU` = 100), each in its own R process via
`R/run_instability.R` (resumable). The two logistic regressions of the main figures (first stone and pooled
any stone) are then run with B = 200 (bootstrap), and `R/run_instability_plotdata.R` writes the per-interval
plot data of the supplementary instability figures from the cached refits (it fits nothing, and skips a model
whose refits are not all cached): by default for the two logistic regressions and the primary model, then for
the pooled any-stone XGBoost + PRS and XGBoost-AG + PRS models (out-of-bag).

**Inputs:** `outputs_<def>/models_slim/manifest_slim.csv` (so it runs after step 5) and
`cache_<def>/10_holdout_metrics.csv`.

**Run:**

```bash
Rscript R/run_instability_set.R
for KEY in glm_all_portable_from_event1_rec_def1 glm_all_portable_from_eventAny_rec_def1; do
  Rscript R/run_instability.R $KEY 200 bootstrap
done
Rscript R/run_instability_plotdata.R
Rscript R/run_instability_plotdata.R xgb_all_portable_prs_from_eventAny_rec_def1:oob xgb_ag_all_portable_prs_ag:oob
```

**Outputs:** the refits in `cache_<def>/26_instability/<key>/` (participant level), the summaries
`cache_<def>/26_instability_*` (including `26_instability_calibration_<key>.csv`),
`outputs_<def>/instability_*.pdf`, and the plot data `cache_<def>/26_instability_plotdata_<key>[_oob].rds`
(participant level). The logistic-regression refits can run as parallel chunks (e.g. `1 100` and `101 200`),
as described under "Notes".

### Step 7. Compare the model categories and draw the risk-tier curves

**Inputs:** `cache_<def>/`; for the tier curves, `outputs_<def>/models_slim/operating_points.csv` and
`tier_cuts.csv` (step 5).

**Run:**

```bash
Rscript R/run_category_cd.R
Rscript R/run_tier_curves.R
Rscript R/run_category_replot.R [folder]     # optional: redraws the category figures from CSVs only
```

`run_category_replot.R` takes an optional All of Us folder of `aou_category_comparison*.csv` files (e.g.
`aou_results/<model set>`). The knit's tier summaries (stage-17 chunk: `km_by_tier*.pdf`,
`km_by_tier_5yr_risk*.csv` including `km_by_tier_5yr_risk_any_event.csv`, the sens/spec MCF by tier,
`selection_rule_audit.csv` and `selection_rule_statement.txt`) are drawn only when `outputs_<def>/models_slim/tier_cuts.csv` and
`operating_points.csv` exist, so knit again after step 5 (step 1 command; the stages and model cells are
read from the caches).

**Outputs:** `outputs_<def>/category_comparison.pdf`, `category_comparison_all_models.pdf`,
`category_comparison_binary_k1.csv`, `category_comparison_binary_k1_completecase.csv`; the tier-curve figures
and curves (`ukb_km_by_tier_curves.csv`, `ukb_mcf_by_tier_curves.csv`,
`ukb_mcf_by_operating_point_curves.csv`, PDFs) in `outputs_<def>/`.

### Step 8. Compare with EAU and compute calibration CIs (both definitions)

Once both definitions have finished steps 1–5:

- `R/run_eau_head_to_head_ukb.R`: every binary 5-year model (≥ 1 further stone) against EAU high risk on the
  same rows of the test split. Reads `cache_original/` and `cache_icd_pair/` (`11_predictions.rds`,
  `07b_clean_dr.csv`).
- `R/run_calibration_ci_ukb.R`: calibration-in-the-large, slope and O/E with bootstrap CIs (B = 500), and
  decile calibration, for every exported binary model on the test split. Reads
  `cache_<def>/11_predictions.rds` and `outputs_<def>/models_slim/manifest_slim.csv` of both definitions.

**Run:**

```bash
Rscript R/run_eau_head_to_head_ukb.R
Rscript R/run_calibration_ci_ukb.R
```

**Outputs:** `figures_adhoc/eau_head_to_head_ukb_metrics.csv`, `figures_adhoc/eau_head_to_head_ukb_reclass.csv`;
`outputs_<def>/calibration_ci_ukb.csv`, `calibration_bins_ukb.csv`.

### Step 9. Run the recurrent-event calibration, concordance statistics, decision-curve CIs and nested CV

Per definition, after step 5. Each reads `cache_<def>/` (`07b_clean_dr.csv`, `04_ag_intervals.csv`,
`09_registry.rds`) and refits nothing except where stated:

- `R/run_uno_cindex_ukb.R`: the stratified gap-time Harrell's C comparison with EAU at 5 years (primary
  discrimination analysis, with bootstrap CIs of the model and EAU C) and its Uno's C version (sensitivity);
  refits the EAU-only reference, as step 4. `UNO_B` (default `cfg$B_BOOT`) and `UNO_KEYS` (comma list;
  default all recurrent-event models). Writes `outputs_<def>/uno_delta_cindex.csv`.
- `R/run_kim_cindex_ukb.R`: Kim's recurrent-event C of every recurrent-event model vs EAU (sensitivity),
  whole follow-up and 5 years. `KIM_KEYS` (comma list) and `KIM_BCHECK` (bootstrap SE check of the primary,
  default 200). Writes `outputs_<def>/kim_delta_cindex.csv`. `R/run_kim_jackknife_ukb.R` checks its standard
  errors against resampling (`outputs_<def>/kim_se_check.csv`).
- `R/run_recurrent_calibration_ukb.R`: count-scale calibration (primary recurrent-event calibration), 5-year
  risk calibration as is and recalibrated on the calibration split, and decision curves. `RC_B` (bootstrap
  replicates, default 200) and `RC_M` (Monte Carlo paths per participant, default 1000). The count-scale tiers
  use `cache_<def>/25_two_threshold_cuts.csv` (step 4). Writes `outputs_<def>/recurrent_calibration_*`,
  `recurrent_recalibration_coefficients.csv`, `recurrent_count_calibration*`, `recurrent_dca.*`.
- `R/run_nested_cv_primary.R`: adds the primary model and its no-PRS version to
  `outputs_<def>/nested_cv_{folds,summary}.csv` (refits inside the training split only).
- `R/run_dca_ci_ukb.R`: bootstrap CIs (B = 500) of net benefit and paired net-benefit differences at
  5–20% for the three decision-curve models (1st-stone and any-event logistic regression, PWP gap-time +
  PRS); also reads `11_predictions.rds`, the model cells in `ml_cache_<def>/` and the hand-offs in
  `inputs_<def>/`. Writes `outputs_<def>/dca_ci_ukb.csv`.
- `R/run_anyevent_k123_ukb.R`: any-event logistic regression and XGBoost trained on >= 2 and >= 3 further
  stones within 5 years (the >= 1 model's participant split and CV folds imposed; CV over the learner's grid,
  so it is slow), against the deployed >= 1 model applied unchanged, IPCW AUC with a paired bootstrap
  (`K123_B`, default 500). Also reads the model cells in `ml_cache_<def>/` and the hand-offs in
  `inputs_<def>/`. Writes `outputs_<def>/anyevent_k123_auc.csv`.
- `R/run_prs_stone_interaction_ukb.R`: PRS x stone-number interaction in the PWP gap-time + PRS model (refit of
  the published model on its training frame, checked against the cached coefficients; linear-trend and
  heterogeneity tests). Reported for the ICD-pair definition. Writes
  `outputs_<def>/prs_stone_interaction.csv` and `prs_stone_interaction_tests.csv`.
- `R/run_cox_rec1_ukb.R` (ICD-pair definition only, `ML_SIDE_CONFIG=config_icd_pair.R`): Cox regression versions (`cox_*`) of the six logistic regression models for >= 1
  further stone (time to the next stone; same predictors, split, imputation and Platt step; Breslow 5-year
  risk), compared with the logistic models on the internal test split (`COX_B`, default 500). Writes
  `outputs_icd_pair/models_slim_cox/` (`models_slim/` plus the six `cox_*` bundles; uploaded to All of Us in
  place of `models_slim/` for the ICD-pair definition), `cox_rec1_vs_glm_ukb.csv` and
  `cox_rec1_coefficients_ukb.csv`, and the test-split predictions to `cache_icd_pair/11_predictions_cox.rds`
  (participant level).

**Run**, then save the definition's folders to the project:

```bash
Rscript R/run_uno_cindex_ukb.R
Rscript R/run_kim_cindex_ukb.R
Rscript R/run_kim_jackknife_ukb.R
Rscript R/run_recurrent_calibration_ukb.R
Rscript R/run_nested_cv_primary.R
Rscript R/run_dca_ci_ukb.R
Rscript R/run_anyevent_k123_ukb.R
Rscript R/run_prs_stone_interaction_ukb.R   # reported for the ICD-pair definition
Rscript R/run_cox_rec1_ukb.R                 # ICD-pair definition only (ML_SIDE_CONFIG=config_icd_pair.R)
DEF=${ML_SIDE_CONFIG#config_}; DEF=${DEF%.R}
for d in inputs_$DEF cache_$DEF ml_cache_$DEF outputs_$DEF; do dx upload --brief -r --parents --path $PROJ/ml/ $d; done
```

`dx upload -r` adds files beside any already in the project folder; remove an older copy of a folder
(`dx rm -r $PROJ/ml/<folder>`) before uploading it again.

### Step 10. Run the reporting scripts

Draws the reported tables and figures from the UK Biobank results of both definitions and the aggregate All of
Us exports.

**Inputs:** the folders of steps 1–9 for both definitions; the All of Us exports and prepared tables, uploaded
from the local machine to `$PROJ/ml/` (`ukb/README.md`, "Uploaded to the RAP") and copied into the working
directory:

```bash
dx download -r $PROJ/ml/aou_results
dx download $PROJ/ml/{inter_event_time_km_summary_aou.csv,virtual_stone_clinic_recurrence_rates_aou.csv,thesis_anyevent_tdauc5y.csv}
```

**Run:** `reporting/01_recurrence_levels.R` first, then `02`–`35` in any order, then the original-definition
calibration and instability figures, the European-ancestry paired comparison and the XLSX table:

```bash
for f in reporting/[0-9]*.R; do Rscript "$f"; done
FIG_SET=original Rscript reporting/21_calibration.R
FIG_SET=original Rscript reporting/27_instability_models.R
S4_POP="EUR only" Rscript reporting/35_definition_paired_forest.R
python3 reporting/26_top_predictors_xlsx.py
dx upload --brief -r --parents --path $PROJ/ml/ report figures_adhoc
```

**Outputs:** tables (HTML, CSV, XLSX) and figures (PDF; PNG for `19`–`24` and `27`–`35`) in `report/`;
`figures_adhoc/`.
These are aggregate and are downloaded to the local `DIR_UKB_RES` after a small-cell check.

| Script | Reads | Writes (in `report/`) |
|---|---|---|
| `01_recurrence_levels.R` | `cache_<def>/04_ag_intervals.csv`; `inter_event_time_km_summary_aou.csv`, `virtual_stone_clinic_recurrence_rates_aou.csv` | `figures_adhoc/recurrence_levels_ukb_vs_aou.csv` |
| `02_ukb_primary.R` | `cache_<def>/25_primary_delta_cindex.csv`, `25_two_vs_one_cut.csv`; `outputs_<def>/kim_delta_cindex.csv` | `ukb_primary_cindex`, `ukb_sensitivity_kim_cindex`, `ukb_two_vs_one_cut` |
| `03_ukb_winners.R` | `cache_<def>/10_holdout_metrics.csv` | `ukb_winners` |
| `04_ukb_dca.R` | `outputs_<def>/dca_*.csv`, `pwp_dca.csv`; `cache_<def>/25_two_vs_one_cut_dca.csv` | `ukb_dca_net_benefit` and the UK Biobank decision-curve figures |
| `05_instability.R` | `cache_<def>/26_instability_*` | `instability_primary*`, `instability_trees*` |
| `06_aou_primary.R` | `aou_results/<model set>/aou_primary_delta_cindex{,_eur}__*.csv`, `aou_kim_delta_cindex{,_eur}__*.csv`, `aou_two_vs_one_cut{,_eur}__*.csv`; `cache_<def>/25_primary_delta_cindex.csv`; `outputs_<def>/kim_delta_cindex.csv` | `aou_primary_cindex`, `aou_sensitivity_kim_cindex`, `aou_two_vs_one_cut` |
| `07_aou_binary.R` | `aou_results/<model set>/aou_external_validation_metrics{,_eur}__*.csv` | `aou_binary_*` |
| `08_category.R` | `outputs_<def>/category_comparison_binary_k1.csv`; `aou_results/<model set>/aou_category_{comparison,eau_tests,verdict}__*.csv` | `category_comparison_<def>`, `aou_category_eau_tests`, `aou_category_verdict` |
| `09_anyevent_tdauc.R` | `thesis_anyevent_tdauc5y.csv` | `anyevent_tdauc5y` |
| `10_aou_calibration_km.R` | `aou_results/<model set>/aou_recurrent_count_calibration__*.csv`, `aou_recurrent_calibration__*.csv`, `aou_km_by_tier_5yr_risk__*.csv` | `aou_recurrent_count_calibration`, `aou_recurrent_calibration`, `aou_km_by_tier` |
| `11_aou_dca.R` | `aou_results/<model set>/aou_dca{,_eur}__*.csv`, `aou_dca_summary__*.csv`; `outputs_<def>/dca_*.csv` | `aou_dca_<def>_as_is`, `aou_dca_<def>_recalibrated`, `aou_dca_net_benefit`, `eau_risk_either_side` |
| `12_eau_head_to_head.R` | `aou_results/<model set>/aou_eau_head_to_head{,_reclass}__*.csv` | `h2h_eau_comparator`, `h2h_matched`, `h2h_reclassification`, `h2h_net_benefit` |
| `13_definition_paired.R` | `aou_results/paired/aou_model_set_paired_original_ma_vs_icd_pair_ma.csv`; `aou_results/<model set>/recurrent_event_rate_ratios_aou__*.csv` | `aou_definition_paired`, `aou_rate_ratios` |
| `14_literature_levels.R` | `figures_adhoc/recurrence_levels_ukb_vs_aou.csv` | `literature_first_stone`, `literature_by_stone_number`, `literature_any_event` |
| `15_supp_recurrent_models.R` | `cache_<def>/10_cindex_comparison.csv` | `supp_recurrent_models` |
| `16_ukb_recurrent_calibration.R` | `outputs_<def>/recurrent_count_calibration{,_groups}.csv`, `recurrent_calibration_{metrics,deciles}.csv`, `recurrent_dca.csv` | `ukb_recurrent_count_calibration`, `ukb_recurrent_calibration`, `ukb_recurrent_calibration_by_stone`, `ukb_recurrent_dca` |
| `17_ukb_nested_cv.R` | `outputs_<def>/nested_cv_summary.csv` | `ukb_nested_cv` |
| `18_concordance_statistics.R` | `outputs_<def>/kim_delta_cindex.csv`, `uno_delta_cindex.csv`, `kim_se_check.csv`; `cache_<def>/25_primary_delta_cindex.csv`; `aou_results/<model set>/aou_{kim,uno}_delta_cindex{,_eur}__*.csv` | `uno_cindex`, `kim_cindex`, `kim_se_check`, `concordance_statistics` |
| `19_discrimination_forest.R` | `outputs_<def>/category_comparison_binary_k1.csv`, `uno_delta_cindex.csv`, `ukb_km_by_tier_curves.csv`, `km_by_tier_5yr_risk_any_event.csv`, `ukb_mcf_by_operating_point_curves.csv`; `aou_results/<model set>/aou_category_comparison`, `aou_category_eau_tests`, `aou_uno_delta_cindex`, `aou_km_by_tier_curves`, `aou_km_by_tier_5yr_risk`, `aou_mcf_by_operating_point` | `fig1_discrimination_forest`, `fig1_values.csv`, `fig1_definition_choice.csv`, `figS_two_group_km_mcf`, `figS_two_group_5y{,_mcf}_values.csv` |
| `20_risk_tiers.R` | `outputs_icd_pair/models_slim/tier_cuts.csv`, `ukb_km_by_tier_curves.csv`, `km_by_tier_5yr_risk_any_event.csv`, `ukb_mcf_by_tier_curves.csv`; `aou_results/icd_pair_ma/aou_km_by_tier_curves`, `aou_km_by_tier_5yr_risk`, `aou_mcf_by_tier_curves` | `fig2_risk_tiers_km_mcf`, `fig2_risk_tiers_values.csv` |
| `21_calibration.R` (`FIG_SET` = `icd_pair` or `original`) | `outputs_<def>/calibration_{ci,bins}_ukb.csv`, `recurrent_calibration_{metrics,deciles}.csv`; `aou_results/<model set>/aou_calibration_{ci,bins}`, `aou_recurrent_calibration{,_bins}`, `aou_calibration_recal_{ci,bins}` (07 cell 12r; panels labelled pending until exported) | `fig3_calibration` / `figS_calibration_original`, with `_metrics.csv`, `_bins.csv` |
| `22_decision_curves.R` | `outputs_icd_pair/dca_per_event.csv`, `dca_any_event.csv`, `recurrent_dca.csv`; `aou_results/icd_pair_ma/aou_dca` | `fig4_dca`, `fig4_dca_at20.csv`, `fig4_dca_values.csv` |
| `23_supp_all_models.R` | `aou_results/icd_pair_ma/aou_category_comparison`, `aou_uno_delta_cindex`; `outputs_icd_pair/models_slim/manifest_slim.csv` | `figS_allmodels_forest`, `figS_allmodels_values.csv`, `figS_allmodels_export_table.csv` |
| `24_low_risk_summary.R` | `cache_icd_pair/11_predictions.rds`, `07b_clean_dr.csv`, `04_ag_intervals.csv`; `outputs_icd_pair/models_slim/tier_cuts.csv`; `aou_results/icd_pair_ma/aou_eau_head_to_head`, `aou_km_by_tier_5yr_risk`; `aou_results/prs/` | `fig_ch6_lowrisk_summary`, `fig_ch6_lowrisk_values.csv`, `fig_ch6_dca_at20.csv` |
| `25_cindex_sensitivity.R` | `outputs_icd_pair/uno_delta_cindex.csv`, `kim_delta_cindex.csv`; `aou_results/icd_pair_ma/aou_{uno,kim}_delta_cindex` | `tabS_cindex_sensitivity.csv` |
| `26_top_predictors.R`, then `26_top_predictors_xlsx.py` | `outputs_icd_pair/models_slim/` (`manifest_slim.csv`, `model_<key>.rds`), `effect_sizes_pwp_logistic.csv` | `tabS_top_predictors_{long,frequency,not_estimable}.csv`, `tabS_top_predictors.xlsx` |
| `27_instability_models.R` (`FIG_SET` = `icd_pair` or `original`) | `cache_<def>/26_instability_plotdata_<key>[_oob].rds` (participant level, read in-script only), `26_instability_calibration_<key>[_oob].csv` | `figS_instability_{first,any,rec,any_xgb,rec_xgb}` / `figS_instability_original_*`, with `_summary.csv` |
| `28_instability_all_models.R` | `cache_<def>/26_instability_overall_*.csv`, `26_instability_by_tier_*.csv` (both definitions) | `figS_instability_allmodels`, `figS_instability_allmodels.csv` |
| `29_eau_mcf_definitions.R` | `cache_<def>/04_ag_intervals.csv`, `07_clean.csv` (both definitions; participant level, read in-script only); `aou_results/icd_pair_ma/recurrent_event_mcf_landmark{,_summary}_aou` | `figS_eau_mcf_definitions`, `figS_eau_mcf_definitions_summary.csv` |
| `30_mcf_by_landmark.R` | `cache_<def>/04_ag_intervals.csv` (both definitions; participant level, read in-script only); `aou_results/icd_pair_ma/recurrent_event_mcf_landmark{,_summary}_aou` | `figS_mcf_by_landmark`, `figS_mcf_by_landmark_summary.csv` |
| `31_predictor_rank_by_event.R` | `outputs_<def>/effect_sizes_pwp_logistic.csv`; `cache_<def>/04_ag_intervals.csv` (counts only; both definitions) | `figS_predictor_rank_by_event`, `figS_predictor_rank_by_event_ranks.csv` |
| `32_predictor_rank_xgb_pwp.R` | `ml_cache_icd_pair/cvres_xgb_all_portable_prs_from_event<k>_rec_def1.rds`; `outputs_icd_pair/effect_sizes_pwp_logistic.csv`; `cache_icd_pair/04_ag_intervals.csv` (counts only) | `figS_predictor_rank_xgb_pwp`, `figS_predictor_rank_xgb_pwp_ranks.csv`, `figS_predictor_rank_xgb_pwp_pwp_ranks.csv` |
| `33_supp_model_coefficients.R` | `outputs_<def>/effect_sizes_pwp_logistic.csv`, `models_slim/model_<key>.rds` (both definitions) | `tabS_model_coefficients.{csv,docx}`, `tabS_model_coefficients_wide.rds` |
| `34_supp_definition_auc.R` (`DEF_POP` = `all ancestries` or `EUR only`) | `outputs_<def>/models_slim/manifest_slim.csv`, `anyevent_k123_auc.csv` (if present); `cache_<def>/10_holdout_metrics.csv`; `aou_results/paired/aou_model_set_paired_original_ma_vs_icd_pair_ma.csv` | `tabS_definition_auc.{csv,docx,rds}` |
| `35_definition_paired_forest.R` (`S4_POP` = `all ancestries` or `EUR only`) | `aou_results/paired/aou_model_set_paired_original_ma_vs_icd_pair_ma.csv` | `figS_definition_paired_forest{,_eur}` |

The main figures and tables of the recurrence-model results come from `19`–`22`, and their supplementary
figures and tables from `19` (two risk tiers), `21` and `27` (both with `FIG_SET=original`), `23`, `25`, `26`
and `28`–`35`. Three supplementary tables are used as written: the European-ancestry decision-curve CIs
exported from `07_ml_external_validation` (`aou_dca_ci_eur__<ICD-pair set>.csv`, net benefit at a 20%
threshold), the PRS x stone-number interaction (`outputs_icd_pair/prs_stone_interaction{,_tests}.csv`, step 9)
and the any-event models trained on >= 1, 2 or 3 further stones (`outputs_<def>/anyevent_k123_auc.csv`, step 9).

`R/ss_validation_tte.R` stands alone (`Rscript R/ss_validation_tte.R`). It computes the external-validation
sample size for a time-to-event outcome by simulation, from aggregate All of Us inputs written into the script,
and prints a table.

## Outputs passed on

- `outputs_original/models_slim/` and `outputs_icd_pair/models_slim_cox/` (`models_slim/` plus the Cox models of step 9) → local → the All of Us workspace bucket as
  `models_slim_sets/<model set>/`, read by `aou/notebooks/07_ml_external_validation`.
- `report/` and `figures_adhoc/` (aggregate) → local `DIR_UKB_RES`.
- Everything else (caches, model cells, full bundles, instability refits) is participant level or derived from
  it and stays in `$PROJ/ml/` on the RAP.

Per definition, in the working directory:

- `cache_<definition>/`: stage caches (participant level), the model registry, hold-out metrics
  (`10_*`), predictions (`11_predictions.rds`), primary-analysis tables (`25_*`) and instability
  summaries (`26_instability_*`).
- `outputs_<definition>/`: figures and aggregate tables, full model bundles (`models/`) and the bundles
  exported to All of Us (`models_slim/`).

Reporting writes `figures_adhoc/` (UK Biobank EAU head-to-head and recurrence levels) and `report/`.

## Requirements

See "Session and packages". The reporting scripts `19`–`24`, `27`, `28`, `31` and `32` write their PDFs with the macOS `quartz` device
(`grDevices::quartz(type = "pdf")`) and their PNGs with ragg. R on the RAP (Linux) has no `quartz` device, so
there these scripts stop at their first PDF; the CSV tables they write before that point are kept.

## Notes

### Instability chunks in parallel

Each refit is seeded by its index (`set.seed(SEED + b)`), so refits can run in parallel in
non-overlapping index ranges and give the same result as a sequential run. Refits are cached in
`cache_*/26_instability/<key>/`. `INSTAB_NTHREAD` caps the xgboost / ranger threads per worker (default 2).

```bash
export ML_SIDE_CONFIG=config_original.R INSTAB_NTHREAD=2      # threads per worker
KEY=rf_all_portable_from_eventAny_rec_def1
for r in "1 25" "26 50" "51 75" "76 100"; do
  set -- $r; Rscript R/run_instability_chunk.R $KEY $1 $2 oob &
done; wait
Rscript R/run_instability.R $KEY 100 oob      # summarises once every refit is cached
```

`run_instability_set.R` runs 200 refits for the primary model (bootstrap) and the per-outcome tree winners
(out-of-bag), and `cfg$INSTAB_B_AOU` = 100 for the other tree models shipped to All of Us. In the reported
analysis, most tree models were summarised on 100 refits; the reported table gives the count for each
model. Use `run_instability.R <key> <B> oob` to set B per model.

### Implementation notes

- **PRS orientation.**
  - The `MA_score.*` profiles are negated on loading (`cfg$PRS_NEGATE_PREFIXES`), so `PRS_cont` reads
    higher score = higher genetic risk.
  - The merge stage stops if the training PRS has AUC < 0.5 in the risk direction, or if the training
    and test PRS do not correlate positively.
- **PRS in the bundles.**
  - `PRS_cont` is the only genetic model input. It is the PLINK `SCORE`, a per-allele mean; when scoring
    per chromosome, recombine as `sum(SCORESUM) / sum(CNT)`.
  - Its six dichotomisations (Youden cut-points, deciles, quartiles) are comparator classifiers, frozen
    in UK Biobank in `models_slim/prs_cutpoints.csv`. `Optimal_cutpoint_le` carries no signal.
  - All of Us re-centres `PRS_cont` onto the UK Biobank scale with ranks preserved, and does not
    transport the six flags.
- **Inputs.** Hand-off files are copied into `inputs_<definition>/` and copied again when the source is
  newer. A refresh is logged, because cached model cells built on the older files are then stale.
- **Outcomes.**
  - Binary labels count only events within `FOLLOW_UP_YRS` of the starting stone.
  - Rows censored before the horizon without k events are unlabelled.
  - Labelled rows carry IPCW weights from the reverse Kaplan–Meier of censoring per starting event and k,
    capped at `IPCW_MAX`.
- **Time zero.**
  - Bloods and anthropometrics (recruitment visit only) count only if the visit was on or before the
    starting stone. The visit date is bracketed from year/month of birth and age at recruitment, and an
    ambiguous visit counts as after.
  - Values after time zero are set missing and imputed.
- **Features.**
  - Features with no All of Us equivalent (Townsend index, spot-urine sodium/potassium/creatinine) are
    excluded when the feature groups are built, so every model can be validated externally.
  - Comorbidities are time-varying for stones 1–4, and the stone-4 state is carried forward.
  - `n_eau_components` (EAU comorbidity flags + first stone before 25) reproduces `eau_high` when ≥ 1. It
    replaces `eau_high` in the clinical block and is left out of the comprehensive sets.
- **Imputation.** MICE is fitted on training rows only. The random-forest engine falls back to predictive
  mean matching, then to the median/mode.
- **Recurrent-event models.**
  - RSF, XGBoost-Cox and the deep models are fitted on gap time with `tstart` as a covariate, because
    these packages cannot express left truncation.
  - Primary discrimination: gap-time Harrell's C, truncated at 5 years and stratified by event number, and
    its paired difference from EAU high risk (`R/ml_25_primary.R`; model and EAU CIs in `R/ml_29_uno_cindex.R`).
    Sensitivity analyses: its Uno-weighted version (`R/ml_29_uno_cindex.R`), and Kim's recurrent-event C-index
    (Kim, Schaubel & McCullough 2018), a participant-level, whole-follow-up concordance of the score at the
    first stone with the number of further stones over each pair's common follow-up window
    (`R/ml_30_kim_cindex.R`).
  - Primary calibration: on the count scale (Bonnett et al. 2025), the expected number of further stones
    within 5 and 10 years by Monte Carlo through the PWP stratum-specific baselines against the Nelson–Aalen
    mean cumulative function (`R/ml_28_recurrent_calibration.R`).
  - The shared-frailty model uses the SPARE GWAS null-model specification; held-out predictions use the
    fixed effects only.
- **Deep learning.**
  - DeepHit/DeepSurv networks are stored in the cached cell and scored out of process by
    `python/dl_weights.py`: tensors extracted to `.npz`, scored with numpy.
  - DeepHit is a ranking only, because its interval-to-time map is not stored.
- **Export to All of Us.**
  - Slim bundles replace the MICE imputer with a median/mode imputer from the training statistics, strip
    the fitted objects, re-verify the predictions, and scan for any retained frame with more than 5 rows.
  - Random survival forests are never exported: randomForestSRC needs the training design to predict.
- **Model selection** for the deployable rule uses gates fixed in advance (ordered tiers, low tier ≥ 10%
  of the cohort, low-tier 5-year risk with its whole 95% CI below 20%) and an interpretability
  tie-break, not an AUC ranking (`R/ml_22_selection_rule.R`).
- **Instability** resamples participants and re-derives cut-offs on the validation split in every
  refit. Regression cells use the ordinary bootstrap and tree cells the out-of-bag bootstrap.
- **External AUC.** The All of Us and category-comparison AUC is Uno's IPCW cumulative/dynamic AUC at
  5 years, with paired participant-bootstrap tests. Complete-case AUC is the sensitivity analysis.

## External resources

- pycox / torchtuples: https://github.com/havakv/pycox
- survivalmodels (DeepHit/DeepSurv wrappers): https://cran.r-project.org/package=survivalmodels
- pmsampsize / pmvalsampsize: https://cran.r-project.org/package=pmsampsize,
  https://cran.r-project.org/package=pmvalsampsize
- Riley RD et al. Minimum sample size for external validation of a clinical prediction model with a
  time-to-event outcome. Stat Med 2022;41:1280–95.
- Riley RD, Collins GS. Stability of clinical prediction models developed using statistical or machine
  learning methods. Biom J 2023.
