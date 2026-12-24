# UK Biobank analyses

Code for the UK Biobank (UKB) part of the project: stone episodes and recurrence, EAU high-risk
ascertainment, the recurrent-event (PWP, frailty, Andersen–Gill) and prognostic-accuracy models,
the KSD occurrence GWAS, polygenic scores, the recurrence machine-learning models and the SPARE recurrent-event
GWAS. Every step runs on the UK Biobank Research Analysis Platform (RAP). Participant-level data are not
included and never leave the RAP; only summary statistics, slim model bundles and aggregate results are
downloaded (see "Outputs passed on").

## Layout

| Folder | Contents |
|---|---|
| `phenotype/` | Metabolic syndrome (ATP III), stone episodes and recurrence (both definitions), EAU criteria at every stone, per-stone covariates, presentation export |
| `recurrence_models/` | Prognostic-accuracy grid search and recurrent-event models, PWP sensitivity analyses, PRS + EAU recurrent-event models, shared helpers |
| `occurrence_gwas/` | KSD vs no-KSD GWAS in European-ancestry participants (plink2, WGS BGEN) |
| `prs/` | C+T and LDpred2 scoring in UKB, C+T evaluation and recurrence tuning, four-model tables, low-risk replication (see [`prs/README.md`](prs/README.md)) |
| `ml/` | Recurrence machine-learning pipeline and its reporting scripts (see [`ml/README.md`](ml/README.md)) |
| `spare_gwas/` | SPARE recurrent-event GWAS |
| `rap/` | `install_packages.R` and `run_all.R` (runs the grid, sensitivity, presentation and PRS recurrence steps in order) |

Run order: `phenotype/` and `recurrence_models/` (steps 1–2) → `occurrence_gwas/` (step 3) → `prs/` and
`recurrence_models/04` (step 4) → `ml/` (step 5) → `spare_gwas/` (step 6).

## Before you start

### RAP project and session

1. Create a RAP project with access to the approved UK Biobank dataset (the project's `.dataset` record).
2. Start a JupyterLab session (single node; Spark is not needed) or an RStudio session, and open a terminal.
   Instance sizes:
   - grid step (step 1): peaks at about 40 GB RAM; use at least 64 GB, and 128 GB (e.g. `mem3_ssd1_v2_x16`)
     is safer, with enough disk for the GP extract;
   - LDpred2 fits and the C+T evaluation (`prs/04`, `06`, `07`): about 64 GB RAM and 40–80 GB disk;
   - SPARE: `spare_gwas/02` launches its own Swiss Army Knife jobs (`mem2_ssd1_v2_x16`); `spare_gwas/03`
     runs as many chromosomes at once as the session's memory allows.
3. Copy the code into the session and install the R packages. Session storage is lost when the instance
   stops, so do this at the start of every session:

   ```bash
   git clone https://github.com/rg2u17/Recurrence_genomics.git ksd-genomics
   BASE=$PWD                                  # the session folder that holds one sub-folder per step
   CODE=$BASE/ksd-genomics/ukb                # the released UK Biobank code
   PROJ=/ksd                                  # project folder that keeps inputs and outputs (any name)
   Rscript $CODE/rap/install_packages.R
   ```

   `BASE`, `CODE` and `PROJ` are used in every command below; set them again in a new terminal.

### Moving files on the RAP

- Project storage is mounted read-only at `/mnt/project/`. The mount is a snapshot taken when the session
  starts, so a file uploaded during the session is fetched with `dx download`, not from the mount.
- Each step runs in its own folder in the session. Inputs are copied in with `dx download` (or `cp` from
  `/mnt/project/`), and outputs are saved to the project with `dx upload` before the session stops.
- `dx upload` does not replace a file of the same name; it adds a second copy. Remove the old copy first
  (`dx rm <path>`).
- These two shell helpers upload every file a step writes (they are used in the commands below):

  ```bash
  snap() { ls -p | grep -v / > .inputs; }                                     # list the files present now
  save() { ls -p | grep -v / | grep -vxFf .inputs | xargs -r dx upload --brief --parents --path "$1"; }
  ```

  Run `snap` after copying a step's inputs and `save $PROJ/<folder>/` after the step finishes.
- The commands use this project layout (any names work if they are used consistently):

  | Project folder | Holds |
  |---|---|
  | `$PROJ/extracts/` | the UK Biobank extracts and prepared inputs ("Prepared inputs" below) |
  | `$PROJ/grid_original/`, `$PROJ/grid_icd_pair/` | outputs of steps 1–2 for each recurrence definition |
  | `$PROJ/occurrence_gwas/` | outputs of step 3 |
  | `$PROJ/prs/` | inputs and outputs of `prs/` (step 4a) |
  | `$PROJ/prs_models/` | outputs of `recurrence_models/04` (step 4b) |
  | `$PROJ/ml/` | outputs of `ml/` (step 5) and the All of Us exports it reads |
  | `/spare_gwas_ukb/` | inputs and outputs of `spare_gwas/` (step 6; folder name set in those scripts) |

### Working directories

The scripts contain no file paths. Every script reads and writes its data files by bare file name in the
current working directory, and sources other scripts by bare file name. For each step, copy the scripts it
lists into one working directory alongside its input files and run them there; the outputs land in the
same directory. Two exceptions:

- `ml/` keeps its own layout (`R/`, `python/`, `reporting/`) and is run from a copy of the `ml/` folder; see
  [`ml/README.md`](ml/README.md).
- The shell scripts (`occurrence_gwas/01`, `prs/02`, `05`, `08`, `spare_gwas/02`) read the RAP's standard
  bulk-data locations where needed, set as named variables at the top of each script.

### Recurrence definitions

`phenotype/02_recurrence_identification.R` builds stone episodes (codes within 182.5 days of an
episode's first code form one episode) under one of two definitions, chosen with the environment
variable `RECURRENCE_DEFINITION`:

- `original` (default): ICD codes and in-patient diagnosis dates are split into separate long tables
  and joined on participant, so each code takes every diagnosis date the participant has.
- `icd_pair`: each ICD code is dated by the date array at the same position, and all ICD-9 date arrays
  are used.

Both are reported and validated externally (see `ml/`). The grid analysis (step 1) runs once per
definition, each in its own working directory. The PRS analyses (`prs/`, `recurrence_models/04`) use the
original definition.

### Prepared inputs (no released code produces them)

Save these in `$PROJ/extracts/`.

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

`prs/` and `ml/` read further columns and extracts; see their READMEs.

**Other prepared inputs**

- `pheno_allsf_nsf.txt`: whole-cohort stone-former phenotype with covariates — `FID`, `IID`,
  `pheno` (1 = stone former, 0 = not), `age_at_recruitment`, `sex`, `genetic_principal_components_array_1`
  … `_10`, `missingness`, `genotype_measurement_batch`, `genetic_sex`.
- `UMOD_collapsed_genotype.csv`: per-participant UMOD rare-variant carrier status — an id column
  (`participant_id`, `eid`, `iid`, `f.eid` or `id`), `LikelyPathogenic_carrier`, `VUS_high_interest_carrier`
  (≥ 1 = carrier).
- `ukb_eur_keep.txt`: the European-ancestry participants of the occurrence GWAS (`FID`, `IID`).
- Genotypes on the RAP: DRAGEN WGS BGEN files per chromosome (occurrence GWAS), DRAGEN WGS PLINK 2 files per
  chromosome (`ukb24308_c{CHR}_b0_v1`, SPARE GWAS) and the genome-wide GRCh38 PLINK bfile used for scoring
  (`prs/`).
- C+T score files with no producing commands here: `AoU_score.<p>.profile`, `MA_score.<p>.profile`,
  `AoU_score_<clump>kb.<p>.profile`, `MA_score_<clump>.<p>.profile` (see `prs/README.md` for the full
  list of score and weight inputs).
- The project `.dataset` record (`UKB_DATASET`), from which `spare_gwas/01` extracts sex, genetic sex, birth
  year/month, genetic ethnic grouping (22006), PCA use (22020), heterozygosity outlier (22027), PCs 1–5
  (22009), date of death (40000) and date lost to follow-up (191).

## Steps

### Step 1. Run the grid analysis (recurrence identification, EAU ascertainment, recurrent-event models)

Runs `recurrence_models/01_prognostic_accuracy_grid_search.Rmd`, which sources `phenotype/01`–`04` in
order (they use the extracts and objects it loads). Run it once per recurrence definition, each in its own
working directory.

**Inputs:** the eleven extracts in `$PROJ/extracts/` (`diet_data_updated__participant.csv`,
`gp_data_gp_clinical.csv`, `data_hesin.csv`, `data_hesin_diag.csv`, `data_hesin_critical.csv`,
`data_hesin_oper.csv`, `icd10_upto196_participant.csv`, `icd10_morethan196_participant.csv`,
`icd10_extra_participant.csv`, `icd9_participant.csv`, `biochem_participant.csv`).

**Run** (about 6.5 hours for steps 1 and 2 together; the per-stone EAU ascertainment takes about 4):

```bash
DEF=original                                  # then repeat steps 1-2 with DEF=icd_pair
mkdir -p $BASE/grid_$DEF && cd $BASE/grid_$DEF
cp $CODE/recurrence_models/{01_prognostic_accuracy_grid_search.Rmd,02_pwp_uncapped_sensitivity.R,03_pwp_presentation_effect.R,pwp_reporting.R} .
cp $CODE/phenotype/*.R $CODE/rap/run_all.R .
for f in diet_data_updated__participant.csv gp_data_gp_clinical.csv data_hesin.csv data_hesin_diag.csv \
         data_hesin_critical.csv data_hesin_oper.csv icd10_upto196_participant.csv \
         icd10_morethan196_participant.csv icd10_extra_participant.csv icd9_participant.csv \
         biochem_participant.csv; do dx download "$PROJ/extracts/$f"; done
snap
RECURRENCE_DEFINITION=$DEF Rscript run_all.R grid
# or: RECURRENCE_DEFINITION=$DEF Rscript -e 'rmarkdown::render("01_prognostic_accuracy_grid_search.Rmd")'
save $PROJ/grid_$DEF/
```

`Rscript 05_export_event_presentation.R` rewrites `event_presentation_ukb.csv` without knitting the whole
Rmd (it runs the Rmd's setup, load-data and identify-recurrence chunks, then its export block).
`REUSE_EVENT_COV=1` makes the Rmd read an existing `event_covariates_ukb.rds` from the working directory
instead of rebuilding it (valid only when the phenotype scripts are unchanged since that file was written;
the episode-count checks still run and stop on a mismatch).

**Outputs** (in the working directory):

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
  `pwp_lp_horizon_auc_ukb`, `diet_*`, `frailty_multivariable_eau_forest_ukb`, `age_*`; the rendered HTML;
  `run_all.R` logs in `logs/`.

`recurrent_event_joint.R` (from `recurrence_models/`) binds the `recurrent_event_*_ukb.csv` files with
their All of Us counterparts (`recurrent_event_*_aou.csv` from `aou/notebooks/02_recurrence_phenotype.ipynb`,
uploaded to the RAP) when both sets are in the working directory:
`source("recurrent_event_joint.R"); re <- load_recurrent_event()`.

### Step 2. Run the PWP sensitivity analyses

Fits the PWP models with EAU and presentation ascertained at every stone, and estimates the effect of a
stone's presentation on the next stone. Runs in a grid step's working directory (`grid_$DEF`), after step 1.

**Inputs:** the hand-offs `event_dates_long_ukb.csv`, `transitions_long_ukb.csv`, `dates_detailed_ukb.csv`,
`event_covariates_ukb.rds`, and `pwp_reporting.R` (all already in `grid_$DEF`).

**Run** (`PWP_B` sets the bootstrap replicates of `03`, default 500):

```bash
cd $BASE/grid_$DEF
snap
Rscript run_all.R sensitivity presentation
# or: Rscript 02_pwp_uncapped_sensitivity.R; PWP_B=500 Rscript 03_pwp_presentation_effect.R
save $PROJ/grid_$DEF/
```

**Outputs:** `pwp_uncapped_sensitivity_ukb.csv`, `pwp_uncapped_sensitivity_metrics_ukb.csv`,
`presentation_effect_{hr,by_stone,km,metrics}_ukb.csv` (aggregate).

### Step 3. Run the KSD occurrence GWAS

The same model and variant filters as the All of Us occurrence GWAS (`aou/notebooks/04_ksd_gwas.ipynb`):
plink2 logistic regression with Firth fallback, adjusted for age at recruitment, sex and PCs 1–10, with
`--geno 0.05 --maf 0.01 --mac 20 --hwe 1e-6` within the analysed samples.

**Inputs:** `pheno_allsf_nsf.txt` and `ukb_eur_keep.txt` (prepared inputs); the DRAGEN WGS BGEN files
(`ukb24309_c{CHR}_b0_v1.bgen` and `.sample`), read from the mounted DRAGEN BGEN bulk folder. `plink2` must
be on the `PATH`.

**Run:**

```bash
mkdir -p $BASE/occurrence_gwas && cd $BASE/occurrence_gwas
cp $CODE/occurrence_gwas/* .
dx download "$PROJ/extracts/pheno_allsf_nsf.txt" "$PROJ/extracts/ukb_eur_keep.txt"
bash 01_ksd_gwas_plink2.sh                    # chromosomes 1-22; or: bash 01_ksd_gwas_plink2.sh <first> <last>
Rscript 02_combine_chromosomes.R
dx upload --brief --parents --path $PROJ/occurrence_gwas/ \
  plink_wgs_ksd_no_ksd_gwas.txt plink_wgs_ksd_no_ksd_gwas_add.txt.gz ukb_chr*.pheno.glm.logistic.hybrid
```

`01` takes `BGEN_DIR` / `BGEN_PREFIX` (if the bulk folder or file names differ), `PHENO`, `KEEP` and
`THREADS` (default: all cores) from the environment.

**Outputs:** `ukb_chr{1..22}.pheno.glm.logistic.hybrid` (+ `.log`); `plink_wgs_ksd_no_ksd_gwas.txt` (every
term; column names pass through `make.names()`, so `#CHROM` is written as `X.CHROM`) and
`plink_wgs_ksd_no_ksd_gwas_add.txt.gz` (variant terms), used by `prs/`, `summary_stats/` and All of Us
(see "Outputs passed on").

### Step 4. Score the polygenic scores and fit the PRS recurrence models

**4a. Polygenic scores.** The scoring and evaluation steps are in `prs/` (inputs, commands and outputs of each
step in [`prs/README.md`](prs/README.md)). They need files from All of Us and from `summary_stats/`, uploaded to
`$PROJ/prs/` (see "Uploaded to the RAP").

**4b. PRS recurrence models.** `recurrence_models/04_prognostic_accuracy_with_prs.Rmd` adds the polygenic
scores to the EAU-based recurrence classifiers of step 1.

**Inputs:**

- Scripts: `04_prognostic_accuracy_with_prs.Rmd`, `pwp_reporting.R`, `pwp_prs_delta_c.R`,
  `prs_recurrence_summary.R` (from `recurrence_models/`).
- Hand-offs (original definition, `$PROJ/grid_original/`): `transitions_long_ukb.csv`,
  `dates_detailed_ukb.csv`, `event_dates_long_ukb.csv`, `event_covariates_ukb.rds`, `pmhx_cleaned_1.rds`,
  `age_at_first_stone_df.rds`.
- `pheno_allsf_nsf.txt`, `UMOD_collapsed_genotype.csv`, `AoU_score.<p>.profile` and `MA_score.<p>.profile`
  (prepared inputs); the C+T grids `AoU_score_{250,500}kb.<p>.profile`, `MA_score_{250,500}.<p>.profile`
  (prepared), `AoU_EUR_score_{250,500}kb.<p>.profile`, `UKB_EUR_score_{250,500}kb.<p>.profile` (`prs/02`);
  `LDpred2_AoU_EUR_score.sscore`, `LDpred2_UKB_EUR_score.sscore` (`prs/05`); and
  `prs_ct_recurrence_selection_ukb.csv` (`prs/06`). Score sets that are missing are skipped.

**Run:**

```bash
mkdir -p $BASE/prs_models && cd $BASE/prs_models
cp $CODE/recurrence_models/{04_prognostic_accuracy_with_prs.Rmd,pwp_reporting.R,pwp_prs_delta_c.R,prs_recurrence_summary.R} .
dx download $PROJ/grid_original/{transitions_long_ukb.csv,dates_detailed_ukb.csv,event_dates_long_ukb.csv,event_covariates_ukb.rds,pmhx_cleaned_1.rds,age_at_first_stone_df.rds}
dx download "$PROJ/extracts/pheno_allsf_nsf.txt" "$PROJ/extracts/UMOD_collapsed_genotype.csv" "$PROJ/extracts/*.profile"
dx download "$PROJ/prs/*.profile" "$PROJ/prs/*.sscore" "$PROJ/prs/prs_ct_recurrence_selection_ukb.csv"
snap
Rscript -e 'rmarkdown::render("04_prognostic_accuracy_with_prs.Rmd")'
save $PROJ/prs_models/
```

Alternatively, run `Rscript run_all.R prs` in `grid_original` after copying these inputs there: its input
check also requires the eleven extracts of step 1, `AoU_score.0.001.profile` and
`prs_ct_recurrence_selection_ukb.csv`.

**Outputs (aggregate):** `prs_metrics_*_ukb.csv`, `prs_per_event_{metrics,pairs}_*_ukb.csv`,
`prs_tuned_ct_source_ukb.csv`, `prs_ldpred2_source_ukb.csv`, `prs_pwp_eur_ukb.csv`,
`prs_recurrence_summary_ukb.csv`, `prs_recurrence_summary_hyperparameters_ukb.csv`,
`prs_recurrence_mcf_ukb.csv`, `prs_threshold_sensitivity_ukb.csv`, `prs_censoring_aware_metrics_ukb.csv`,
`prs_age_onset_ukb.csv`, `prs_age_onset_deciles_ukb.csv`, `prs_recurrent_event_*_ukb.csv`,
`prs_rate_*_ukb.csv`, `pwp_{model_comparison,pairwise_comparison,eau_prs_per_dich}_ukb.csv`,
`pwp_{dca,optimism,ph_check,stratum_cindex,stratum_structure,truncation_sensitivity}_prs.csv`,
`pwp_mcf_*_rr.csv`, `frailty_hr_eau_prs_ukb.csv`, `umod_collapsed_*_ukb.csv`, and the PDF figures
`prs_*`, `pwp_*prs*`, `frailty_hr_forest_ukb`, `umod_collapsed_*`.

### Step 5. Run the recurrence machine-learning pipeline

The pipeline in `ml/`, run from a copy of the `ml/` folder (see [`ml/README.md`](ml/README.md)). It reads the
grid hand-offs of both definitions (`$PROJ/grid_original/`, `$PROJ/grid_icd_pair/`) from `original/` and
`icd_pair/` inside that folder. Its slim model bundles go to All of Us, and its reporting scripts read the
All of Us validation exports uploaded to `$PROJ/ml/`.

### Step 6. Run the SPARE recurrent-event GWAS

Runs the SPARE recurrent-event scan with the same phenotype, null model and settings as
`aou/notebooks/03_spare_gwas.ipynb`, so the two cohorts can be meta-analysed. Scripts `01` and `03` run in
the session (JupyterLab R kernel, RStudio or the terminal); `02` launches one Swiss Army Knife job per
chromosome. Each script uploads its outputs to the project folder `/spare_gwas_ukb/`, from which the next
one reads them.

**Inputs:** the grid hand-offs `event_dates_long_ukb.csv` and `transitions_long_ukb.csv` (`01` reads them
from the working directory, else downloads them from `/spare_gwas_ukb/`; `participant_id` must be the eid of
the application that owns the project); the project's `.dataset` record (environment variable
`UKB_DATASET`); the DRAGEN WGS PLINK 2 files, by default from
`/mnt/project/Bulk/DRAGEN WGS/DRAGEN population level WGS variants, PLINK format [500k release]`
(`GENO_DIR` and `GENO_STEM`, set at the top of `02`). SPARE (`JasperHof/SPARE`) is installed from GitHub by
`01` and `03` when missing.

**Run:**

```bash
mkdir -p $BASE/spare_gwas && cd $BASE/spare_gwas
cp $CODE/spare_gwas/* .
dx download $PROJ/grid_original/{event_dates_long_ukb.csv,transitions_long_ukb.csv}
export UKB_DATASET=<the project's .dataset record>      # e.g. app<application id>_<date>.dataset
Rscript 01_phenotype_and_null_model.R
bash 02_genotypes_to_bed.sh                            # needs an empty /spare_gwas_ukb/bed/
dx find jobs --name 'spare_bed_chr*' --state running   # wait until the 22 jobs have finished
Rscript 03_run_spare.R
```

**Outputs:** `ukb_spare_covars_raw.csv`, `ag_pheno_ukb.tsv`, `ukb_spare_eids.txt`, `obj_null_ukb_eur.rds`,
`null_model_summary_ukb.csv` (`01`); `ukb_spare_chr{1..22}.bed/.bim/.fam` (`02`, in `/spare_gwas_ukb/bed/`);
`spare_ukb_eur_chr{1..22}.txt` and `spare_ukb_eur.txt.gz` (`03`). `01` and `03` upload their outputs to
`/spare_gwas_ukb/`.

### Running steps 1, 2 and 4b with `rap/run_all.R`

`run_all.R` runs the four `recurrence_models` steps (`grid`, `sensitivity`, `presentation`, `prs`), each in
its own R process, after checking that their inputs are in the working directory. The steps named on the
command line always run in this order; with no arguments it runs all four. Logs go to `logs/`.

```bash
Rscript $CODE/rap/install_packages.R                                # once per session
RECURRENCE_DEFINITION=original Rscript run_all.R grid sensitivity presentation   # about 6.5 h
Rscript run_all.R prs                                               # after the prs/ scoring steps
```

The C+T / LDpred2 scoring (`prs/`), the ML pipeline (`ml/`) and the SPARE GWAS (`spare_gwas/`) are run by
hand.

## Outputs passed on

Downloads from the RAP follow UK Biobank's rules on exporting results: summary statistics, slim model
bundles and aggregate tables only, with tables checked for small cells first. Files move through the local
machine, using the `dx` toolkit there (`pip install dxpy`, then `dx login` and `dx select <project>`). The
commands below assume `PROJ` is set on the local machine as on the RAP.

### Downloaded from the RAP

| File(s) | Written by | Goes to |
|---|---|---|
| `outputs_original/models_slim/`, `outputs_icd_pair/models_slim_cox/` (slim model bundles, no participant rows; `models_slim_cox/` is `models_slim/` plus the Cox models of step 9, ICD-pair only) | `ml/` steps 5 and 9 | local, then the All of Us workspace bucket as `models_slim_sets/<model set>/` (`original_ma`, `icd_pair_ma`), read by `aou/notebooks/07_ml_external_validation` |
| `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` (occurrence GWAS, variant terms) | step 3 | local `DIR_UKB_GWAS` (`summary_stats/occurrence_meta`), and the All of Us bucket `data/ldpred2/` (`aou/notebooks/05_prs_ct_build`, `08_ldpred2_weights`) |
| `plink_wgs_ksd_no_ksd_gwas.txt` (occurrence GWAS, every term) | step 3 | local `DIR_UKB_GWAS` (`summary_stats/reporting`) |
| `spare_ukb_eur.txt.gz` (SPARE summary statistics) | step 6 | local `DIR_UKB_GWAS` (released summary statistics) |
| Aggregate tables and figures of steps 1, 2 and 4, of `prs/` and of `ml/reporting` (`report/`, `figures_adhoc/`) | as listed in each step | local `DIR_UKB_RES` |

```bash
# on the local machine
dx download -r $PROJ/ml/outputs_original/models_slim && mv models_slim original_ma
dx download -r $PROJ/ml/outputs_icd_pair/models_slim_cox && mv models_slim_cox icd_pair_ma
dx download $PROJ/occurrence_gwas/plink_wgs_ksd_no_ksd_gwas_add.txt.gz $PROJ/occurrence_gwas/plink_wgs_ksd_no_ksd_gwas.txt -o "$DIR_UKB_GWAS/"
dx download /spare_gwas_ukb/spare_ukb_eur.txt.gz -o "$DIR_UKB_GWAS/"
```

Then upload `original_ma/` and `icd_pair_ma/` to the All of Us Jupyter home folder and copy them into the
workspace bucket under `models_slim_sets/` (e.g. `gsutil cp -r original_ma <workspace bucket>/models_slim_sets/`),
and `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` into `<workspace bucket>/data/ldpred2/`.

### Uploaded to the RAP

| File(s) | Comes from | RAP destination | Read by |
|---|---|---|---|
| `chr{1..22}_eur.KSD.glm.logistic.hybrid.gz` (All of Us European occurrence GWAS, one gzipped plink2 file per chromosome) | `aou/notebooks/04_ksd_gwas` (`ksd_gwas/eur/`) | `$PROJ/prs/` | `prs/01`, `04` |
| `ldpred2_aou_{eur,afr,amr,eas}_weights_workbench.txt` (the bucket's `data/ldpred2/ldpred2_aou_<anc>_weights.txt`, saved under this name) | `aou/notebooks/08_ldpred2_weights` | `$PROJ/prs/` | `prs/03` |
| `newma_xukb_ldsc_eur_ldpred2.txt.gz`, `prscsx_newma_xukb_ldsc_meta.txt` (leave-UK-Biobank-out weights) | `summary_stats/prs_weights/12_upload_newma_ukb.R` (`DIR_PRS/upload_ukb_ldsc/`) | `$PROJ/prs/` | `prs/07`, `08` |
| `aou_results/` (All of Us external-validation and PRS exports), the All of Us recurrence-phenotype exports, `thesis_anyevent_tdauc5y.csv` | `aou/notebooks/02`, `07`, `09`; `summary_stats/reporting/fig07a_risk_groups_5y.R`; prepared | `$PROJ/ml/` | `ml/reporting` (see `ml/README.md`) |
| `recurrent_event_*_aou.csv` | `aou/notebooks/02_recurrence_phenotype` | `$PROJ/grid_original/` | `recurrence_models/recurrent_event_joint.R` |

```bash
# on the local machine, in the folder holding the All of Us downloads
gzip chr*_eur.KSD.glm.logistic.hybrid                 # if not already compressed
dx upload --brief --parents --path $PROJ/prs/ chr*_eur.KSD.glm.logistic.hybrid.gz ldpred2_aou_*_weights_workbench.txt
dx upload --brief --parents --path $PROJ/prs/ "$DIR_PRS"/upload_ukb_ldsc/{newma_xukb_ldsc_eur_ldpred2.txt.gz,prscsx_newma_xukb_ldsc_meta.txt}
dx upload --brief -r --parents --path $PROJ/ml/ aou_results
```

The `aou/lib/` files that `prs/09` and `10` source (`four_model_tables.R`, `prs_splits.R`, `prs_lowrisk_5y.R`)
come from the repository clone in the session.

## Hand-off files

Participant-level files stay on the RAP.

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
| `ag_pheno_ukb.tsv`, `ukb_spare_eids.txt`, `obj_null_ukb_eur.rds` | spare_gwas/01 (project folder `/spare_gwas_ukb/`) | spare_gwas/02, 03 | participant |
| `*.profile`, `*.sscore` | prs/02, 05, 08 | prs/06, 09, 10; recurrence_models/04; ml | participant |
| `prs_ct_recurrence_selection_ukb.csv` | prs/06 | recurrence_models/04 | aggregate |
| `recurrent_event_*_ukb.csv`, `prs_recurrent_event_*_ukb.csv` | recurrence_models/01, 04 | `recurrent_event_joint.R` | aggregate |
| `plink_wgs_ksd_no_ksd_gwas.txt`, `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` | occurrence_gwas/02 | prs/01, 04; `summary_stats/` | aggregate |
| `spare_ukb_eur.txt.gz` | spare_gwas/03 | released summary statistics | aggregate |

## Requirements

- R with the packages in `rap/install_packages.R`; `prs/` and `ml/` list their own. pandoc for
  rendering the Rmd files (bundled with RStudio; from a terminal, `run_all.R` stops with a message when it
  cannot find pandoc).
- SPARE (<https://github.com/JasperHof/SPARE>), installed from GitHub by `spare_gwas/01` and `03` (needs
  internet access from the session).
- On the RAP: the `dx` toolkit, Swiss Army Knife, PLINK 1.9 / 2.
- `awk` on the `PATH` (GP BMI pre-filter in `phenotype/01`).
- Memory and disk: see "RAP project and session".

## Notes

- `phenotype/04_recurrence_event_covariates.R` is shared with the All of Us notebooks (`aou/lib/`).
- `spare_gwas/02` checks that every chromosome's `.pgen`/`.pvar`/`.psam` exists and that `/spare_gwas_ukb/bed/`
  is empty before launching any job; clear the folder with `dx rm -r /spare_gwas_ukb/bed` before launching
  the jobs again.
- `spare_gwas/03` fetches the BEDs and the null model with `dx download` rather than reading `/mnt/project/`,
  because the mount does not show files written after the session started.
