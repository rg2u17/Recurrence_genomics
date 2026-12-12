# Synthetic test data

Every value in this folder is simulated. No UK Biobank or All of Us participant data is included, and none may be added. The files let the UK Biobank code paths and the `summary_stats/reporting/` PRS scripts run on a local machine without access to either biobank.

## Before you start

- Python 3 (standard library only) for the UK Biobank-shaped extracts.
- R with survival, pROC and dplyr for the synthetic PRS tables; the script sources `aou/lib/four_model_tables.R` and `aou/lib/prs_splits.R`.

## UK Biobank-shaped extracts (`ukb/`)

The folder holds 500 synthetic participants. About 60% are stone formers with 1–5 stone events; the rest have incidental comorbidity codes.

Participant IDs run from 9000001 to 9000500, outside the UK Biobank ID range, so a synthetic file cannot be joined to a real extract by accident.

| File | UK Biobank source |
|---|---|
| `diet_data_updated__participant.csv` | participant table: demographics, diet, anthropometry |
| `biochem_participant.csv` | participant table: biochemistry, blood pressure, urine, Townsend |
| `additional_bloods_participant.csv` | participant table: ALT, AST, glucose, direct bilirubin |
| `gp_data_gp_clinical.csv` | primary care (GP) clinical events |
| `data_hesin.csv`, `data_hesin_diag.csv`, `data_hesin_oper.csv`, `data_hesin_critical.csv` | hospital episode statistics record tables |
| `icd10_upto196_participant.csv`, `icd10_morethan196_participant.csv`, `icd10_extra_participant.csv`, `icd9_participant.csv` | participant-level ICD-10 / ICD-9 diagnoses with dates |

### Step 1. Regenerate the extracts

The first command writes the core extracts. The second adds biochemistry, additional bloods and the extended diet columns. Both write into `dummy_data/ukb/` wherever they are run from.

```bash
cd dummy_data/ukb
python3 make_dummy.py
python3 make_dummy_bio.py
```

### Step 2. Use the extracts

Copy the files into the working directory of a UK Biobank step in place of the real extracts (`ukb/README.md` lists the inputs of each step), for example:

```bash
cp dummy_data/ukb/*.csv <working directory of the ukb/ step>/
```

### Format rules (the parsing code depends on them)

- `diagnoses_icd10` is a `|`-separated string of bare codes (`N200|E119`).
- Code and date arrays align by position. A participant with k codes has date arrays `0 … k-1` filled and the rest blank.
- Dates are ISO `yyyy-mm-dd`.
- Biochemistry and some diet columns use the Data Showcase naming `<Field> | Instance N`, which `ukb/phenotype/01_metabolic_syndrome_atp3.R` and `ukb/ml/R/ml_02_biochemistry.R` match by regular expression. Renaming them makes those modules return all-missing values without an error.
- Values are in UK Biobank units: mmol/L for lipids and glucose; µmol/L for creatinine, urate and bilirubin; mmol/mol for HbA1c.

These files exercise the code paths. They do not reproduce the cohort's epidemiology.

## Synthetic PRS result tables (`nb13_sections9_10/`)

These are simulated versions of the four-model and PRS-split tables written by `aou/notebooks/09_prs_case_control.ipynb`: `four_model_{occurrence,recurrence}{,_calib,_dca,_reclass}_aou.csv`, `prs_splits_{occurrence,recurrence,recurrence_mcf}_aou.csv`. `summary_stats/reporting/` falls back to them when no All of Us results are supplied (`summary_stats/reporting/README.md`).

### Step 1. Regenerate the tables

Run from the repository root (the script uses paths relative to it).

```bash
Rscript dummy_data/nb13_sections9_10/make_synthetic_outputs.R
```

### Step 2. Use the tables

Run the `summary_stats/reporting/` PRS scripts with no All of Us files in `DIR_AOU_RES`; they print a warning and read these tables. Synthetic outputs must not be reported.

```bash
cd summary_stats/reporting && Rscript fig06_prs_forest.R
```
