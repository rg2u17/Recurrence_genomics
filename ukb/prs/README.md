# Polygenic scores in UK Biobank (`ukb/prs`)

Scores UK Biobank participants with clumping-and-thresholding (C+T) and LDpred2-auto weights, evaluates
the scores for KSD occurrence, tunes C+T for recurrence, and builds the UK Biobank four-model tables and
the low-risk replication. Every step runs on the UK Biobank Research Analysis Platform (RAP); the weights it
needs from All of Us and from `summary_stats/` are uploaded to the RAP first. The recurrence hand-offs are
those of the original recurrence definition.

## Before you start

### Session

- A RAP JupyterLab or RStudio session set up as in [`ukb/README.md`](../README.md) ("Before you start"),
  with `BASE`, `CODE` and `PROJ` set. The LDpred2 fits (`04`, `07`) and the C+T evaluation (`06`) need about
  64 GB RAM and 40–80 GB disk (e.g. `mem3_ssd1_v2_x16`); `04` and `07` download the public LD reference
  (7.7 GB), so the session needs internet access.
- PLINK 1.9 (`plink`) for `02`; PLINK 2 (`plink2`, used when on the `PATH`) or PLINK 1.9 for `05` and `08`.
- R packages: tidyverse, data.table, pROC, rcompanion, gt, gtExtras, caret, ResourceSelection, survival,
  survminer, coxme, sandwich, patchwork, R.utils (reading `.gz` with `fread`), bigsnpr (LDpred2), plus the
  libraries loaded in the setup chunk of `06_ct_evaluation.Rmd`. `04` and `07` install bigsnpr, data.table,
  dplyr, tidyr, vctrs, tibble and R.utils when missing. For the rest:

  ```bash
  Rscript -e 'install.packages(c("R.utils","DataExplorer","parameters","caret","ROSE","mice","MLeval","qqman","umap","Rtsne","fabricatr","corrr","ggcorrplot","FactoMineR","factoextra","xgboost","shapviz","rms","ResourceSelection","rcompanion","reticulate"), repos = "https://cloud.r-project.org")'
  ```

### Working directory

Every script reads and writes its files by bare name in the current working directory and sources its
helpers by bare name. All steps run in one working directory, `$BASE/prs`. `05` and `08` download a missing
weight file from, and upload their score files to, the current project folder (`dx pwd`), so set that to
`$PROJ/prs/` first:

```bash
mkdir -p $BASE/prs && cd $BASE/prs
cp $CODE/prs/* .
cp $CODE/../aou/lib/{four_model_tables.R,prs_splits.R,prs_lowrisk_5y.R} .   # sourced by 09 and 10
dx mkdir -p $PROJ/prs && dx cd $PROJ/prs
```

### Inputs

| File | Comes from | How it arrives in `$PROJ/prs/` (or `$PROJ/extracts/`) |
|---|---|---|
| `chr{1..22}_eur.KSD.glm.logistic.hybrid.gz` | All of Us v9 European occurrence GWAS, plink2 `--glm` (`aou/notebooks/04_ksd_gwas.ipynb`) | All of Us → local → `dx upload` (see `ukb/README.md`, "Uploaded to the RAP") |
| `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` | UK Biobank European WGS occurrence GWAS (`ukb/occurrence_gwas/`, `$PROJ/occurrence_gwas/`) | already on the RAP |
| `ldpred2_aou_{eur,afr,amr,eas}_weights_workbench.txt` | All of Us LDpred2-auto weights (`aou/notebooks/08_ldpred2_weights.ipynb`, Parts C and D; the bucket's `data/ldpred2/ldpred2_aou_<anc>_weights.txt`, saved under this name) | All of Us → local → `dx upload` |
| `newma_xukb_ldsc_eur_ldpred2.txt.gz`, `prscsx_newma_xukb_ldsc_meta.txt` | leave-UK-Biobank-out weights (`summary_stats/prs_weights/12_upload_newma_ukb.R`) | local → `dx upload` |
| the genome-wide GRCh38 UK Biobank bfile (`GENO`, default `ukb_wgs_merged`) | prepared input | on the RAP |
| `pheno_allsf_nsf.txt` | prepared input | `$PROJ/extracts/` |
| `diet_data_updated__participant.csv` (Table Exporter, original headers): `Participant ID`, `Year of birth`, `Month of birth`, `Date N20 first reported`, `Date N22 first reported` | prepared input (the same file as the grid step's extract) | `$PROJ/extracts/` |
| `UMOD_collapsed_genotype.csv`: participant ID (`IID`/`eid`/`participant_id`), `LikelyPathogenic_carrier`, `VUS_high_interest_carrier` | prepared input | `$PROJ/extracts/` |
| C+T profiles with no producing commands here: `AoU_score_{250,500}kb.<p>.profile`, `AoU_score_500kb.1.profile`, `MA_score_{250,500}.<p>.profile` and `MA_score.<p>.profile` (UKB + BBJ + FinnGen meta-analysis weights) | prepared inputs | `$PROJ/extracts/` |
| `transitions_long_ukb.csv`, `event_dates_long_ukb.csv`, `age_at_first_stone_df.rds` | grid step, original definition (`ukb/README.md`, step 1) | `$PROJ/grid_original/` |

`pheno_allsf_nsf.txt` has `FID`, `IID`, `pheno` (1 = KSD, 0 = no KSD), `age_at_recruitment`, `sex`,
`genetic_principal_components_array_1`…`_10`, `missingness`, `genotype_measurement_batch` and `genetic_sex`.
Models use every column except `FID`, `pheno`, `missingness` and `genotype_measurement_batch` as covariates.

## Steps

### Step 1. Write the C+T weight files (`01_ct_weights.R`)

Writes PLINK-ready weights from two European occurrence GWAS: All of Us (`aou_eur`) and UK Biobank
(`ukb_eur`). A source whose weight file already exists, or whose GWAS is not in the working directory, is
skipped.

**Inputs:** `chr{1..22}_eur.KSD.glm.logistic.hybrid.gz`, `plink_wgs_ksd_no_ksd_gwas_add.txt.gz`.

**Run:**

```bash
dx download "$PROJ/prs/chr*_eur.KSD.glm.logistic.hybrid.gz" $PROJ/occurrence_gwas/plink_wgs_ksd_no_ksd_gwas_add.txt.gz
Rscript 01_ct_weights.R
```

**Outputs:** `aou_v9_eur_ksd_for_prs.txt`, `aou_v9_eur_ksd_SNP.pvalue`, `aou_v9_eur_range_list`,
`ukb_eur_ksd_for_prs.txt`, `ukb_eur_ksd_SNP.pvalue`, `ukb_eur_range_list` (`SNP A1 A2 BETA P CHR BP`,
A1 = effect allele, BETA = log-odds; thresholds 1e-8 to 1).

### Step 2. Clump and score with PLINK 1.9 (`02_ct_plink.sh`)

PLINK 1.9 clumping (r² 0.1, 250 and 500 kb) and `--score` with p-value ranges, for one or both weight sets
(`aou_eur`, `ukb_eur`; both by default).

**Inputs:** the six weight files of step 1; the genome-wide bfile (`GENO`, a bfile stem, which may be a path
under `/mnt/project/`).

**Run:**

```bash
GENO=<bfile stem> bash 02_ct_plink.sh aou_eur ukb_eur
dx upload --brief AoU_EUR_score_*.profile UKB_EUR_score_*.profile     # into $PROJ/prs/
```

**Outputs:** `AoU_EUR_score_{250,500}kb.<p>.profile`, `UKB_EUR_score_{250,500}kb.<p>.profile` (`SCORE` is
the per-allele mean), plus `*.clumped`, `*.valid.snp`.

### Step 3. Convert the All of Us LDpred2 weights (`03_convert_workbench_weights.R`)

Converts the All of Us LDpred2-auto weights (`ID A1 BETA`, `ID = chrN:pos:REF:ALT`) to the layout `05` reads;
weights whose A1 is neither REF nor ALT are dropped. `afr`/`amr`/`eas` were fitted in All of Us with
1000 Genomes LD of the same ancestry.

**Inputs:** `ldpred2_aou_{eur,afr,amr,eas}_weights_workbench.txt`.

**Run:**

```bash
dx download "$PROJ/prs/ldpred2_aou_*_weights_workbench.txt"
Rscript 03_convert_workbench_weights.R
dx upload --brief ldpred2_aou_{eur,afr,amr,eas}_weights.txt            # into $PROJ/prs/
```

**Outputs:** `ldpred2_aou_{eur,afr,amr,eas}_weights.txt` (`CHR POS A1 A0 BETA`, GRCh38).

### Step 4. Fit LDpred2-auto on the All of Us and UK Biobank European GWAS (`04_fit_ldpred2_local.R`)

LDpred2-auto on the AoU European and UKB European occurrence GWAS, from summary statistics and the public
LD reference only (Privé HapMap3, European UK Biobank LD with independent blocks, downloaded once into
`ldpred2_work/`). Same LD reference, QC, chains and convergence filter as `aou/notebooks/08_ldpred2_weights`.
The `eur` fit writes `ldpred2_aou_eur_weights.txt`, the same file name as step 3's `eur` output; step 5
scores whichever was written last.

**Inputs:** `chr{1..22}_eur.KSD.glm.logistic.hybrid.gz`, `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` (step 1).

**Run:**

```bash
Rscript 04_fit_ldpred2_local.R
dx upload --brief ldpred2_aou_eur_weights.txt ldpred2_ukb_eur_weights.txt ldpred2_params_aou_to_ukb.csv
```

**Outputs:** `ldpred2_aou_eur_weights.txt`, `ldpred2_ukb_eur_weights.txt` (`CHR POS A1 A0 BETA`, GRCh38,
A1 = effect allele), `ldpred2_params_aou_to_ukb.csv` (h2, p, chains); LD reference and scratch files in
`ldpred2_work/`.

### Step 5. Score the LDpred2 weights (`05_score_ldpred2_rap.sh`)

Scores UK Biobank with each LDpred2-auto weight set (`eur`, `afr`, `amr`, `eas` = All of Us; `ukb` = UK
Biobank European, in-sample). Weights are matched to the bfile by chromosome, GRCh38 position and the two
alleles in either order; the script stops if under 80% of variants match.

**Inputs:** `ldpred2_aou_{eur,afr,amr,eas}_weights.txt`, `ldpred2_ukb_eur_weights.txt` (working directory,
else downloaded from the current project folder); the bfile (`GENO`; `.bed/.bim/.fam` must exist at that
stem).

**Run** (`SOURCES` picks the weight sets, default `"eur afr amr eas ukb"`):

```bash
GENO=<bfile stem> bash 05_score_ldpred2_rap.sh
```

**Outputs:** `LDpred2_AoU_{EUR,AFR,AMR,EAS}_score.sscore`, `LDpred2_UKB_EUR_score.sscore` (`.profile` with
PLINK 1.9), uploaded to the current project folder.

### Step 6. Evaluate the C+T and LDpred2 scores (`06_ct_evaluation.Rmd`)

C+T grids (KSD vs no KSD), all C+T occurrence results with 95% CIs, LDpred2 occurrence, the occurrence figure,
UMOD carriers vs KSD, and C+T tuning for recurrence. `prs_occurrence_summary.R` is a helper it sources.

**Inputs:** `pheno_allsf_nsf.txt`, `diet_data_updated__participant.csv`, `UMOD_collapsed_genotype.csv`; the
C+T profiles `AoU_score_{250,500}kb.<p>.profile`, `AoU_score_500kb.1.profile`, `MA_score_{250,500}.<p>.profile`
(read unconditionally), `MA_score.<p>.profile`, `AoU_EUR_score_*`, `UKB_EUR_score_*`; the
`LDpred2_*_score.sscore` files; the recurrence hand-offs `transitions_long_ukb.csv`, `event_dates_long_ukb.csv`,
`age_at_first_stone_df.rds`. Sections whose `AoU_EUR`, `UKB_EUR`, `MA_score.<p>` or LDpred2 score files are
missing are skipped.

**Run:**

```bash
dx download "$PROJ/extracts/pheno_allsf_nsf.txt" "$PROJ/extracts/diet_data_updated__participant.csv" \
            "$PROJ/extracts/UMOD_collapsed_genotype.csv" "$PROJ/extracts/*.profile"
dx download $PROJ/grid_original/{transitions_long_ukb.csv,event_dates_long_ukb.csv,age_at_first_stone_df.rds}
snap
Rscript -e 'rmarkdown::render("06_ct_evaluation.Rmd")'
save $PROJ/prs/
```

**Outputs:** `prs_ct_results_{aou,aou_eur,ukb_eur}_in_ukb.csv`, `prs_ct_occurrence_all_ukb.csv`,
`prs_ldpred2_occurrence_aou_in_ukb.csv`, `prs_occurrence_{metrics,roc,or,cumhaz,hyperparameters}_ukb.csv`,
`prs_occurrence_fig_eur_ukb.pdf`, `PRS_plot_aou_eur_*.png`, `umod_ksd_vs_no_ksd_ukb.csv`,
`prs_ct_recurrence_{binary,recurrent,selection}_ukb.csv`, `prs_ct_recurrence_frailty_cache.rds`, and the
rendered HTML.

### Step 7. Fit LDpred2-auto on the leave-UK-Biobank-out meta-analysis (`07_fit_ldpred2_newma_xukb_rap.R`)

LDpred2-auto on the Updated MA with UK Biobank left out (EUR IVW of All of Us EUR + FinnGen R12 + MVP EUR,
LDSC-corrected): the UK Biobank counterpart of the All of Us leave-AoU-out score. Same LD reference, SD QC,
n_eff from NEFF, 30 chains (p_init log-spaced 1e-4 to 0.2), shrink 0.95, no sign jumps, chain filter and mean
of the kept chains.

**Inputs:** `newma_xukb_ldsc_eur_ldpred2.txt.gz`. The environment variable `WORK` sets the scratch folder
(default `ldpred2_work`; the LD reference in its `ldref/` sub-folder is downloaded once and shared with step 4).

**Run:**

```bash
dx download $PROJ/prs/newma_xukb_ldsc_eur_ldpred2.txt.gz
Rscript 07_fit_ldpred2_newma_xukb_rap.R
dx upload --brief ldpred2_newma_xukb_ldsc_eur_weights.txt ldpred2_params_newma_xukb.csv
```

**Outputs:** `ldpred2_newma_xukb_ldsc_eur_weights.txt` (`CHR POS A1 A0 BETA`, GRCh38, A1 = effect allele),
`ldpred2_params_newma_xukb.csv` (h2, p, chains); scratch files in `ldpred2_work/`.

### Step 8. Score the leave-UK-Biobank-out weights (`08_score_newma_xukb_rap.sh`)

Scores UK Biobank with the LDpred2-auto weights of step 7 (`ldp`) and the PRS-CSx META weights (`csx`), matched
to the bfile as in step 5.

**Inputs:** `ldpred2_newma_xukb_ldsc_eur_weights.txt`, `prscsx_newma_xukb_ldsc_meta.txt` (working directory,
else downloaded from the current project folder); the bfile (`GENO`).

**Run** (`SOURCES="ldp"` or `"csx"` for one score):

```bash
GENO=<bfile stem> bash 08_score_newma_xukb_rap.sh
```

**Outputs:** `LDpred2_newMA_xUKB_EUR_score.sscore`, `PRSCSx_newMA_xUKB_score.sscore` (one score per
participant), uploaded to the current project folder.

### Step 9. Build the UK Biobank four-model tables (`09_four_model_tables.R`)

The UK Biobank side of the four-model comparison tables (KSD occurrence and recurrence), with the functions
and settings of the All of Us tables in `09_prs_case_control.ipynb` (K = 5, B = 200, H = 5, one fold seed for
every score). Scores: C+T 250 kb, p < 1e-4 from the UKB + BBJ + FinnGen meta-analysis (in-sample for
occurrence) and from the All of Us KSD GWAS.

**Inputs:** `four_model_tables.R` (from `aou/lib/`), `MA_score_250.1e-4.profile`,
`AoU_score_250kb.1e-4.profile`, `pheno_allsf_nsf.txt`, the recurrence hand-offs `transitions_long_ukb.csv`,
`event_dates_long_ukb.csv`, `age_at_first_stone_df.rds` (all in the working directory after step 6).

**Run:**

```bash
snap
Rscript 09_four_model_tables.R
save $PROJ/prs/
```

**Outputs:** `four_model_{occurrence,recurrence}{,_reclass,_calib,_dca}_ukb_dryrun.csv` (file names kept as
the table code expects them).

### Step 10. Replicate the low-risk analysis (`10_lowrisk_replication.R`)

The UK Biobank replication of the All of Us 5-year low-risk analysis (bottom of the PRS + EAU low risk), with
`rec_lowrisk_5y()` from `aou/lib/prs_lowrisk_5y.R`, H = 5 and min_n = 20, on stone formers scored with the
leave-UK-Biobank-out scores (LDpred2-auto EUR primary, PRS-CSx secondary). The phenotype file has no ancestry
column, so there is one panel.

**Inputs:** `four_model_tables.R`, `prs_splits.R`, `prs_lowrisk_5y.R` (from `aou/lib/`),
`LDpred2_newMA_xUKB_EUR_score.sscore`, `PRSCSx_newMA_xUKB_score.sscore` (step 8), `pheno_allsf_nsf.txt`, the
same recurrence hand-offs.

**Run:**

```bash
snap
Rscript 10_lowrisk_replication.R
save $PROJ/prs/
```

**Outputs:** `prs_splits_lowrisk5y_recurrence_ukb.csv`, `ukb_lowrisk_headline_vs_aou.csv`,
`ukb_newma_xukb_score_checks.csv`.

## Outputs passed on

- Score files (`.profile`, `.sscore`) hold one value per participant and stay on the RAP, in `$PROJ/prs/`. They
  are read by `recurrence_models/04_prognostic_accuracy_with_prs.Rmd` (`ukb/README.md`, step 4b) and by `ml/`.
- `prs_ct_recurrence_selection_ukb.csv` (C+T selection for recurrence) is read by
  `recurrence_models/04_prognostic_accuracy_with_prs.Rmd`, from `$PROJ/prs/`.
- The aggregate CSV/PDF/HTML outputs of steps 6, 9 and 10 may be downloaded to the local `DIR_UKB_RES`
  after a small-cell check.

## Requirements

R packages as in "Before you start"; PLINK 1.9 (C+T) and PLINK 2 or 1.9 (LDpred2 scoring); the `dx` toolkit.
`04` and `06` need about 64 GB RAM and 40–80 GB disk; `07` at least 64 GB RAM and 80 GB disk.

## Notes

- `02` uses PLINK 1.9 `--score` without `sum`, so `SCORE` is the per-allele mean, the column `06` reads.
  `05` and `08` write sums (`SCORE1_SUM` with PLINK 2, `SCORESUM` with PLINK 1.9).
- The `MA_score` series is sign-inverted on reading in `06`, `09` and `ml/` so that a higher score means higher
  risk.
- `04` and `07` set one BLAS thread per worker, because bigstatsr refuses `ncores > 1` with multi-threaded BLAS.

## External resources

- LDpred2 LD reference (HapMap3, European UK Biobank, with blocks): figshare 19213299,
  <https://doi.org/10.6084/m9.figshare.19213299>
- bigsnpr / LDpred2: <https://privefl.github.io/bigsnpr/>
- PLINK 1.9 / 2: <https://www.cog-genomics.org/plink/>
- Cao et al. 2025, Nat Commun (occurrence figure layout).
