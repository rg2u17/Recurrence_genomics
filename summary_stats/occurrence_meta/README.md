# Occurrence meta-analysis

A 13-cohort meta-analysis of kidney stone occurrence on GWAS summary statistics: FinnGen R12, UK Biobank WGS, BioBank Japan, China Kadoorie Biobank, All of Us (six ancestries) and the Million Veteran Program (three populations). All positions are GRCh38. It runs on a local machine.

- **Primary analysis:** fixed-effect inverse-variance (IVW) meta-analysis. Each cohort's standard errors are scaled by its LDSC intercept, and the meta-level LDSC intercept is applied once more.
- **Heterogeneity:** MR-MEGA on the same LDSC-corrected inputs gives the ancestry-correlated and residual heterogeneity p-values.
- **Sensitivity analyses:**
  - S1: IVW with lambda GC;
  - S2: MR-MEGA with LDSC correction;
  - S3: MR-MEGA with lambda GC on the inputs and the output;
  - S4: leave-AoU-out IVW;
  - S5: leave-UKB-out IVW;
  - leave-AoU-out MR-MEGA with lambda GC (FUMA).
- **Loci:** loci are FUMA genomic risk loci. Labels and known/novel calls follow published kidney-stone signals within 250 kb (Lovegrove et al. 2025, Cao et al. 2025, the GWAS Catalog) and a hand-curated label list.

The leave-target-out metas from `08_leaveout_metas.R` are also the inputs to `../prs_weights/`.

## Before you start

- Complete the one-off set-up in `../README.md` (`KSD_WORK`, packages, tools).
- Run every script from this folder. `config_local.R` / `config_local.sh` read the shared `../config.R` / `../config.sh` and make the paths absolute; a relative `KSD_WORK` is taken from `summary_stats/`. Scripts work inside `DIR_META`, which holds `harmonised/`, `ldsc/`, `mrmega/`, `ivw/`, `ldsc_gc/`, `primary/`, `leaveout/`, `leaveout_ldsc/`, `sensitivity/`, `fuma/` and `plots/`.
- `R/report_helpers.R` sets the paths and figure settings that 11 and 13 share and loads the GWAS helpers in `summary_stats/R/` (also used by `reporting/`): nearest-gene lookup, published-locus lists, FUMA locus placement, the labelled Manhattan and the label lists.

### Prepared inputs

| Location | Content | Source |
|---|---|---|
| `DIR_SUMSTATS/finngen_R12_N14_CALCUKIDUR.gz` | FinnGen R12, endpoint N14_CALCUKIDUR | FinnGen public results, https://www.finngen.fi/en/access_results |
| `DIR_SUMSTATS/hum0197.v3.BBJ.Uro.v1.zip` | BioBank Japan urolithiasis (GRCh37) | NBDC Human Database hum0197 v3, https://humandbs.dbcls.jp/en/hum0197-v3 |
| `DIR_SUMSTATS/n20.tsv` | China Kadoorie Biobank N20 (GRCh37, decrypted) | CKB, on application (https://www.ckbiobank.org); **may not be redistributed**. Skipped when absent |
| `DIR_SUMSTATS/mvp/mvp_ksd_{eur,afr,his}.tsv.gz` | MVP calculus of kidney, EUR / AFR / HIS | GWAS Catalog GCST90476145, GCST90478566, GCST90476144 (https://www.ebi.ac.uk/gwas/studies/) |
| `DIR_UKB_GWAS/plink_wgs_ksd_no_ksd_gwas_add.txt.gz` | UK Biobank WGS GWAS (plink2 `--glm`) | `ukb/occurrence_gwas/` on the RAP (`dx download`, see `../README.md`) |
| `DIR_AOU_GWAS/<ANC>/chr<N>_<anc>.KSD.glm.logistic.hybrid[.gz]` | All of Us GWAS per ancestry (AFR, AMR, EAS, EUR, SAS, MID) | `aou/notebooks/04_ksd_gwas`, bucket `data/ksd_gwas/<ANC>/` |
| `DIR_RESOURCES/hg19ToHg38.over.chain` | liftOver chain | https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz (gunzipped) |
| `DIR_RESOURCES/ref_1kg/ldblk_1kg_{eur,eas,afr,amr}/` | PRS-CSx 1000 Genomes LD blocks | https://github.com/getian107/PRScsx (LD reference panels) |
| `DIR_RESOURCES/cao2025_supplementary/41467_2025_58782_MOESM4_ESM.xls` | Cao et al. 2025, Supplementary Data 2 | Nat Commun 16:3473 (2025), supplementary information |
| `DIR_FUMA/FUMA_job<ID>/`, `FUMA_gene2func<ID>/` | FUMA results (unzipped) | https://fuma.ctglab.nl (v1.8.2), Steps 11, 12 and 21 |
| `reference/published_ksd_signals_s4.tsv` | Independent signals of the UKB + FinnGen meta (GRCh37) | Lovegrove et al. 2025, J Clin Invest 135:e186915, Table S4 (https://doi.org/10.1172/JCI186915) |
| `reference/published_ksd_signals_s4_grch38.csv` | The same signals with GRCh38 positions | as above; used by `../recurrence_gwas/` |
| `reference/locus_label_overrides.csv` | Manual gene labels by lead position (CHR, BP, label) | hand-curated |
| `reference/novel_label_review_list.csv` | Manual review of new novel labels | hand-curated; a record of the review, not read by any script |

FinnGen, MVP and the published supplementary tables are public. Anything derived from the CKB file (the harmonised CKB input, every meta-analysis output that includes CKB, and the PRS weights built from them) may not be redistributed without CKB's permission.

### FUMA jobs

FUMA jobs are submitted by hand at the marked steps (input build GRCh38). Save the results as `DIR_FUMA/FUMA_job<ID>` (SNP2GENE) and `DIR_FUMA/FUMA_gene2func<ID>` (GENE2FUNC). The job numbers are set by environment variables (`IVW_JOB`, `G2F_JOB`, `MRMEGA_JOB`; defaults 790327, 790496 and 790545 in `run_all.sh`). The hand relabels in `13_manhattan_fuma_style.R` refer to the locus numbers of two earlier FUMA jobs of this meta (`FUMA_job783288`, the 12-cohort MR-MEGA; `FUMA_job786559`, the 12-cohort IVW), so those folders are needed too.

## Steps

`bash run_all.sh` runs every step in order. It stops with an error at Step 12 if the FUMA job folders of Step 11 are not in `DIR_FUMA` yet, and at Step 19 if the S2 job of Step 18 is missing, so run it in parts around the FUMA jobs (or run the steps one at a time). The steps below are the same commands, one at a time, from this folder (`cd summary_stats/occurrence_meta`; for the shell variables, `. ./config_local.sh` and the job numbers, e.g. `IVW_JOB=790327 G2F_JOB=790496 MRMEGA_JOB=790545`).

### Step 1. Harmonise the cohorts (`01_harmonise.R`)

Puts each cohort into MR-MEGA format on GRCh38 (BBJ and CKB lifted over), MAF ≥ 1%, with an rsID map from FinnGen.
- **Inputs:** the prepared GWAS files and the liftOver chain above.
- **Run:**
  ```bash
  cd summary_stats/occurrence_meta && Rscript 01_harmonise.R
  ```
- **Outputs:** `DIR_META/harmonised/<cohort>.txt.gz`, `harmonised/rsid_map.txt.gz`. Cohorts already harmonised are skipped when the script runs again.

### Step 2. Compute LD scores (`02_ld_scores_1kg.py`)

HapMap3 LD scores per ancestry from the PRS-CSx 1000 Genomes LD blocks.
- **Inputs:** `DIR_RESOURCES/ref_1kg/ldblk_1kg_<anc>/`.
- **Run:**
  ```bash
  . ./config_local.sh && python3 -I 02_ld_scores_1kg.py "$DIR_RESOURCES/ref_1kg" "$DIR_META/ldsc"
  ```
- **Outputs:** `DIR_META/ldsc/ld_{eur,afr,amr,eas}.tsv.gz`.

### Step 3. Estimate LDSC intercepts (`03_ldsc_intercepts.R`)

LDSC intercept per cohort (bigsnpr `snp_ldsc`).
- **Inputs:** Steps 1 and 2.
- **Run:** `Rscript 03_ldsc_intercepts.R`
- **Outputs:** `DIR_META/ldsc/intercepts.csv`.

### Step 4. Run MR-MEGA with lambda GC (`04_mrmega_lambda_gc.sh`)

Sensitivity analysis S3: MR-MEGA, `--gc --gco --pc 3`.
- **Inputs:** `DIR_META/harmonised/`; `MRMEGA`.
- **Run:** `bash 04_mrmega_lambda_gc.sh`
- **Outputs:** `DIR_META/mrmega/mrmega_primary.result` and `.log`.

### Step 5. Run IVW with lambda GC (`05_ivw_lambda_gc.R`)

S1: IVW with lambda GC; FUMA file and summary for S3.
- **Inputs:** Steps 1 and 4.
- **Run:** `Rscript 05_ivw_lambda_gc.R`
- **Outputs:** `DIR_META/ivw/ivw_sensitivity.txt.gz`, `fuma/new_meta_mrmega_fuma_grch38.txt.gz` (+ `_6col`), `meta_summary.csv`.

### Step 6. Build LDSC-corrected inputs and metas (`06_meta_ldsc_gc.R`)

LDSC-corrected inputs; S2: MR-MEGA without GC; IVW; comparison with the lambda-GC versions.
- **Inputs:** Steps 1, 3 and 5.
- **Run:** `Rscript 06_meta_ldsc_gc.R`
- **Outputs:** `DIR_META/ldsc_gc/inputs/*.txt.gz`, `ldsc_gc/mrmega_ldscgc.{result,log}`, `ldsc_gc/ivw_ldscgc.txt.gz`, `ldsc_gc/comparison.csv`, `ldsc_gc/loci_<analysis>.csv`.

### Step 7. Run the primary IVW + LDSC meta (`07_primary_ivw_ldsc.R`)

Primary IVW + LDSC, loci (500 kb), FUMA input.
- **Inputs:** Steps 2, 5 and 6.
- **Run:** `Rscript 07_primary_ivw_ldsc.R`
- **Outputs:** `DIR_META/primary/new_meta_ivw_ldsc.txt.gz`, `primary/primary_summary.csv`, `primary/loci_primary.csv`, `fuma/new_meta_ivw_ldsc_fuma_grch38.txt.gz` (+ `_6col`).

### Step 8. Run the leave-target-out metas (`08_leaveout_metas.R`)

Leave-AoU-out and leave-UKB-out IVW (`GC=ldsc`; `GC=lambda` for the leave-AoU-out MR-MEGA).
- **Inputs:** Steps 1–3.
- **Run:**
  ```bash
  GC=ldsc Rscript 08_leaveout_metas.R
  GC=lambda Rscript 08_leaveout_metas.R
  ```
- **Outputs:** `DIR_META/leaveout_ldsc/{aou,ukb}/` (+ `meta_intercepts.csv`) and `DIR_META/leaveout/{aou,ukb}/`, each with `{all,eur,eas,afr,amr[,sas]}_ivw.txt.gz` and `cohorts.txt`.

### Step 9. Compare the sensitivity analyses (`09_sensitivity_occurrence.R`)

Primary loci across S1–S5.
- **Inputs:** Steps 4–8.
- **Run:** `Rscript 09_sensitivity_occurrence.R`
- **Outputs:** `DIR_META/sensitivity/occurrence_sensitivity_summary.csv`, `sensitivity/occurrence_primary_loci_by_analysis.csv`.

### Step 10. Draw the primary Manhattan and QQ plots (`10_manhattan_primary.R`)

Manhattan and QQ plots (CMplot).
- **Inputs:** Step 7.
- **Run:** `Rscript 10_manhattan_primary.R`
- **Outputs:** `DIR_META/plots/Rect_Manhtn.primary_ivw_ldsc.{png,pdf}`, `plots/QQplot.primary_ivw_ldsc.{png,pdf}`.

### Step 11. Submit the primary FUMA jobs (by hand)

SNP2GENE on `DIR_META/fuma/new_meta_ivw_ldsc_fuma_grch38_6col.txt.gz` (input build GRCh38), saved as `DIR_FUMA/FUMA_job$IVW_JOB`; GENE2FUNC on its mapped genes, saved as `DIR_FUMA/FUMA_gene2func$G2F_JOB`.

### Step 12. Write the loci table (`11_loci_table.R`)

Supplementary loci table, per-cohort results, dictionary.
- **Inputs:** Steps 6, 7 and 9; the SNP2GENE job (`JOB`, folder name).
- **Run:** `JOB=FUMA_job$IVW_JOB Rscript 11_loci_table.R`
- **Outputs:** `DIR_META/primary/supp_table_occurrence_loci.csv`, `supp_table_occurrence_loci_by_cohort.csv`, `supp_table_occurrence_loci_dictionary.csv`.

### Step 13. Compare IVW with MR-MEGA (`12_ivw_vs_mrmega_scatter.R`)

IVW vs MR-MEGA p-values (`IVW_MODE=percohort`, then `final`).
- **Inputs:** Step 7.
- **Run:**
  ```bash
  IVW_MODE=percohort Rscript 12_ivw_vs_mrmega_scatter.R
  IVW_MODE=final Rscript 12_ivw_vs_mrmega_scatter.R
  ```
- **Outputs:** `DIR_META/plots/ivw_vs_mrmega_scatter_<mode>.{png,pdf}`, `plots/ivw_vs_mrmega_counts_<mode>.csv`.

### Step 14. Draw the FUMA-labelled Manhattan (`13_manhattan_fuma_style.R`)

FUMA-labelled Manhattan with QQ and IVW-vs-MR-MEGA insets.
- **Inputs:** Step 7; `DIR_FUMA/FUMA_job$IVW_JOB`, `FUMA_job783288`, `FUMA_job786559`; `reference/`; the Cao supplementary table.
- **Run:** `JOB=FUMA_job$IVW_JOB Rscript 13_manhattan_fuma_style.R`
- **Outputs:** `DIR_META/plots/primary_ivw_ldsc_12cohort_fuma_manhattan.png` (+ `_qq.png`, + `_fuma_manhattan.csv`, the label table read by Steps 15, 17 and 19 and by `../reporting/fig03_locus_miami.R`).

### Step 15. Tabulate the FUMA results (`14_fuma_results.R`)

Tables from the FUMA SNP2GENE and GENE2FUNC jobs.
- **Inputs:** both FUMA jobs; Step 14.
- **Run:** `S2G_JOB=$IVW_JOB G2F_JOB=$G2F_JOB Rscript 14_fuma_results.R` (also `N_GWAS`, `COHORTS`).
- **Outputs:** `DIR_META/fuma_results_job<S2G_JOB>/` (CSV + README.md), including `fuma_genomic_risk_loci.csv` read by `../recurrence_gwas/05`.

### Step 16. Write the MAGMA gene-set table (`15_magma_genesets_table.R`)

MAGMA gene-set table (Word).
- **Inputs:** Step 15.
- **Run:** `S2G_JOB=$IVW_JOB Rscript 15_magma_genesets_table.R`
- **Outputs:** `DIR_META/fuma_results_job<S2G_JOB>/table20_magma_genesets_compact.{csv,docx}`.

### Step 17. Write the FUMA loci table (`16_fuma_loci_table.R`)

Loci table of the labelled FUMA loci (Word).
- **Inputs:** Steps 7 and 14; the SNP2GENE job (`JOB`, job number).
- **Run:** `JOB=$IVW_JOB Rscript 16_fuma_loci_table.R`
- **Outputs:** `DIR_META/primary/fuma790327_loci_table.{csv,docx}` (the job number in the name is fixed).

### Step 18. Build the FUMA input for S2 (`17_fuma_mrmega_ldsc.R`)

FUMA input for S2, then a SNP2GENE job by hand on `DIR_META/fuma/new_meta_mrmega_ldsc_fuma_grch38_6col.txt.gz`, saved as `DIR_FUMA/FUMA_job$MRMEGA_JOB`.
- **Inputs:** Step 7.
- **Run:** `Rscript 17_fuma_mrmega_ldsc.R`
- **Outputs:** `DIR_META/fuma/new_meta_mrmega_ldsc_fuma_grch38.txt.gz` and `_6col.txt.gz`.

### Step 19. Assess heterogeneity at the S2 loci (`18_mrmega_fuma_loci_het.R`)

Heterogeneity at the S2 FUMA loci.
- **Inputs:** Steps 6, 7 and 14; both SNP2GENE jobs.
- **Run:** `MRMEGA_JOB=$MRMEGA_JOB IVW_JOB=$IVW_JOB Rscript 18_mrmega_fuma_loci_het.R`
- **Outputs:** `DIR_META/sensitivity/mrmega_fuma790545_loci_heterogeneity.csv` (fixed name).

### Step 20. Write the heterogeneity table (`19_mrmega_het_table.R`)

Heterogeneity table (Word).
- **Inputs:** Step 19.
- **Run:** `Rscript 19_mrmega_het_table.R`
- **Outputs:** `DIR_META/sensitivity/table19_mrmega_heterogeneity.{csv,docx}`.

### Step 21. Run the leave-AoU-out MR-MEGA (`20_mrmega_leaveout_aou.sh`, `21_fuma_leaveout_aou.R`)

Leave-AoU-out MR-MEGA, `--gc --gco --pc 2`, and its FUMA input; then a SNP2GENE job by hand on `DIR_META/leaveout/aou/mrmega/mrmega_xaou_fuma_grch38_6col.txt.gz`.
- **Inputs:** Step 8 (`GC=lambda`).
- **Run:**
  ```bash
  bash 20_mrmega_leaveout_aou.sh
  Rscript 21_fuma_leaveout_aou.R
  ```
- **Outputs:** `DIR_META/leaveout/aou/mrmega/mrmega_xaou.result`, `mrmega_xaou_results.txt.gz`, `mrmega_xaou_fuma_grch38.txt.gz`, `mrmega_xaou_fuma_grch38_6col.txt.gz`.

## Outputs passed on

- `DIR_META/harmonised/`, `leaveout_ldsc/`, `leaveout/` → `../prs_weights/`.
- `DIR_META/primary/new_meta_ivw_ldsc.txt.gz` → `../recurrence_gwas/` (index-event bias), `../reporting/`, `../locus_followup/`.
- `DIR_META/fuma_results_job<S2G_JOB>/fuma_genomic_risk_loci.csv` → `../recurrence_gwas/05`.
- `DIR_META/plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv` → `../reporting/fig03_locus_miami.R`.
- `DIR_META/harmonised/<cohort>.txt.gz`, `leaveout_ldsc/aou/{all,eur}_ivw.txt.gz` → `../locus_followup/` region extracts.

## Requirements

- R with `data.table`, `bigsnpr`, `rtracklayer`, `GenomicRanges`, `CMplot`, `ggplot2`, `patchwork`, `hexbin`, `scales`, `readxl`, `EnsDb.Hsapiens.v86` and `ensembldb` (nearest genes); `ragg` optional.
- Python 3 with `numpy` and `h5py` (Step 2).
- MR-MEGA v0.2 (https://genomics.ut.ee/en/tools): `MRMEGA` environment variable, default `DIR_TOOLS/mrmega_src/MR-MEGA`. The macOS build returns NaN p-values for large χ², so p is recomputed from χ² and df throughout.
- pandoc (`PANDOC`, default `pandoc` on the path) and python3 for the Word tables.
- FUMA v1.8.2 (web).
- `gzcat` (Steps 17 and 19; see `../README.md` for Linux).

## Notes

- MR-MEGA splits its input list on whitespace; when `DIR_META` contains spaces, Steps 4 and 21 symlink the inputs into `/tmp` first.
- Output names in Steps 17 and 19 carry the job numbers of the reported analysis whatever `JOB` / `MRMEGA_JOB` is set to.
