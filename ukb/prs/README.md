# ukb/prs — polygenic scores in UK Biobank

Scores UK Biobank participants with clumping-and-thresholding (C+T) and LDpred2-auto weights, evaluates
the scores for KSD occurrence, tunes C+T for recurrence, and builds the UK Biobank four-model tables and
the low-risk replication.

Every script reads and writes its files by bare name in the current working directory and sources its
helpers by bare name (see `ukb/README.md`, "Working directories"). Local R steps run in an R working
directory (e.g. an RStudio project) holding the scripts and their inputs side by side; RAP steps run in a
terminal on the UK Biobank Research Analysis Platform, in a writable folder holding the script and its
inputs. Score files made on the RAP are downloaded into the R working directory. The recurrence hand-offs
are those of the original recurrence definition.

## Steps

| Step | Where | Place in the working directory | Writes |
|---|---|---|---|
| `02_ct_evaluation.Rmd` (first knit) | local | the files of the final knit (below) that exist at this point, plus `chr{1..22}_eur.KSD.glm.logistic.hybrid.gz` and `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` | PLINK-ready weights: `aou_v9_eur_ksd_for_prs.txt`, `aou_v9_eur_ksd_SNP.pvalue`, `aou_v9_eur_range_list`, `ukb_eur_ksd_for_prs.txt`, `ukb_eur_ksd_SNP.pvalue`, `ukb_eur_range_list`. Sections whose score files are missing are skipped. |
| `01_ct_plink.sh [aou_eur] [ukb_eur]` | RAP | the script, the six weight files above, the genome-wide bfile (`GENO`, default `ukb_wgs_merged`) | PLINK 1.9 clumping (r² 0.1, 250/500 kb) and `--score` with p-value ranges: `AoU_EUR_score_{250,500}kb.<p>.profile`, `UKB_EUR_score_{250,500}kb.<p>.profile` (plus `*.clumped`, `*.valid.snp`) |
| `03_convert_workbench_weights.R` | local | the script, `ldpred2_aou_{eur,afr,amr,eas}_weights_workbench.txt` (from `08_ldpred2_weights.ipynb`) | `ldpred2_aou_{eur,afr,amr,eas}_weights.txt` (CHR POS A1 A0 BETA) |
| `04_fit_ldpred2_local.R` | local | the script, `chr{1..22}_eur.KSD.glm.logistic.hybrid.gz`, `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` | LDpred2-auto on the AoU European and UKB European GWAS (summary statistics + public LD only): `ldpred2_aou_eur_weights.txt`, `ldpred2_ukb_eur_weights.txt`, `ldpred2_params_aou_to_ukb.csv`; LD reference and scratch files in `ldpred2_work/` |
| `05_score_ldpred2_rap.sh` | RAP | the script, `ldpred2_aou_{eur,afr,amr,eas}_weights.txt`, `ldpred2_ukb_eur_weights.txt` (downloaded from the RAP project if absent), the bfile (`GENO`) | `LDpred2_AoU_{EUR,AFR,AMR,EAS}_score.sscore`, `LDpred2_UKB_EUR_score.sscore` (`.profile` with PLINK 1.9), uploaded to the project |
| `02_ct_evaluation.Rmd` (final knit) | local | the Rmd, `prs_occurrence_summary.R`, `pheno_allsf_nsf.txt`, `diet_data_updated__participant.csv`, `UMOD_collapsed_genotype.csv`, the C+T profiles (`AoU_score_{250,500}kb.<p>.profile`, `MA_score_{250,500}.<p>.profile`, `MA_score.<p>.profile`, `AoU_EUR_score_*`, `UKB_EUR_score_*`), the `LDpred2_*_score.sscore` files, and the recurrence hand-offs `transitions_long_ukb.csv`, `event_dates_long_ukb.csv`, `age_at_first_stone_df.rds` | C+T grids (KSD vs no KSD), all C+T occurrence results with 95% CIs, LDpred2 occurrence, occurrence figure, UMOD carriers vs KSD, C+T tuning for recurrence: `prs_ct_results_{aou,aou_eur,ukb_eur}_in_ukb.csv`, `prs_ct_occurrence_all_ukb.csv`, `prs_ldpred2_occurrence_aou_in_ukb.csv`, `prs_occurrence_{metrics,roc,or,cumhaz,hyperparameters}_ukb.csv`, `prs_occurrence_fig_eur_ukb.pdf`, `PRS_plot_aou_eur_*.png`, `umod_ksd_vs_no_ksd_ukb.csv`, `prs_ct_recurrence_{binary,recurrent,selection}_ukb.csv`, `prs_ct_recurrence_frailty_cache.rds` |
| `06_fit_ldpred2_newma_xukb_rap.R` | RAP | the script, `newma_xukb_ldsc_eur_ldpred2.txt.gz` (from `summary_stats/prs_weights`) | LDpred2-auto on the Updated MA with UK Biobank left out (EUR, LDSC-corrected): `ldpred2_newma_xukb_ldsc_eur_weights.txt`, `ldpred2_params_newma_xukb.csv`; scratch files in `ldpred2_work/` |
| `07_score_newma_xukb_rap.sh` | RAP | the script, `ldpred2_newma_xukb_ldsc_eur_weights.txt`, `prscsx_newma_xukb_ldsc_meta.txt` (from `summary_stats/prs_weights`), the bfile (`GENO`) | `LDpred2_newMA_xUKB_EUR_score.sscore`, `PRSCSx_newMA_xUKB_score.sscore`, uploaded to the project |
| `08_four_model_tables.R` | local | the script, `four_model_tables.R` (from `aou/lib/`), `MA_score_250.1e-4.profile`, `AoU_score_250kb.1e-4.profile`, `pheno_allsf_nsf.txt`, the recurrence hand-offs `transitions_long_ukb.csv`, `event_dates_long_ukb.csv`, `age_at_first_stone_df.rds` | `four_model_{occurrence,recurrence}{,_reclass,_calib,_dca}_ukb_dryrun.csv` (file names kept as the table code expects them) |
| `09_lowrisk_replication.R` | local | the script, `four_model_tables.R`, `prs_splits.R`, `prs_lowrisk_5y.R` (from `aou/lib/`), `LDpred2_newMA_xUKB_EUR_score.sscore`, `PRSCSx_newMA_xUKB_score.sscore`, `pheno_allsf_nsf.txt`, the same recurrence hand-offs | `prs_splits_lowrisk5y_recurrence_ukb.csv`, `ukb_lowrisk_headline_vs_aou.csv`, `ukb_newma_xukb_score_checks.csv` |

Run the R scripts with `Rscript <script>` and the Rmd with `Rscript -e 'rmarkdown::render("02_ct_evaluation.Rmd")'`
in their working directory; the shell scripts with `GENO=<bfile stem> bash <script>` on the RAP.
`prs_occurrence_summary.R` is a helper sourced by `02_ct_evaluation.Rmd`.

## Inputs

- `pheno_allsf_nsf.txt`: `FID`, `IID`, `pheno` (1 = KSD, 0 = no KSD), `age_at_recruitment`,
  `sex`, `genetic_principal_components_array_1`…`_10`, `missingness`, `genotype_measurement_batch`,
  `genetic_sex`. Models use every column except `FID`, `pheno`, `missingness` and `genotype_measurement_batch`
  as covariates.
- `diet_data_updated__participant.csv` (Table Exporter, original headers): `Participant ID`,
  `Year of birth`, `Month of birth`, `Date N20 first reported`, `Date N22 first reported`.
- `UMOD_collapsed_genotype.csv`: participant ID (`IID`/`eid`/`participant_id`),
  `LikelyPathogenic_carrier`, `VUS_high_interest_carrier`.
- C+T profiles with no producing commands here: `AoU_score_{250,500}kb.<p>.profile`, `AoU_score_500kb.1.profile`,
  `MA_score_{250,500}.<p>.profile` and `MA_score.<p>.profile` (UKB + BBJ + FinnGen meta-analysis weights).
- `chr{1..22}_eur.KSD.glm.logistic.hybrid.gz`: All of Us v9 European occurrence GWAS, plink2 `--glm`.
- `plink_wgs_ksd_no_ksd_gwas_add.txt.gz`: UK Biobank European WGS occurrence GWAS, plink2 `--glm`.
- `ldpred2_aou_{eur,afr,amr,eas}_weights_workbench.txt` from the All of Us workbench.
- RAP: the genome-wide GRCh38 UK Biobank bfile (`GENO`, default `ukb_wgs_merged`);
  `newma_xukb_ldsc_eur_ldpred2.txt.gz` and `prscsx_newma_xukb_ldsc_meta.txt` from `summary_stats/prs_weights`.
- Recurrence hand-offs from the grid step (`ukb/recurrence_models`, original definition):
  `transitions_long_ukb.csv`, `event_dates_long_ukb.csv`, `age_at_first_stone_df.rds`.

`prs_ct_recurrence_selection_ukb.csv` (C+T selection for recurrence) is read by
`recurrence_models/04_prognostic_accuracy_with_prs.Rmd`; copy it into that step's working directory with
the score files.

Score files (`.profile`, `.sscore`) hold one value per participant and stay within the UK Biobank-approved
environment.

## Requirements

R packages: tidyverse, data.table, pROC, rcompanion, gt, gtExtras, caret, ResourceSelection, survival,
survminer, coxme, sandwich, patchwork, bigsnpr (LDpred2), plus the libraries loaded in the Rmd setup chunk.
PLINK 1.9 (C+T) and PLINK 2 or 1.9 (LDpred2 scoring) on the RAP. `04` and `06` need about 64 GB RAM and
40–80 GB disk.

## External resources

- LDpred2 LD reference (HapMap3, European UK Biobank, with blocks): figshare 19213299,
  <https://doi.org/10.6084/m9.figshare.19213299>
- bigsnpr / LDpred2: <https://privefl.github.io/bigsnpr/>
- PLINK 1.9 / 2: <https://www.cog-genomics.org/plink/>
- Cao et al. 2025, Nat Commun (occurrence figure layout).
