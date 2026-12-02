# Occurrence meta-analysis

A 13-cohort meta-analysis of kidney stone occurrence on GWAS summary statistics: FinnGen R12, UK Biobank WGS, BioBank Japan, China Kadoorie Biobank, All of Us (six ancestries) and the Million Veteran Program (three populations). All positions are GRCh38.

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

## Running

Run every script from this folder. `config_local.R` / `config_local.sh` read the shared `../config.R` / `../config.sh` and make the paths absolute; a relative `KSD_WORK` is taken from `summary_stats/`. Scripts work inside `DIR_META`, which holds `harmonised/`, `ldsc/`, `mrmega/`, `ivw/`, `ldsc_gc/`, `primary/`, `leaveout/`, `leaveout_ldsc/`, `sensitivity/`, `fuma/` and `plots/`.

`bash run_all.sh` runs the steps in order. FUMA jobs are submitted by hand at the marked points (input build GRCh38). Results are saved as `DIR_FUMA/FUMA_job<ID>` (SNP2GENE) and `DIR_FUMA/FUMA_gene2func<ID>` (GENE2FUNC). The job numbers are set by environment variables (`IVW_JOB`, `G2F_JOB`, `MRMEGA_JOB`; see `run_all.sh`). The hand relabels in `13_manhattan_fuma_style.R` refer to the locus numbers of two earlier FUMA jobs of this meta (`FUMA_job783288`, the 12-cohort MR-MEGA; `FUMA_job786559`, the 12-cohort IVW), so those folders are needed too.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_harmonise.R` | Each cohort to MR-MEGA format, GRCh38 (BBJ and CKB lifted over), MAF ≥ 1%; rsID map from FinnGen |
| 2 | `02_ld_scores_1kg.py` | HapMap3 LD scores per ancestry from the PRS-CSx 1000G LD blocks |
| 3 | `03_ldsc_intercepts.R` | LDSC intercept per cohort (bigsnpr `snp_ldsc`) |
| 4 | `04_mrmega_lambda_gc.sh` | S3: MR-MEGA, `--gc --gco --pc 3` |
| 5 | `05_ivw_lambda_gc.R` | S1: IVW with lambda GC; FUMA file and summary for S3 |
| 6 | `06_meta_ldsc_gc.R` | LDSC-corrected inputs; S2: MR-MEGA without GC; IVW; comparison |
| 7 | `07_primary_ivw_ldsc.R` | Primary IVW + LDSC, loci (500 kb), FUMA input |
| 8 | `08_leaveout_metas.R` | Leave-AoU-out and leave-UKB-out IVW (`GC=ldsc`; `GC=lambda` for the leave-AoU-out MR-MEGA) |
| 9 | `09_sensitivity_occurrence.R` | Primary loci across S1–S5 |
| 10 | `10_manhattan_primary.R` | Manhattan and QQ plots (CMplot) |
| 11 | `11_loci_table.R` | Supplementary loci table, per-cohort results, dictionary |
| 12 | `12_ivw_vs_mrmega_scatter.R` | IVW vs MR-MEGA p-values (`IVW_MODE=percohort`, then `final`) |
| 13 | `13_manhattan_fuma_style.R` | FUMA-labelled Manhattan with QQ and IVW-vs-MR-MEGA insets |
| 14 | `14_fuma_results.R` | Tables from the FUMA SNP2GENE and GENE2FUNC jobs |
| 15 | `15_magma_genesets_table.R` | MAGMA gene-set table (Word) |
| 16 | `16_fuma_loci_table.R` | Loci table of the labelled FUMA loci (Word) |
| 17 | `17_fuma_mrmega_ldsc.R` | FUMA input for S2 |
| 18 | `18_mrmega_fuma_loci_het.R` | Heterogeneity at the S2 FUMA loci |
| 19 | `19_mrmega_het_table.R` | Heterogeneity table (Word) |
| 20 | `20_mrmega_leaveout_aou.sh` | Leave-AoU-out MR-MEGA, `--gc --gco --pc 2` |
| 21 | `21_fuma_leaveout_aou.R` | FUMA input for the leave-AoU-out MR-MEGA |

`R/report_helpers.R` sets the paths and figure settings that 11 and 13 share and loads the GWAS helpers in `summary_stats/R/` (also used by `reporting/`): nearest-gene lookup, published-locus lists, FUMA locus placement, the labelled Manhattan and the label lists.

## Prepared inputs

| Location | Content | Source |
|---|---|---|
| `DIR_SUMSTATS/finngen_R12_N14_CALCUKIDUR.gz` | FinnGen R12, endpoint N14_CALCUKIDUR | FinnGen public results, https://www.finngen.fi/en/access_results |
| `DIR_SUMSTATS/hum0197.v3.BBJ.Uro.v1.zip` | BioBank Japan urolithiasis (GRCh37) | NBDC Human Database hum0197 v3, https://humandbs.dbcls.jp/en/hum0197-v3 |
| `DIR_SUMSTATS/n20.tsv` | China Kadoorie Biobank N20 (GRCh37, decrypted) | CKB, on application (https://www.ckbiobank.org); **may not be redistributed** |
| `DIR_SUMSTATS/mvp/mvp_ksd_{eur,afr,his}.tsv.gz` | MVP calculus of kidney, EUR / AFR / HIS | GWAS Catalog GCST90476145, GCST90478566, GCST90476144 (https://www.ebi.ac.uk/gwas/studies/) |
| `DIR_UKB_GWAS/plink_wgs_ksd_no_ksd_gwas_add.txt.gz` | UK Biobank WGS GWAS (plink2 `--glm`) | `ukb/occurrence_gwas/` |
| `DIR_AOU_GWAS/<ANC>/chr<N>_<anc>.KSD.glm.logistic.hybrid[.gz]` | All of Us GWAS per ancestry | `aou/notebooks/04_ksd_gwas` |
| `DIR_RESOURCES/hg19ToHg38.over.chain` | liftOver chain | https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz (gunzipped) |
| `DIR_RESOURCES/ref_1kg/ldblk_1kg_{eur,eas,afr,amr}/` | PRS-CSx 1000 Genomes LD blocks | https://github.com/getian107/PRScsx (LD reference panels) |
| `DIR_RESOURCES/cao2025_supplementary/41467_2025_58782_MOESM4_ESM.xls` | Cao et al. 2025, Supplementary Data 2 | Nat Commun 16:3473 (2025), supplementary information |
| `DIR_FUMA/FUMA_job<ID>/`, `FUMA_gene2func<ID>/` | FUMA results (unzipped) | https://fuma.ctglab.nl (v1.8.2) |
| `reference/published_ksd_signals_s4.tsv` | Independent signals of the UKB + FinnGen meta (GRCh37) | Lovegrove et al. 2025, J Clin Invest 135:e186915, Table S4 (https://doi.org/10.1172/JCI186915) |
| `reference/published_ksd_signals_s4_grch38.csv` | The same signals with GRCh38 positions | as above; used by `../recurrence_gwas/` |
| `reference/locus_label_overrides.csv` | Manual gene labels by lead position (CHR, BP, label) | hand-curated |
| `reference/novel_label_review_list.csv` | Manual review of new novel labels | hand-curated; used by `../reporting/` |

FinnGen, MVP and the published supplementary tables are public. Anything derived from the CKB file (the harmonised CKB input, every meta-analysis output that includes CKB, and the PRS weights built from them) may not be redistributed without CKB's permission.

## Requirements

- R with `data.table`, `bigsnpr`, `rtracklayer`, `GenomicRanges`, `CMplot`, `ggplot2`, `patchwork`, `hexbin`, `scales`, `readxl`, `EnsDb.Hsapiens.v86` and `ensembldb` (nearest genes); `ragg` optional.
- Python 3 with `numpy` and `h5py` (step 2).
- MR-MEGA v0.2 (https://genomics.ut.ee/en/tools): `MRMEGA` environment variable, default `DIR_TOOLS/mrmega_src/MR-MEGA`. The macOS build returns NaN p-values for large χ², so p is recomputed from χ² and df throughout.
- pandoc (`PANDOC`, default `pandoc` on the path) and python3 for the Word tables.
- FUMA v1.8.2 (web).
