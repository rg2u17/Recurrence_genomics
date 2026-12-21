# Summary-statistic analyses

These analyses use GWAS summary statistics, public resources and aggregate results only; no participant-level data are read. They run on a local machine after the All of Us notebooks (`aou/`) and the UK Biobank Research Analysis Platform (RAP) steps (`ukb/`) have exported their summary statistics. Some outputs go back to All of Us and to the RAP as score weights.

| Folder | Content | Run after |
|---|---|---|
| `occurrence_meta/` | 13-cohort kidney stone occurrence meta-analysis: harmonisation, LDSC intercepts, IVW-LDSC (primary), MR-MEGA heterogeneity, sensitivity analyses, leave-target-out metas, FUMA tables, Manhattan plots | `aou/04_ksd_gwas` export; UK Biobank occurrence GWAS; third-party summary statistics |
| `prs_weights/` | PRS-CSx and LDpred2 inputs and weights from the leave-target-out metas; Cao et al. 2025 replication inputs; UK Biobank EUR PRS-CS | `occurrence_meta/` |
| `recurrence_gwas/` | All of Us SPARE recurrence meta (pooled, IVW, MR-MEGA), index-event-bias correction, FUMA, colocalisation, locus dossier | `aou/03_spare_gwas` export; `occurrence_meta/`; `prs_weights/00` |
| `locus_followup/` | UMOD rs77924615 and SLC30A10 rs4846607: regional association, LD (UK Biobank via PolyFun), colocalisation, SuSiE, HyPrColoc, cis-Mendelian randomisation; Supplementary Tables 11 (UMOD) and 12 (SLC30A10) | `occurrence_meta/`, `recurrence_gwas/`, `reporting/` (occurrence-locus look-up); aggregate exports of `aou/15_umod`, `aou/16_slc30a10` |
| `reporting/` | Figures and tables: Manhattan/Miami plots, the pre-specified look-up of occurrence loci in the recurrence GWAS, PRS forest plots, risk groups, decision curves, AUC/C-index plots, comparison tables, stone-free bias analysis figures, the EAU × PRS group figure and Tables 21–24, Supplementary Table 25 (calibration and Nagelkerke's R²), the raw recurrence figure and the SWL stone-free meta-analysis of published RCT control arms | all of the above; aggregate exports of `aou/09_prs_case_control`; prepared SWL RCT extraction tables |
| `reference/` | Small curated look-up tables (published signals, gene labels, monogenic stone genes, NephQTL2 portal look-ups) | none |
| `R/` | GWAS plotting and labelling helpers shared by `occurrence_meta/` and `reporting/` | none |

Each folder has its own README with numbered steps. This page covers the one-off set-up, the files that come in from the two biobanks, the order across folders and the files that go back.

## Before you start

### Step 1. Clone the repository and choose a working folder

```bash
git clone https://github.com/rg2u17/Recurrence_genomics.git ksd-genomics
mkdir -p /data/ksd_work          # any folder outside the repository; it holds every input and output
```

### Step 2. Set `KSD_WORK`

All inputs, intermediate files and results live under `KSD_WORK`. Set it in the environment, or edit the default in `config.R`, `config.py` and `config.sh` (keep the three the same). Use an absolute path: a relative `KSD_WORK` is resolved differently by the R, Python and shell configs, and the R scripts in `locus_followup/` then use the wrong folder (see Notes).

```bash
export KSD_WORK=/data/ksd_work
# optional: point single folders elsewhere
export KSD_SUMSTATS=/data/gwas_downloads KSD_RESOURCES=/data/references
```

| Variable | Environment override | Default folder | Content |
|---|---|---|---|
| `DIR_SUMSTATS` | `KSD_SUMSTATS` | `KSD_WORK/sumstats` | downloaded third-party GWAS |
| `DIR_AOU_GWAS` | `KSD_AOU_GWAS` | `KSD_WORK/aou_gwas` | All of Us GWAS exports |
| `DIR_UKB_GWAS` | `KSD_UKB_GWAS` | `KSD_WORK/ukb_gwas` | UK Biobank GWAS |
| `DIR_RESOURCES` | `KSD_RESOURCES` | `KSD_WORK/resources` | public references (LD panels, 1000 Genomes, eQTL files, liftOver chain) |
| `DIR_TOOLS` | `KSD_TOOLS` | `KSD_WORK/tools` | MR-MEGA, PLINK, the PRS-CSx checkout |
| `DIR_AOU_RES` | `KSD_AOU_RESULTS` | `KSD_WORK/aou_results` | aggregate results exported from All of Us |
| `DIR_UKB_RES` | `KSD_UKB_RESULTS` | `KSD_WORK/ukb_results` | aggregate results from UK Biobank |
| `DIR_FUMA` | none | `KSD_WORK/fuma` | downloaded FUMA jobs |
| `DIR_META`, `DIR_PRS`, `DIR_CAO`, `DIR_RECUR`, `DIR_UMOD`, `DIR_SLC`, `DIR_FIGURES` | none | `KSD_WORK/{meta,prs_weights,cao2025,recurrence,umod,slc30a10,figures}` | working folders of the analysis folders |

Each analysis folder works in its own subfolder of `KSD_WORK`. Run every script from the folder it is in.

### Step 3. Install packages and tools

Install the R and Python packages under Requirements (each folder README lists its own set). Put MR-MEGA, PLINK and PRS-CSx in `DIR_TOOLS` at the default locations below, or point the environment variables at them.

| Tool | Default location | Variable |
|---|---|---|
| MR-MEGA v0.2 | `DIR_TOOLS/mrmega_src/MR-MEGA` | `MRMEGA` |
| PLINK 1.9 | `DIR_TOOLS/plink19/plink` | `PLINK` |
| PRS-CSx (commit bdf5f30, with `prs_weights/prscsx_numpy24_fix.patch`) | `DIR_TOOLS/PRScsx/PRScsx.py` | `PRSCSX` |
| Python with numpy, scipy and h5py, for PRS-CSx | `DIR_TOOLS/venv/bin/python` | `PRSCSX_PYTHON` |
| pandoc | on the path | `PANDOC` |

```bash
cd "$KSD_WORK/tools"
git clone https://github.com/getian107/PRScsx && (cd PRScsx && git checkout bdf5f30 && git apply <repo>/summary_stats/prs_weights/prscsx_numpy24_fix.patch)
python3 -m venv venv && venv/bin/pip install numpy scipy h5py
```

bcftools, curl, awk, gzip, tar, openssl and `split` must be on the path. Several scripts call `gzcat`; on Linux, put a wrapper on the path (see Requirements).

### Step 4. Download third-party summary statistics and public resources

| Put in | File | Source | Used by |
|---|---|---|---|
| `DIR_SUMSTATS/` | `finngen_R12_N14_CALCUKIDUR.gz` | FinnGen R12 public results, https://www.finngen.fi/en/access_results | `occurrence_meta/` |
| `DIR_SUMSTATS/` | `finngen_R8_N14_CALCUKIDUR.gz` | FinnGen R8 public results (as above) | `prs_weights/` |
| `DIR_SUMSTATS/` | `hum0197.v3.BBJ.Uro.v1.zip` | BioBank Japan, NBDC hum0197 v3, https://humandbs.dbcls.jp/en/hum0197-v3 | `occurrence_meta/`, `prs_weights/` |
| `DIR_SUMSTATS/` | `n20.tsv` | China Kadoorie Biobank N20, decrypted, on application (https://www.ckbiobank.org); **may not be redistributed** | `occurrence_meta/`, `prs_weights/` |
| `DIR_SUMSTATS/mvp/` | `mvp_ksd_{eur,afr,his}.tsv.gz` | MVP, GWAS Catalog GCST90476145, GCST90478566, GCST90476144 | `occurrence_meta/` |
| `DIR_SUMSTATS/` | `cao2025_trans_metal_zenodo14790324.txt.gz` | Cao et al. 2025, https://zenodo.org/records/14790324 | `prs_weights/` |
| `DIR_RESOURCES/` | `hg19ToHg38.over.chain` (gunzipped) | https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz | `occurrence_meta/` |
| `DIR_RESOURCES/ref_1kg/` | `ldblk_1kg_{eur,eas,afr,amr}/`, `snpinfo_mult_1kg_hm3` | PRS-CSx LD reference panels, https://github.com/getian107/PRScsx | `occurrence_meta/`, `prs_weights/` |
| `DIR_RESOURCES/ref_1kg_eas_full/` | `g1000_eas.{bed,bim,fam}` | MAGMA auxiliary files, https://cncr.nl/research/magma/ | `prs_weights/` |
| `DIR_RESOURCES/cao2025_supplementary/` | `41467_2025_58782_MOESM4_ESM.xls` | Cao et al. 2025, Nat Commun 16:3473, Supplementary Data 2 | `occurrence_meta/`, `reporting/` |
| `DIR_RESOURCES/ref_1kg_geno/` | bigsnpr 1000 Genomes phase 3 panel | downloaded by `prs_weights/00_download_references.R` | `recurrence_gwas/` |

The locus follow-ups and the recurrence colocalisation need further public files: GWAS Catalog region slices, PolyFun UK Biobank LD, the Liu et al. 2022 kidney eQTL and Broadaway et al. 2024 liver eQTL archives, the Joseph et al. 2022 urinary uromodulin GWAS and PheWeb results. Their folder READMEs list each file and where it goes (below `DIR_RECUR`, `DIR_UMOD` or `DIR_SLC`). `reporting/stone_free_swl_sfr_meta.R` needs the prepared SWL RCT extraction tables in `KSD_SWL_RCT` (`reporting/README.md`).

### Step 5. Bring in the All of Us exports

On the All of Us Researcher Workbench, copy each file from the workspace bucket to the Jupyter home folder and download it from there. Every export is aggregate, with counts below 20 suppressed under the All of Us Data and Statistics Dissemination Policy.

```bash
# workbench terminal
BUCKET=$(wb resource resolve --id=bucket)
wb gsutil -m cp -r "$BUCKET/data/ksd_gwas/EUR" .      # one ancestry folder of the occurrence GWAS
```

| Put in | Files | From |
|---|---|---|
| `DIR_AOU_GWAS/<ANC>/` (AFR, AMR, EAS, EUR, SAS, MID) | `chr<N>_<anc>.KSD.glm.logistic.hybrid[.gz]`, chromosomes 1–22 (bucket `data/ksd_gwas/<ANC>/`) | `aou/04_ksd_gwas` |
| `DIR_AOU_GWAS/<ANC>/` | `ksd_<anc>_autosomes.txt.gz`: the same plink2 results, chromosomes 1–22 in one file with one header row | `aou/04_ksd_gwas` |
| `DIR_AOU_GWAS/POOLED_SPARE/`, `POOLED_TOPUP_SPARE/`, `<ANC>_SPARE/` (AFR, AMR, EAS, EUR) | `spare_pooled_autosomes.txt.gz`, `spare_pooled_topup_autosomes.txt.gz`, `spare_<anc>_autosomes.txt.gz`: chromosomes 1–22 in one file with one header row | `aou/03_spare_gwas` |
| `DIR_AOU_GWAS/<ANC>_SPARE/` (AFR, AMR, EAS, EUR, POOLED) | per-chromosome SPARE results `spare_chr<N>.txt[.gz]` | `aou/03_spare_gwas` |
| `DIR_AOU_RES/` | `gwas_sample_sizes_aou.csv` | `aou/lib/gwas_sample_sizes_aou.R` |
| `DIR_AOU_RES/` | `four_model_*_aou.csv`, `prs_splits_*_aou.csv`, `prs_train_selection_aou.csv`, `prs_train_weights_aou.csv` | `aou/09_prs_case_control` |
| `DIR_AOU_RES/` | `spare_split_four_model_eur.csv`, `spare_split_prs_splits_eur.csv` | `aou/13_spare_split_prs` |
| `DIR_UMOD/data_ours/` | `umod_*_aou.csv`, `locus_chr16_20381010_*_aou.csv` | `aou/15_umod` |
| `DIR_SLC/data_ours/` | `slc30a10_*_aou.csv` (and the optional in-sample LD files) | `aou/16_slc30a10` |

No released script joins the per-chromosome results into the `*_autosomes.txt.gz` files. Joining chromosomes 1–22 under one header row is enough, for example:

```bash
cd "$KSD_WORK/aou_gwas/EUR"
{ head -n 1 chr1_eur.KSD.glm.logistic.hybrid
  for c in $(seq 1 22); do tail -n +2 chr${c}_eur.KSD.glm.logistic.hybrid; done; } | gzip > ksd_eur_autosomes.txt.gz
```

`reporting/README.md` lists every `DIR_AOU_RES` file by figure and table. Without them, the PRS figures fall back to the synthetic tables in `dummy_data/nb13_sections9_10/`.

### Step 6. Bring in the UK Biobank RAP exports

The UK Biobank occurrence GWAS runs on the RAP (`ukb/occurrence_gwas/`). Download its summary statistics from the RAP project with the dx toolkit (or the project's web interface), following UK Biobank's rules on exporting results.

```bash
cd "$KSD_WORK/ukb_gwas"
dx download plink_wgs_ksd_no_ksd_gwas_add.txt.gz     # variant terms: occurrence_meta/01
dx download plink_wgs_ksd_no_ksd_gwas.txt            # every term, ~8 GB: reporting/table_spare_suggestive_loci.R
```

`DIR_UKB_RES` is reserved for aggregate UK Biobank results; no script here reads it.

## Steps

Run the folders in this order. Each folder README gives the commands.

### Step 7. Run the occurrence meta-analysis

```bash
cd summary_stats/occurrence_meta && bash run_all.sh
```

FUMA jobs are submitted by hand at three points (`occurrence_meta/README.md`).

### Step 8. Build the PRS weights

```bash
cd summary_stats/prs_weights && bash run_all.sh
```

`00_download_references.R` also downloads the LD panel used by `recurrence_gwas/`.

### Step 9. Run the recurrence GWAS meta-analyses and annotation

Run `recurrence_gwas/01`–`10` (`recurrence_gwas/README.md`), with one FUMA job by hand after `04`. Steps `08` and `09` read the Liu et al. 2022 kidney eQTL file from `DIR_UMOD/data_public/`, so download it first (`locus_followup/umod/README.md`).

### Step 10. Draw the GWAS figures and the occurrence-locus look-up

Run the GWAS part of `reporting/`: `fig02_recurrence_manhattan.R`, `table_occurrence_loci_in_recurrence.R`, `fig03_locus_miami.R`, `table_spare_suggestive_loci.R`. The look-up table is an input of both locus follow-ups.

### Step 11. Run the locus follow-ups

Run `locus_followup/umod/` and `locus_followup/slc30a10/`, with `locus_followup/shared/mr_power.R` after the MR steps of both (`locus_followup/*/README.md`).

### Step 12. Draw the PRS figures and tables

Run the PRS part of `reporting/` once the `aou/09_prs_case_control` and `aou/13_spare_split_prs` exports are in `DIR_AOU_RES`. `reporting/stone_free_swl_sfr_meta.R` comes earlier: its pooled stone-free rate is an input of `aou/09_prs_case_control` section 10i.

## Outputs passed on

### To the All of Us workspace bucket

Upload these after `prs_weights/` (Step 8) and before `aou/05_prs_ct_build`, `08_ldpred2_weights` and `09_prs_case_control`. The large meta files are also split into 90 MiB parts (`parts/` beside each file) for the workbench upload; join them again on the workbench (`cat <file>.part_* > <file>`) before copying to the bucket.

| Local file | Bucket path |
|---|---|
| `DIR_PRS/upload_aou_ldsc/newma_xaou_ldsc_ivw_38.txt.gz`, `newma_xaou_ldsc_eur_ldpred2.txt.gz` | `data/sumstats_newma/` |
| `DIR_PRS/upload_aou_ldsc_anc/newma_xaou_ldsc_{eas,afr,amr}_ldpred2.txt.gz` | `data/sumstats_newma/` |
| `DIR_PRS/upload_aou_ldsc/prscsx_newma_xaou_ldsc_meta.txt` | `data/prs_external/` |
| `DIR_PRS/upload_aou/prscsx_ukb_eur.txt`, `prscsx_cao_ckb_meta.txt` | `data/prs_external/` |
| `DIR_PRS/upload_aou_ldsc/prscsx_pop/prscsx_{newma_xaou_ldsc,cao_ckb}_<pop>.txt` | `data/prs_external/prscsx_pop/` |
| `DIR_CAO/ct_plink/cao_full_eas/nb13_ct_cao_full_p{1e-06,5e-08,1e-04}.txt` | `data/prs_external/` |
| `DIR_PRS/upload_aou/cao2025_meta_ldpred2.txt.gz` | `data/sumstats_cao/` |

```bash
# workbench terminal, after uploading the files to the Jupyter home folder
BUCKET=$(wb resource resolve --id=bucket)
wb gsutil cp newma_xaou_ldsc_*.txt.gz "$BUCKET/data/sumstats_newma/"
wb gsutil cp prscsx_newma_xaou_ldsc_meta.txt prscsx_ukb_eur.txt prscsx_cao_ckb_meta.txt nb13_ct_cao_full_p*.txt "$BUCKET/data/prs_external/"
wb gsutil cp prscsx_pop/*.txt "$BUCKET/data/prs_external/prscsx_pop/"
wb gsutil cp cao2025_meta_ldpred2.txt.gz "$BUCKET/data/sumstats_cao/"
```

Everything built with CKB may not be redistributed without CKB's permission (`occurrence_meta/README.md`, `prs_weights/README.md`).

### To the UK Biobank RAP

The leave-UK-Biobank-out files from `prs_weights/12_upload_newma_ukb.R` go to the RAP project for `ukb/prs/07_fit_ldpred2_newma_xukb_rap.R` and `08_score_newma_xukb_rap.sh`. Compare the md5 sums the script prints with those of the uploaded files.

```bash
cd "$KSD_WORK/prs_weights/upload_ukb_ldsc"
dx upload newma_xukb_ldsc_eur_ldpred2.txt.gz prscsx_newma_xukb_ldsc_meta.txt
```

### Files relayed through the local machine

These are not read by `summary_stats/` code, but move through the local machine:
- RAP → All of Us bucket: the UK Biobank occurrence GWAS `plink_wgs_ksd_no_ksd_gwas_add.txt.gz` (`data/ldpred2/`), the UK Biobank + BioBank Japan + FinnGen meta `ma_ukb_bbj_fg_38.txt.gz` (Jupyter home folder of `aou/05_prs_ct_build`) and the slim ML model bundles (`outputs_<def>/models_slim/` → `models_slim_sets/<set>/`).
- All of Us → RAP: the All of Us EUR occurrence GWAS and All of Us LDpred2 weights (`ukb/prs/`); the aggregate validation and PRS exports (`ukb/ml/reporting/`).

## Reference tables (`reference/`)

| File | Content | Source | Read by |
|---|---|---|---|
| `published_ksd_signals_s4.tsv` | independent kidney stone signals (GRCh37) | Lovegrove et al. 2025, *J Clin Invest*, Table S4 (doi:10.1172/JCI186915) | `R/gwas_manhattan.R` |
| `published_ksd_signals_s4_grch38.csv` | the same signals with GRCh38 positions | as above | `recurrence_gwas/05` |
| `locus_label_overrides.csv` | manual gene labels by lead position | curated | `R/gwas_core.R` |
| `novel_label_review_list.csv` | manual review of loci labelled novel | curated | none (record of the review) |
| `stone_genes_monogenic.csv` | genes of monogenic kidney stone disease | curated from the literature | `recurrence_gwas/06`, `reporting/table_spare_suggestive_loci.R` |
| `nephqtl2_portal_grhpr_locus.csv`, `nephqtl2_portal_all_loci.csv` | kidney tubule/glomerulus eQTL look-ups for the recurrence loci | NephQTL2, Kidney Precision Medicine portal | none (values entered by hand) |

## Requirements

- **R ≥ 4.3 packages:**
  - data.table, bigsnpr, coloc, susieR, MendelianRandomization, hyprcoloc (patched build, see `locus_followup/shared/`)
  - SlopeHunter, indexevent, CMplot, ggplot2, patchwork
  - Rsamtools, rtracklayer, GenomicRanges
  - EnsDb.Hsapiens.v86
- **Python 3 packages:** numpy, pandas, scipy, h5py; python-pptx (figures only); python-docx (`locus_followup/slc30a10/19`). Most Python scripts run with `python3 -I`, which ignores user site-packages and `PYTHON*` variables, so install the packages into the interpreter itself or into a virtual environment.
- **Tools:** MR-MEGA v0.2, PLINK 1.9 / 2, PRS-CSx (commit bdf5f30, with `prs_weights/prscsx_numpy24_fix.patch`), bcftools, pandoc.
- **macOS only:** some scripts call `gzcat` and the `quartz` PDF device. On Linux, use `zcat` and `pdf()`/`cairo_pdf()`. For `gzcat`, a wrapper on the path is enough:

```bash
mkdir -p "$HOME/bin" && printf '#!/bin/sh\nexec gzip -dc "$@"\n' > "$HOME/bin/gzcat" && chmod +x "$HOME/bin/gzcat"
export PATH="$HOME/bin:$PATH"
```

## Notes

- `config.R` makes a relative path absolute against the parent of the working folder. For scripts one level down (`occurrence_meta/`, `prs_weights/`, `recurrence_gwas/`, `reporting/`) that is `summary_stats/`. For R scripts two levels down (`locus_followup/<sub>/`) it is `locus_followup/`, while the Python and shell configs there use `summary_stats/`. An absolute `KSD_WORK` avoids the mismatch.
- FUMA job numbers: the code defaults to the job numbers of the reported analysis (`FUMA_job790327`, `FUMA_gene2func790496`, `FUMA_job790545`). `reporting/` reads `DIR_FUMA/FUMA_job790327` with no override, so save the primary IVW + LDSC SNP2GENE job under that folder name, or keep the default names throughout.
