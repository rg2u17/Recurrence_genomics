# Summary-statistic analyses

These analyses run on GWAS summary statistics and aggregate results only, with no participant-level data. Run them locally after the All of Us and UK Biobank steps have exported their summary statistics.

| Folder | Content | Run after |
|---|---|---|
| `occurrence_meta/` | 13-cohort kidney stone occurrence meta-analysis: harmonisation, LDSC intercepts, IVW-LDSC (primary), MR-MEGA heterogeneity, sensitivity analyses, leave-target-out metas, FUMA tables, Manhattan plots | `aou/04_ksd_gwas` export; third-party summary statistics |
| `prs_weights/` | PRS-CSx and LDpred2 inputs and weights from the leave-target-out metas; Cao et al. 2025 replication inputs; UK Biobank EUR PRS-CS | `occurrence_meta/` |
| `recurrence_gwas/` | All of Us SPARE recurrence meta (pooled, IVW, MR-MEGA), index-event-bias correction, FUMA, colocalisation, locus dossier | `aou/03_spare_gwas` export; `occurrence_meta/` |
| `locus_followup/` | UMOD rs77924615 and SLC30A10 rs4846607: regional association, LD (UK Biobank via PolyFun), colocalisation, SuSiE, HyPrColoc, cis-Mendelian randomisation; Supplementary Tables 11 (UMOD) and 12 (SLC30A10) | `occurrence_meta/`, `recurrence_gwas/`, `reporting/` (occurrence-locus look-up); aggregate exports of `aou/15_umod`, `aou/16_slc30a10` |
| `reporting/` | Figures and tables: Manhattan/Miami plots, the pre-specified look-up of occurrence loci in the recurrence GWAS, PRS forest plots, risk groups, decision curves, AUC/C-index plots, comparison tables, stone-free bias analysis figure and the SWL stone-free meta-analysis of published RCT control arms | all of the above; aggregate exports of `aou/09_prs_case_control`; prepared SWL RCT extraction tables |
| `reference/` | Small curated look-up tables (published signals, gene labels, monogenic stone genes, NephQTL2 portal look-ups) | none |
| `R/` | GWAS plotting and labelling helpers shared by `occurrence_meta/` and `reporting/` | none |

## Paths

Set `KSD_WORK` (and optionally the other variables) in `config.R` / `config.py` / `config.sh`, or in the environment.

All inputs, intermediate files and results live under `KSD_WORK`:

| Variable | Folder |
|---|---|
| `DIR_SUMSTATS` | downloaded third-party GWAS |
| `DIR_AOU_GWAS` | All of Us GWAS exports |
| `DIR_UKB_GWAS` | UK Biobank GWAS |
| `DIR_RESOURCES` | public references (LD panels, 1000 Genomes, eQTL files, liftOver chain) |
| `DIR_TOOLS` | MR-MEGA, PLINK, the PRS-CSx checkout |
| `DIR_FUMA` | downloaded FUMA jobs |
| `DIR_AOU_RES` / `DIR_UKB_RES` | aggregate results exported from the two biobanks |

Each folder works in its own subfolder of `KSD_WORK`. Run scripts from the folder they are in; a relative `KSD_WORK` is taken from `summary_stats/`.

## Reference tables (`reference/`)

| File | Content | Source |
|---|---|---|
| `published_ksd_signals_s4.tsv` | independent kidney stone signals (GRCh37) | Lovegrove et al. 2025, *J Clin Invest*, Table S4 (doi:10.1172/JCI186915) |
| `published_ksd_signals_s4_grch38.csv` | the same signals with GRCh38 positions | as above |
| `locus_label_overrides.csv` | manual gene labels by lead position | curated |
| `novel_label_review_list.csv` | manual review of loci labelled novel | curated |
| `stone_genes_monogenic.csv` | genes of monogenic kidney stone disease | curated from the literature |
| `nephqtl2_portal_grhpr_locus.csv`, `nephqtl2_portal_all_loci.csv` | kidney tubule/glomerulus eQTL look-ups for the recurrence loci | NephQTL2, Kidney Precision Medicine portal |

## Requirements

- **R ≥ 4.3 packages:**
  - data.table, bigsnpr, coloc, susieR, MendelianRandomization, hyprcoloc (patched build, see `locus_followup/shared/`)
  - SlopeHunter, indexevent, CMplot, ggplot2, patchwork
  - Rsamtools, rtracklayer, GenomicRanges
  - EnsDb.Hsapiens.v86
- **Python 3 packages:** numpy, pandas, scipy, h5py; python-pptx (figures only); python-docx (`locus_followup/slc30a10/19`).
- **Tools:** MR-MEGA v0.2, PLINK 1.9 / 2, PRS-CSx (commit bdf5f30, with `prs_weights/prscsx_numpy24_fix.patch`), bcftools, pandoc.
- **macOS only:** some scripts call `gzcat` and the `quartz` PDF device. On Linux, use `zcat` and `pdf()`/`cairo_pdf()`.
