# UMOD locus follow-up (rs77924615)

Follow-up of rs77924615 (chr16:20,381,010 G>A, GRCh38), the UMOD-locus variant associated with kidney stone recurrence: kidney expression and annotation, cis-Mendelian randomisation (MR) with circulating and urinary uromodulin, colocalisation (coloc.abf, SuSiE + coloc.susie, HyPrColoc), conditional analysis, and the All of Us (AoU) individual-level results. Everything here runs on aggregate data.

## Layout and paths

Run every script from this folder. Paths come from `../config_local.R` / `.py` / `.sh` (the shared `summary_stats/config.*` with relative paths taken from `summary_stats/`); the scripts change into `DIR_UMOD` (default `$KSD_WORK/umod`), which holds:

- `data_ours/` – project region files and AoU aggregate outputs
- `data_public/` – public region files, LD references and cached look-ups
- `results/` – tables and figures written here
- `figures/` – the methods flow diagram

`10_umod_hyprcoloc.R` sources `../shared/hyprcoloc_helpers.R`.

## Run order

| Step | Script | Output (below `DIR_UMOD`) |
|---|---|---|
| 0 | `00_extract_region.sh` | `data_ours/occ_<cohort>.region.tsv`, `data_ours/aou_spare_*.region.tsv` (rs77924615 ± 500 kb) |
| 1 | `01_kg_eur_region.sh` | `data_public/kg_eur_region.gt.tsv` (1000 Genomes 30x, 525 unrelated EUR, MAF ≥ 1%), `eur_ids.txt`, `kg_samples.txt` |
| 2 | `02_prep_joseph2022_uumod.R <dir with the Joseph 2022 files>` | `data_public/joseph2022_{uumod,uucr}.region.tsv` |
| 3 | `03_prep_ukb_ld_polyfun.py data_public/ukb_ld_polyfun` | `data_public/ukb_ld_polyfun_region/ukb_ld_umod_region.{pvar,ld.bin,afreq}` |
| 4 | `04_fetch_gwas_catalog_region.py` | `data_public/gwas_catalog_umod_region/raw/*.json` |
| 5 | `05_parse_gwas_catalog_region.py` | `data_public/gwas_catalog_umod_region/associations_gw.tsv` |
| 6 | `06_umod_mr_coloc.R` | `results/umod_mr_wald.csv`, `umod_coloc.csv`, `umod_region_leads.csv` (rewritten by step 8) |
| 7 | `EXPOSURE=uumod Rscript 07_cis_mr_panel.R`, then `EXPOSURE=uucr` | `results/umod_cis_mr_panel_1000g_{uumod,uucr}.csv` (1000 Genomes LD sensitivity, read by the Rmd) |
| 8 | `08_rs77924615_followup.Rmd` (`rmarkdown::render()` from this folder) | all main tables; `results/umod_figure1_locus.{pdf,png}`, `results/umod_figure2_recurrence.{pdf,png}`; caches the UCSC JSON in `data_public/` |
| 9 | `09_promoter_distances.py` | `results/umod_promoter_distances.csv` (needs `data_public/ucsc_refseq_umod.json` from step 8) |
| 10 | `10_umod_hyprcoloc.R` | `results/umod_hyprcoloc.csv`, `umod_hyprcoloc_grid.csv`, `umod_hyprcoloc_pairs.csv` (needs `results/umod_coloc.csv` from step 8) |
| 11 | `11_make_umod_flow_figure.R` | `figures/umod_followup_flow.{pdf,png}` |
| 12 | `12_make_strobe_docx.js <checklist.md> <out.docx>` | STROBE-MR checklist table as Word (the checklist text itself is not released) |
| 13 | `13_make_umod_supp_table.R` | `umod_supp_table_effects.{csv,docx}`: effect estimates (published, AoU recurrence, UTI and eGFR, phenome, MR) |
| 14 | `14_make_umod_fig31_table.R` | `umod_fig31_effects_table.{csv,docx}`: every estimate plotted in `results/umod_figure2_recurrence` |
| 15 | `15_make_umod_susie_coloc_table.R` | `umod_susie_coloc_table.{csv,docx}`: credible sets, coloc.susie, coloc.abf and HyPrColoc (needs step 10) |
| 16 | `LC_ALL=en_GB.UTF-8 Rscript 16_make_umod_supp_table11_integrated.R` | Supplementary Table 11: `umod_supp_table11_integrated.{csv,docx}` and the split tables `umod_supp_table11{a,b,c,d,e}.docx` (merges steps 13–15) |

`07_cis_mr_panel.R` is also sourced by the Rmd (UK Biobank LD); run standalone, it evaluates the Rmd's `readers` and `ld` chunks itself.

Steps 13–16 write to `DIR_UMOD` itself and need the Rmd outputs, `results/umod_mr_instrument_summary.csv` and the SPARE look-up below.

The Rmd's MR power and instrument-summary tables need `results/umod_mr_power.csv` from `../shared/mr_power.R`, which reads the Rmd's MR results: render the Rmd, run `mr_power.R`, then render again. The summary table is built by `mr_instrument_summary.R` (sourced by the Rmd; `results/umod_mr_instrument_summary.csv`).

## Inputs

Produced by other parts of this repository:

- `DIR_META/harmonised/{ukb_wgs_eur,mvp_eur,finngen_r12,bbj_eas,aou_eur}.txt.gz` – harmonised occurrence GWAS (`summary_stats/occurrence_meta/`).
- `DIR_AOU_GWAS/{EUR,AFR,AMR,EAS}_SPARE/spare_chr16.txt.gz` – AoU per-ancestry SPARE recurrence GWAS (`aou/notebooks/03_spare_gwas.ipynb`).
- `DIR_AOU_GWAS/spare_mrmega_sumstats.txt.gz`, `DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz` – SPARE MR-MEGA and pooled SPARE exports (`summary_stats/recurrence_gwas/`).
- `data_ours/umod_*_aou.csv`, `data_ours/locus_chr16_20381010_*_aou.csv` – aggregate outputs of `aou/notebooks/15_umod.ipynb`, downloaded from the workbench.
- `DIR_FIGURES/gwas/newma_occ_loci_in_recurrence.csv` (`SPARE_LOOKUP` in `../config_local.R`) – look-up of the occurrence loci in the recurrence GWAS (`summary_stats/reporting/table_occurrence_loci_in_recurrence.R`); read by step 13.

Prepared inputs (downloaded by hand; no script here makes them):

- `data_public/GCST90471009.region.tsv`, `GCST90129631.region.tsv`, `GCST90129632.region.tsv` – chr16:19,881,010–20,881,010 (GRCh38) slices of the GWAS Catalog harmonised summary statistics, no header row; columns 1–8 are chromosome, base_pair_location, effect_allele, other_allele, beta, standard_error, effect_allele_frequency, p_value. In GCST90471009, column 9 is the GRCh37 variant id (`16_<pos37>_<a1>_<a2>`) and column 10 the rsID; both are used for GRCh37 → GRCh38 mapping.
- `data_public/GCST90103634.region.tsv` – the same window of the eGFR GWAS, with its header row.
- Joseph et al. 2022 urinary uromodulin files `UMODmetafiltered.txt.gz` and `UMODcremetafiltered.txt.gz` (the folder passed to step 2).
- `data_public/ukb_ld_polyfun/chr16_20000001_23000001.{npz,gz}` – PolyFun UK Biobank LD.
- `data_public/Kidney_eQTL_Meta_S686_Significant.q0.01.txt.gz` and `data_public/snATAC_Peaks_Each_CellType.tar.gz` – Liu et al. 2022 figshare files (also read by `summary_stats/recurrence_gwas/`).

## Requirements

- R: data.table, coloc, susieR, MendelianRandomization, tidyverse (ggplot2, dplyr, forcats, stringr), gt, gtExtras, patchwork, ggrepel, ggtext, scales, jsonlite, htmltools, knitr, rmarkdown; hyprcoloc (patched build described in `../shared/hyprcoloc_helpers.R`). The Rmd saves PDFs with the macOS `quartz` device.
- Python 3: numpy, pandas, scipy.
- bcftools and curl (step 1); Node.js with the `docx` package (step 12).
- pandoc (`PANDOC`, default `pandoc` on the path) and python3 for the Word tables (steps 13–16).

## External resources

- GWAS Catalog studies [GCST90471009](https://www.ebi.ac.uk/gwas/studies/GCST90471009) (circulating uromodulin, UK Biobank Olink; Loya et al. 2025), [GCST90129631](https://www.ebi.ac.uk/gwas/studies/GCST90129631) and [GCST90129632](https://www.ebi.ac.uk/gwas/studies/GCST90129632) (serum uromodulin, antibody and aptamer; Li et al. 2022), [GCST90103634](https://www.ebi.ac.uk/gwas/studies/GCST90103634) (eGFRcrea; Stanzick et al. 2021); summary statistics at <https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/>.
- GWAS Catalog REST API v2: <https://www.ebi.ac.uk/gwas/rest/api/v2/associations>.
- Urinary uromodulin GWAS (Joseph et al., JASN 2022): Edinburgh DataShare, [doi:10.7488/ds/3012](https://doi.org/10.7488/ds/3012) (<https://hdl.handle.net/10283/3870>), CC BY 4.0.
- PolyFun UK Biobank LD (Weissbrod et al. 2020): <https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD/chr16_20000001_23000001.npz> and `.gz`.
- Kidney eQTL meta-analysis and kidney snATAC peaks (Liu et al., Nat Genet 2022): figshare [doi:10.6084/m9.figshare.15183495](https://doi.org/10.6084/m9.figshare.15183495), files <https://ndownloader.figshare.com/files/33957947> and <https://ndownloader.figshare.com/files/41420238>, CC BY 4.0.
- UCSC Genome Browser REST API (RefSeq Select, GeneHancer, ENCODE cCREs; hg38): <https://api.genome.ucsc.edu/>.
- 1000 Genomes high-coverage (30x) GRCh38 phased panel and pedigree: <https://www.internationalgenome.org/data-portal/data-collection/30x-grch38>, <https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/>.
