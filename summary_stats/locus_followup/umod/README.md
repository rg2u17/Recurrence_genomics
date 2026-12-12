# UMOD locus follow-up (rs77924615)

Follow-up of rs77924615 (chr16:20,381,010 G>A, GRCh38), the UMOD-locus variant associated with kidney stone recurrence: kidney expression and annotation, cis-Mendelian randomisation (MR) with circulating and urinary uromodulin, colocalisation (coloc.abf, SuSiE + coloc.susie, HyPrColoc), conditional analysis, and the All of Us (AoU) individual-level results. Everything here runs on aggregate data, on a local machine.

## Before you start

- Complete the one-off set-up in `../../README.md`, with an absolute `KSD_WORK` (the R config here takes a relative path from `locus_followup/`, the Python and shell configs from `summary_stats/`).
- Install the patched HyPrColoc build (`../shared/README.md`).
- Run every script from this folder. Paths come from `../config_local.R` / `.py` / `.sh` (the shared `summary_stats/config.*`); the scripts change into `DIR_UMOD` (default `$KSD_WORK/umod`), which holds:
  - `data_ours/`: project region files and AoU aggregate outputs;
  - `data_public/`: public region files, LD references and cached look-ups;
  - `results/`: tables and figures written here;
  - `figures/`: the methods flow diagram.

```bash
mkdir -p "$KSD_WORK/umod/data_ours" "$KSD_WORK/umod/data_public/ukb_ld_polyfun"
```

### Inputs produced by other parts of this repository

- `DIR_META/harmonised/{ukb_wgs_eur,mvp_eur,finngen_r12,bbj_eas,aou_eur}.txt.gz`: harmonised occurrence GWAS (`summary_stats/occurrence_meta/`).
- `DIR_AOU_GWAS/{EUR,AFR,AMR,EAS}_SPARE/spare_chr16.txt.gz`: AoU per-ancestry SPARE recurrence GWAS (`aou/notebooks/03_spare_gwas.ipynb`).
- `DIR_AOU_GWAS/spare_mrmega_sumstats.txt.gz`, `DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz`: SPARE MR-MEGA and pooled SPARE exports (`summary_stats/recurrence_gwas/`).
- `data_ours/umod_*_aou.csv`, `data_ours/locus_chr16_20381010_*_aou.csv`: aggregate outputs of `aou/notebooks/15_umod.ipynb`, downloaded from the workbench.
- `DIR_FIGURES/gwas/newma_occ_loci_in_recurrence.csv` (`SPARE_LOOKUP` in `../config_local.R`): look-up of the occurrence loci in the recurrence GWAS (`summary_stats/reporting/table_occurrence_loci_in_recurrence.R`); read by Step 15.

### Prepared inputs (downloaded by hand; no script here makes them)

- `data_public/GCST90471009.region.tsv`, `GCST90129631.region.tsv`, `GCST90129632.region.tsv`: chr16:19,881,010–20,881,010 (GRCh38) slices of the GWAS Catalog harmonised summary statistics, no header row; columns 1–8 are chromosome, base_pair_location, effect_allele, other_allele, beta, standard_error, effect_allele_frequency, p_value. In GCST90471009, column 9 is the GRCh37 variant id (`16_<pos37>_<a1>_<a2>`) and column 10 the rsID; both are used for GRCh37 → GRCh38 mapping.
- `data_public/GCST90103634.region.tsv`: the same window of the eGFR GWAS, with its header row.
- Joseph et al. 2022 urinary uromodulin files `UMODmetafiltered.txt.gz` and `UMODcremetafiltered.txt.gz` (the folder passed to Step 3).
- `data_public/ukb_ld_polyfun/chr16_20000001_23000001.{npz,gz}`: PolyFun UK Biobank LD.
- `data_public/Kidney_eQTL_Meta_S686_Significant.q0.01.txt.gz` and `data_public/snATAC_Peaks_Each_CellType.tar.gz`: Liu et al. 2022 figshare files (also read by `summary_stats/recurrence_gwas/`).

```bash
cd "$KSD_WORK/umod/data_public/ukb_ld_polyfun"
for e in npz gz; do curl -O "https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD/chr16_20000001_23000001.$e"; done
```

## Steps

### Step 1. Extract the regional summary statistics (`00_extract_region.sh`)

rs77924615 ± 500 kb from the harmonised occurrence cohorts and the AoU SPARE recurrence GWAS.
- **Inputs:** the repository inputs above.
- **Run:**
  ```bash
  cd summary_stats/locus_followup/umod && bash 00_extract_region.sh
  ```
- **Outputs:** `data_ours/occ_<cohort>.region.tsv`, `data_ours/aou_spare_*.region.tsv`.

### Step 2. Fetch the 1000 Genomes EUR genotypes (`01_kg_eur_region.sh`)

1000 Genomes 30x, 525 unrelated EUR, MAF ≥ 1%, read remotely with bcftools.
- **Run:** `bash 01_kg_eur_region.sh`
- **Outputs:** `data_public/kg_eur_region.gt.tsv`, `eur_ids.txt`, `kg_samples.txt`.

### Step 3. Prepare the urinary uromodulin GWAS (`02_prep_joseph2022_uumod.R`)

- **Inputs:** the Joseph et al. 2022 files; `data_public/GCST90471009.region.tsv` (GRCh37 → GRCh38).
- **Run:** `Rscript 02_prep_joseph2022_uumod.R <dir with the Joseph 2022 files>`
- **Outputs:** `data_public/joseph2022_{uumod,uucr}.region.tsv`.

### Step 4. Build the UK Biobank LD matrix (`03_prep_ukb_ld_polyfun.py`)

- **Inputs:** `data_public/ukb_ld_polyfun/`; `data_public/GCST90471009.region.tsv`; Step 2 (allele coding check).
- **Run:** `python3 -I 03_prep_ukb_ld_polyfun.py data_public/ukb_ld_polyfun` (path relative to `DIR_UMOD`)
- **Outputs:** `data_public/ukb_ld_polyfun_region/ukb_ld_umod_region.{pvar,ld.bin,afreq}`.

### Step 5. Query the GWAS Catalog (`04_fetch_gwas_catalog_region.py`, `05_parse_gwas_catalog_region.py`)

Associations of every variant in the fine-mapping window that is in the UK Biobank LD panel, then the genome-wide significant ones for the listed traits.
- **Inputs:** Step 4.
- **Run:**
  ```bash
  python3 -I 04_fetch_gwas_catalog_region.py
  python3 -I 05_parse_gwas_catalog_region.py
  ```
- **Outputs:** `data_public/gwas_catalog_umod_region/raw/*.json`, `data_public/gwas_catalog_umod_region/associations_gw.tsv`.

### Step 6. Run the first MR and colocalisation pass (`06_umod_mr_coloc.R`)

- **Inputs:** Steps 1 and 3; the GWAS Catalog region files.
- **Run:** `Rscript 06_umod_mr_coloc.R`
- **Outputs:** `results/umod_mr_wald.csv`, `umod_coloc.csv`, `umod_region_leads.csv` (rewritten by Step 8).

### Step 7. Run the cis-MR panel with 1000 Genomes LD (`07_cis_mr_panel.R`)

1000 Genomes LD sensitivity, read by the Rmd. `07_cis_mr_panel.R` is also sourced by the Rmd (UK Biobank LD); run standalone, it evaluates the Rmd's `readers` and `ld` chunks itself.
- **Inputs:** Steps 1–3.
- **Run:**
  ```bash
  EXPOSURE=uumod Rscript 07_cis_mr_panel.R
  EXPOSURE=uucr Rscript 07_cis_mr_panel.R
  ```
- **Outputs:** `results/umod_cis_mr_panel_1000g_{uumod,uucr}.csv`.

### Step 8. Render the follow-up report (`08_rs77924615_followup.Rmd`)

All main tables and the two locus figures. The Rmd's MR power and instrument-summary tables need `results/umod_mr_power.csv` from `../shared/mr_power.R`, which reads the Rmd's MR results: render the Rmd, run `mr_power.R` (after `../slc30a10/` Step 11), then render again. The summary table is built by `mr_instrument_summary.R` (sourced by the Rmd; `results/umod_mr_instrument_summary.csv`).
- **Inputs:** Steps 1–7; the AoU aggregate outputs in `data_ours/`; the Liu et al. 2022 files.
- **Run:**
  ```bash
  Rscript -e 'rmarkdown::render("08_rs77924615_followup.Rmd")'
  (cd ../shared && Rscript mr_power.R)
  Rscript -e 'rmarkdown::render("08_rs77924615_followup.Rmd")'
  ```
- **Outputs:** all main tables in `results/`; `results/umod_figure1_locus.{pdf,png}`, `results/umod_figure2_recurrence.{pdf,png}`; `results/umod_mr_instrument_summary.csv`; caches the UCSC JSON in `data_public/`.

### Step 9. Measure promoter distances (`09_promoter_distances.py`)

- **Inputs:** `data_public/ucsc_refseq_umod.json` from Step 8; Steps 2 and 4.
- **Run:** `python3 09_promoter_distances.py`
- **Outputs:** `results/umod_promoter_distances.csv`.

### Step 10. Run HyPrColoc (`10_umod_hyprcoloc.R`)

Multi-trait colocalisation; sources `../shared/hyprcoloc_helpers.R` and the readers of `06_umod_mr_coloc.R`.
- **Inputs:** `results/umod_coloc.csv` from Step 8.
- **Run:** `Rscript 10_umod_hyprcoloc.R`
- **Outputs:** `results/umod_hyprcoloc.csv`, `umod_hyprcoloc_grid.csv`, `umod_hyprcoloc_pairs.csv`.

### Step 11. Draw the methods flow diagram (`11_make_umod_flow_figure.R`)

- **Run:** `Rscript 11_make_umod_flow_figure.R`
- **Outputs:** `figures/umod_followup_flow.{pdf,png}`.

### Step 12. Build the STROBE-MR checklist table (`12_make_strobe_docx.js`)

STROBE-MR checklist table as Word (the checklist text itself is not released).
- **Inputs:** a markdown checklist: a `# ` title line, free-text lines, then one pipe table.
- **Run:**
  ```bash
  npm install -g docx
  NODE_PATH=$(npm root -g) node 12_make_strobe_docx.js <checklist.md> <out.docx>
  ```
- **Outputs:** the docx named on the command line.

### Step 13. Write the effect-estimate tables (`13_make_umod_supp_table.R`, `14_make_umod_fig31_table.R`, `15_make_umod_susie_coloc_table.R`)

Effect estimates (published, AoU recurrence, UTI and eGFR, phenome, MR); every estimate plotted in `results/umod_figure2_recurrence`; credible sets, coloc.susie, coloc.abf and HyPrColoc. These write to `DIR_UMOD` itself.
- **Inputs:** the Rmd outputs (Step 8), `results/umod_mr_instrument_summary.csv`, Step 10 (for 15) and the SPARE look-up (for 13); pandoc and python3.
- **Run:**
  ```bash
  Rscript 13_make_umod_supp_table.R
  Rscript 14_make_umod_fig31_table.R
  Rscript 15_make_umod_susie_coloc_table.R
  ```
- **Outputs:** `umod_supp_table_effects.{csv,docx}`, `umod_fig31_effects_table.{csv,docx}`, `umod_susie_coloc_table.{csv,docx}`.

### Step 14. Merge Supplementary Table 11 (`16_make_umod_supp_table11_integrated.R`)

Merges the three tables of Step 13; recomputes no estimate. The en_GB.UTF-8 locale must be installed.
- **Inputs:** Step 13.
- **Run:** `LC_ALL=en_GB.UTF-8 Rscript 16_make_umod_supp_table11_integrated.R`
- **Outputs:** `umod_supp_table11_integrated.{csv,docx}` and the split tables `umod_supp_table11{a,b,c,d,e}.docx`.

## Outputs passed on

- `results/umod_cis_mr_panel_ukb*.csv` and the region files → `../shared/mr_power.R`.
- Supplementary Table 11 (`umod_supp_table11*.docx`) and the two locus figures are reported as they are.

## Requirements

- R: data.table, coloc, susieR, MendelianRandomization, tidyverse (ggplot2, dplyr, forcats, stringr), gt, gtExtras, patchwork, ggrepel, ggtext, scales, jsonlite, htmltools, knitr, rmarkdown; hyprcoloc (patched build described in `../shared/README.md`). The Rmd saves PDFs with the macOS `quartz` device.
- Python 3: numpy, pandas, scipy.
- bcftools and curl (Step 2); `gzcat` (Steps 1 and 3; see `../../README.md` for Linux); Node.js with the `docx` package (Step 12).
- pandoc (`PANDOC`, default `pandoc` on the path) and python3 for the Word tables (Steps 13–14).

## External resources

- GWAS Catalog studies [GCST90471009](https://www.ebi.ac.uk/gwas/studies/GCST90471009) (circulating uromodulin, UK Biobank Olink; Loya et al. 2025), [GCST90129631](https://www.ebi.ac.uk/gwas/studies/GCST90129631) and [GCST90129632](https://www.ebi.ac.uk/gwas/studies/GCST90129632) (serum uromodulin, antibody and aptamer; Li et al. 2022), [GCST90103634](https://www.ebi.ac.uk/gwas/studies/GCST90103634) (eGFRcrea; Stanzick et al. 2021); summary statistics at <https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/>.
- GWAS Catalog REST API v2: <https://www.ebi.ac.uk/gwas/rest/api/v2/associations>.
- Urinary uromodulin GWAS (Joseph et al., JASN 2022): Edinburgh DataShare, [doi:10.7488/ds/3012](https://doi.org/10.7488/ds/3012) (<https://hdl.handle.net/10283/3870>), CC BY 4.0.
- PolyFun UK Biobank LD (Weissbrod et al. 2020): <https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD/chr16_20000001_23000001.npz> and `.gz`.
- Kidney eQTL meta-analysis and kidney snATAC peaks (Liu et al., Nat Genet 2022): figshare [doi:10.6084/m9.figshare.15183495](https://doi.org/10.6084/m9.figshare.15183495), files <https://ndownloader.figshare.com/files/33957947> and <https://ndownloader.figshare.com/files/41420238>, CC BY 4.0.
- UCSC Genome Browser REST API (RefSeq Select, GeneHancer, ENCODE cCREs; hg38): <https://api.genome.ucsc.edu/>.
- 1000 Genomes high-coverage (30x) GRCh38 phased panel and pedigree: <https://www.internationalgenome.org/data-portal/data-collection/30x-grch38>, <https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/>.
