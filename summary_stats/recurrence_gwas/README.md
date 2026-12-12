# Recurrence GWAS (All of Us SPARE): meta-analyses, index-event bias, FUMA and locus annotation

Builds the All of Us (AoU) recurrence summary statistics from the per-ancestry SPARE recurrent-event GWAS exported from the workbench, corrects them for index-event (collider) bias, and annotates the suggestive loci (FUMA, colocalisation with eQTL/sQTL, gene dossier). It also builds the AoU-only KSD (occurrence) MR-MEGA. Everything here runs on aggregate summary statistics, on a local machine.

## Before you start

- Complete the one-off set-up in `../README.md`.
- Run `../occurrence_meta/` (the primary meta, and `14_fuma_results.R` for Step 6) and `../prs_weights/00_download_references.R` (the 1000 Genomes panel for Steps 2–3).
- Run every script from this folder. `config_local.R` sources `../config.R`, makes relative paths absolute (taken from `summary_stats/`), and defines:

| Variable | Default | Used for |
|---|---|---|
| `MRMEGA` | env `MRMEGA`, else `DIR_TOOLS/mrmega_src/MR-MEGA` | MR-MEGA v0.2 binary (01, 03) |
| `REF_1KG` | `DIR_RESOURCES/ref_1kg_geno/1000G_phase3_common_norel.rds` | bigsnpr 1000 Genomes phase 3 panel, from `../prs_weights/00_download_references.R` (02, 03) |
| `OCC_PRIMARY` | `DIR_META/primary/new_meta_ivw_ldsc.txt.gz` | primary occurrence meta (`../occurrence_meta/07_primary_ivw_ldsc.R`) |
| `SPARE_POOLED` | `DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz` | pooled SPARE scan (Step 1) |
| `FUMA_SPARE_S2G` | env `FUMA_SPARE_S2G`, else `DIR_FUMA/spare_dudbridge_snp2gene` | unpacked FUMA SNP2GENE job for the Dudbridge-corrected SPARE scan |

Step 1 writes below `DIR_AOU_GWAS`; Steps 2–11 work inside `DIR_RECUR`.

### Inputs not produced by code in this repository

- AoU per-ancestry GWAS exported from the workbench (`aou/notebooks/03_spare_gwas.ipynb`, `04_ksd_gwas.ipynb`), unpacked in `DIR_AOU_GWAS`, each with chromosomes 1–22 in one file under one header row (`../README.md`, Step 5):
  - `POOLED_SPARE/spare_pooled_autosomes.txt.gz`, `POOLED_TOPUP_SPARE/spare_pooled_topup_autosomes.txt.gz`, `<ANC>_SPARE/spare_<anc>_autosomes.txt.gz` (AFR, AMR, EAS, EUR);
  - `<ANC>/ksd_<anc>_autosomes.txt.gz` (AFR, AMR, EAS, EUR, SAS, MID).
- `DIR_AOU_RES/gwas_sample_sizes_aou.csv`: aggregate GWAS sample sizes exported from the workbench (stone formers per ancestry for the SPARE N).
- FUMA SNP2GENE job results for the Dudbridge-corrected scan (`GenomicRiskLoci.txt`, `snps.txt`, `genes.txt`, `IndSigSNPs.txt`, `eqtl.txt`, `gwascatalog.txt`), Step 5.
- Broadaway et al. 2024 liver eQTL meta-analysis archive `Liver_eQTL_Meta_Marginal_20240530.tar.gz` (Zenodo), in `DIR_RECUR/coloc_grhpr/external/broadaway2024/`.
- Liu et al. 2022 kidney eQTL meta-analysis, significant pairs (`Kidney_eQTL_Meta_S686_Significant.q0.01.txt.gz`, figshare), in `DIR_UMOD/data_public/`.

The UCSC hg19→hg38 chain, eQTL Catalogue slices, GWAS Catalog metabolite slices and REST responses (Ensembl, GTEx, HPA, NCBI, IMPC) are fetched by the scripts and cached.

## Steps

### Step 1. Build the AoU SPARE and KSD metas (`01_aou_spare_ksd_metas.R`)

Checks each SPARE scan's effect allele, joins the pooled and top-up scans (primary recurrence scan), runs IVW and MR-MEGA (`--pc 1`) across the per-ancestry SPARE scans, and the AoU KSD MR-MEGA across six ancestries (`--pc 2`).
- **Inputs:** the AoU GWAS exports and `gwas_sample_sizes_aou.csv` above; `MRMEGA`.
- **Run:**
  ```bash
  cd summary_stats/recurrence_gwas && Rscript 01_aou_spare_ksd_metas.R
  # CHR_ONLY=22 Rscript 01_aou_spare_ksd_metas.R    one-chromosome test into DIR_AOU_GWAS/mrmega_local_test/
  ```
- **Outputs:** `DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz` (pooled SPARE, primary recurrence scan), `spare_ivw_sumstats.txt.gz`, `spare_method_comparison_aou.csv`, `spare_loci_{pooled,ivw,mrmega}_aou.csv`, `spare_umod_lookup_aou.csv`, `spare_effect_allele_check_local.csv`; `DIR_AOU_GWAS/{spare,ksd}_mrmega_sumstats.txt.gz`; MR-MEGA inputs in `DIR_AOU_GWAS/mrmega_local/`.

### Step 2. Correct the pooled scan for index-event bias (`02_index_event_bias.R`)

Slope-Hunter and Dudbridge (Hedges-Olkin) corrections of the pooled SPARE scan against the primary occurrence meta.
- **Inputs:** Step 1; `OCC_PRIMARY` (env `IEB_OCC`); `REF_1KG`.
- **Run:** `Rscript 02_index_event_bias.R` (about 15 GB of memory at the merge; `IEB_CHR=16,22` for a test run, `IEB_OUT` for its output folder, `IEB_SE=wald` for the Wald SE).
- **Outputs:** `DIR_RECUR/spare_pooled_ieb_{slopehunter,dudbridge}.txt.gz`, `slopes.csv`, `summary.csv`, `top_adjusted.csv`, `slopehunter_clusters.png`.

### Step 3. Correct each ancestry and combine by MR-MEGA (`03_ieb_mrmega_by_ancestry.R`)

Per-ancestry corrected scans, slopes, MR-MEGA of the corrected scans.
- **Inputs:** `DIR_AOU_GWAS/mrmega_local/spare_<anc>.txt` (Step 1); `OCC_PRIMARY`; `REF_1KG`; `MRMEGA`.
- **Run:** `Rscript 03_ieb_mrmega_by_ancestry.R`
- **Outputs:** `DIR_RECUR/by_ancestry/slopes_by_ancestry.csv`, `spare_<anc>_ieb.txt`, `spare_mrmega_ieb_dudbridge.txt.gz`.

### Step 4. Write the FUMA inputs (`04_fuma_inputs.R`)

Six-column GRCh38 uploads of the Dudbridge-corrected and the uncorrected pooled scans.
- **Inputs:** Steps 1 and 2.
- **Run:** `Rscript 04_fuma_inputs.R`
- **Outputs:** `DIR_RECUR/fuma/spare_pooled_{dudbridge,uncorrected}_fuma_grch38_6col.txt.gz`. `spare_pooled_uncorrected_fuma_grch38_6col.txt.gz` (the uncorrected pooled scan) is written in the same layout; none of the downstream steps here read a FUMA job on it.

### Step 5. Submit the FUMA job (by hand)

SNP2GENE at FUMA v1.8.2 (MAGMA v1.08, GWAS Catalog e0_r2022-11-29) on `DIR_RECUR/fuma/spare_pooled_dudbridge_fuma_grch38_6col.txt.gz`. Download the results and unpack them into `FUMA_SPARE_S2G`. Settings:
- input in GRCh38, beta column `beta`;
- N = 14,906;
- lead P < 1e-5, GWAS P < 0.05, r² 0.6 / 0.1, reference panel 1000 Genomes Phase 3 ALL, MAF 0 (the file is already MAF ≥ 1%), loci merged within 250 kb;
- MHC excluded, Ensembl v102, all gene types;
- positional mapping off;
- eQTL mapping on, all eQTL datasets, significant eQTLs only;
- xQTL mapping with GTEx v10 kidney cortex eQTL and sQTL (P < 1e-3);
- chromatin-interaction mapping off;
- MAGMA on (window 5 kb, GTEx v8 tissue expression).

### Step 6. Tabulate the suggestive loci (`05_fuma_spare_dudbridge_loci.R`)

Suggestive loci table of the Dudbridge-corrected scan, with the nearest occurrence locus and Lovegrove 2025 signals.
- **Inputs:** Steps 2 and 5; the occurrence FUMA tables from `../occurrence_meta/14_fuma_results.R`; `../reference/published_ksd_signals_s4_grch38.csv`.
- **Run:** `S2G_JOB` has no default here: set it as for `14_fuma_results.R`, or set `OCC_FUMA_LOCI` to the `fuma_genomic_risk_loci.csv` path.
  ```bash
  S2G_JOB=790327 Rscript 05_fuma_spare_dudbridge_loci.R
  ```
- **Outputs:** `DIR_RECUR/fuma_spare_dudbridge_loci.csv`.

### Step 7. Build the locus and gene dossier (`06_spare_locus_dossier.R`)

Per-locus and per-gene dossiers, per-ancestry effects, GTEx heatmap. Queries Ensembl, GTEx, HPA, NCBI and IMPC; responses are cached in `locus_dossier/cache/`.
- **Inputs:** Steps 3, 5 and 6; `../reference/stone_genes_monogenic.csv`.
- **Run:** `Rscript 06_spare_locus_dossier.R`
- **Outputs:** `DIR_RECUR/locus_dossier/spare_loci_dossier.csv`, `spare_loci_by_ancestry.csv`, `spare_genes_dossier.csv`, `spare_genes_gtex_tpm.csv`, `spare_genes_gtex_heatmap.png`.

### Step 8. Colocalise the chr9 locus with GRHPR expression (`07_coloc_grhpr.R`)

chr9 locus vs GRHPR expression (eQTL Catalogue, remote tabix).
- **Inputs:** Steps 2 and 5.
- **Run:** `Rscript 07_coloc_grhpr.R`
- **Outputs:** `DIR_RECUR/coloc_grhpr/coloc_grhpr_summary.csv`, `coloc_grhpr_lead_effects.csv`, `coloc_grhpr_p12_sensitivity.csv`, `coloc_grhpr_top_eqtl_lookup.csv`, `coloc_grhpr_fuma_eqtl_direction.csv`, `coloc_grhpr_regional.png`.

### Step 9. Test the GRHPR / PH2 route (`08_coloc_grhpr_ph2.R`)

Liver eQTL meta, PH2 metabolites, kidney eQTL look-up. Downloads the UCSC hg19→hg38 chain into `coloc_grhpr/external/`, which Step 10 also uses.
- **Inputs:** Step 2; the Broadaway et al. 2024 archive; the Liu et al. 2022 kidney eQTL file in `DIR_UMOD/data_public/` (see `../locus_followup/umod/`).
- **Run:** `Rscript 08_coloc_grhpr_ph2.R` (`SKIP_LIVER=1` skips the liver part, and with it the chain download).
- **Outputs:** `DIR_RECUR/coloc_grhpr/ph2_coloc_summary.csv`, `ph2_lead_lookup.csv`, `ph2_top_variant_per_trait.csv`, `ph2_regional.png`, `kidney_grhpr_eqtl_vs_recurrence.csv`.

### Step 10. Colocalise every suggestive locus (`09_coloc_all_spare_loci.R`)

Every locus vs its candidate genes in kidney, liver, blood and gut.
- **Inputs:** Steps 2, 6 and 7; the Broadaway et al. 2024 archive and the chain from Step 9; the Liu et al. 2022 kidney eQTL file.
- **Run:** `Rscript 09_coloc_all_spare_loci.R`
- **Outputs:** `DIR_RECUR/coloc_all/coloc_all_summary.csv`, `coloc_all_best_by_locus.csv`, `kidney_liu2022_lookup.csv`, `coloc_all_pph4_heatmap.png`; caches in `coloc_all/cache/`.

### Step 11. Test splicing QTLs at the chr9 locus (`10_sqtl_coloc_zcchc7.R`)

Splicing / isoform QTL coloc at the chr9 locus.
- **Inputs:** Steps 6 and 7; the recurrence window cache `coloc_all/cache/recurrence_windows.tsv.gz` from Step 10.
- **Run:** `Rscript 10_sqtl_coloc_zcchc7.R`
- **Outputs:** `DIR_RECUR/coloc_sqtl_zcchc7/sqtl_coloc_summary.csv`, `sqtl_coloc_best_by_gene_dataset.csv`, `sqtl_lead_lookup.csv`, `sqtl_regional.png`.

## Outputs passed on

- `DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz`, `DIR_AOU_GWAS/{spare,ksd}_mrmega_sumstats.txt.gz` → `../reporting/` (figure 2, look-up tables) and `../locus_followup/` (region extracts).
- `DIR_RECUR/spare_pooled_ieb_dudbridge.txt.gz`, `DIR_RECUR/by_ancestry/spare_mrmega_ieb_dudbridge.txt.gz` → `../reporting/fig02_recurrence_manhattan.R`.

## Reference tables (`reference/`)

Public look-up values entered by hand from the NephQTL2 portal (Kidney Precision Medicine Project / HuGeAMP KPN portal, https://hugeampkpn.org; Han et al., Nat Commun 2023). No script reads them; they record the portal values beside the coloc results.
- `nephqtl2_portal_grhpr_locus.csv`: lead proxy rs12376809 of the chr9 locus against the locus genes, tubulointerstitium and glomerulus.
- `nephqtl2_portal_all_loci.csv`: each suggestive locus lead (or proxy) against every gene within 1 Mb, both compartments.

## Requirements

R with data.table, bigsnpr, SlopeHunter (1.1.0), indexevent (0.2.0), ggplot2, coloc, Rsamtools, rtracklayer, jsonlite; MR-MEGA v0.2; `gzcat` (see `../README.md` for Linux), `awk`, `tar`, `gzip`. Remote tabix access (https) for the eQTL Catalogue and GWAS Catalog steps.

## External resources

- MR-MEGA v0.2: https://genomics.ut.ee/en/tools
- 1000 Genomes phase 3 via `bigsnpr::download_1000G()`: https://privefl.github.io/bigsnpr/
- SlopeHunter: https://github.com/Osmahmoud/SlopeHunter ; indexevent: https://github.com/DudbridgeLab/indexevent
- FUMA v1.8.2: https://fuma.ctglab.nl/
- eQTL Catalogue release 7 (tabix path list https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv; files under https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/): GTEx v8 liver QTD000266, kidney cortex QTD000261, whole blood QTD000356, transverse colon QTD000231, small intestine QTD000321; Lepik 2017 blood QTD000373; TwinsUK blood QTD000549; PhLiPS hepatocyte-like cells QTD000404; exon / tx / txrevise / leafcutter datasets of the same studies.
- Broadaway et al. 2024 (AJHG; PMID 39173627) liver eQTL meta-analysis, Zenodo record 20433104.
- GWAS Catalog harmonised summary statistics (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), Schlosser et al. 2023 GCKD metabolites: GCST90265260, GCST90265259, GCST90265298, GCST90265764, GCST90265763.
- Liu et al. 2022 kidney eQTL meta-analysis (figshare doi:10.6084/m9.figshare.15183495).
- UCSC liftOver chain hg19ToHg38: https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
- Ensembl REST (https://rest.ensembl.org), GTEx portal API v2 (https://gtexportal.org/api/v2/), Human Protein Atlas (https://www.proteinatlas.org/<ENSG>.json), NCBI E-utilities (https://eutils.ncbi.nlm.nih.gov/entrez/eutils/), IMPC Solr (https://www.ebi.ac.uk/mi/impc/solr/).
- NephQTL2 portal: https://hugeampkpn.org
