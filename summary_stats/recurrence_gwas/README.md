# Recurrence GWAS (All of Us SPARE): meta-analyses, index-event bias, FUMA and locus annotation

Builds the All of Us (AoU) recurrence summary statistics from the per-ancestry SPARE recurrent-event GWAS exported from the workbench, corrects them for index-event (collider) bias, and annotates the suggestive loci (FUMA, colocalisation with eQTL/sQTL, gene dossier). It also builds the AoU-only KSD (occurrence) MR-MEGA. Everything here runs on aggregate summary statistics.

## Paths

Run every script from this folder. `config_local.R` sources `../config.R`, makes relative paths absolute (taken from `summary_stats/`), and defines:

| Variable | Default | Used for |
|---|---|---|
| `MRMEGA` | env `MRMEGA`, else `DIR_TOOLS/mrmega_src/MR-MEGA` | MR-MEGA v0.2 binary (01, 02, 04) |
| `REF_1KG` | `DIR_RESOURCES/ref_1kg_geno/1000G_phase3_common_norel.rds` | bigsnpr 1000 Genomes phase 3 panel, from `../prs_weights/00_download_references.R` (03, 04) |
| `OCC_PRIMARY` | `DIR_META/primary/new_meta_ivw_ldsc.txt.gz` | primary occurrence meta (`../occurrence_meta/07_primary_ivw_ldsc.R`) |
| `SPARE_POOLED` | `DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz` | pooled SPARE scan (step 01) |
| `FUMA_SPARE_S2G` | env `FUMA_SPARE_S2G`, else `DIR_FUMA/spare_dudbridge_snp2gene` | unpacked FUMA SNP2GENE job for the Dudbridge-corrected SPARE scan |

Steps 01–02 write below `DIR_AOU_GWAS`; steps 02–11 work inside `DIR_RECUR`.

## Run order

| Step | Script | Main outputs |
|---|---|---|
| 01 | `01_aou_spare_ksd_metas.R` | `DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz` (pooled SPARE, primary recurrence scan), `spare_ivw_sumstats.txt.gz`, `spare_method_comparison_aou.csv`, `spare_loci_{pooled,ivw,mrmega}_aou.csv`, `spare_umod_lookup_aou.csv`, `spare_effect_allele_check_local.csv`; `DIR_AOU_GWAS/{spare,ksd}_mrmega_sumstats.txt.gz`; MR-MEGA inputs in `DIR_AOU_GWAS/mrmega_local/` |
| 02 | `01_aou_spare_ksd_metas.R` | `DIR_AOU_GWAS/ksd_mrmega_sumstats.txt.gz` (AoU KSD MR-MEGA, `--pc 2`) on its own, from the step-01 inputs |
| 03 | `02_index_event_bias.R` | `spare_pooled_ieb_{slopehunter,dudbridge}.txt.gz`, `slopes.csv`, `summary.csv`, `top_adjusted.csv`, `slopehunter_clusters.png` |
| 04 | `03_ieb_mrmega_by_ancestry.R` | `by_ancestry/`: per-ancestry corrected scans, slopes, MR-MEGA of the corrected scans |
| 05 | `04_fuma_inputs.R` | `fuma/spare_pooled_{dudbridge,uncorrected}_fuma_grch38_6col.txt.gz` |
| — | FUMA (by hand) | SNP2GENE job for the Dudbridge-corrected SPARE scan (below) |
| 06 | `05_fuma_spare_dudbridge_loci.R` | `fuma_spare_dudbridge_loci.csv` (suggestive loci table) |
| 07 | `06_spare_locus_dossier.R` | `locus_dossier/`: per-locus and per-gene dossiers, per-ancestry effects, GTEx heatmap |
| 08 | `07_coloc_grhpr.R` | `coloc_grhpr/`: chr9 locus vs GRHPR expression (eQTL Catalogue) |
| 09 | `08_coloc_grhpr_ph2.R` | `coloc_grhpr/`: liver eQTL meta, PH2 metabolites, kidney eQTL look-up |
| 10 | `09_coloc_all_spare_loci.R` | `coloc_all/`: every locus vs its candidate genes in kidney, liver, blood and gut |
| 11 | `10_sqtl_coloc_zcchc7.R` | `coloc_sqtl_zcchc7/`: splicing / isoform QTL coloc at the chr9 locus |

Step 05 also needs the occurrence FUMA tables from `../occurrence_meta/14_fuma_results.R` (set `S2G_JOB` as for that script, or `OCC_FUMA_LOCI` to the `fuma_genomic_risk_loci.csv` path) and `../reference/published_ksd_signals_s4_grch38.csv`. Step 06 reads `../reference/stone_genes_monogenic.csv`. Steps 08 and 10 read the Liu 2022 kidney eQTL file from the UMOD follow-up (`DIR_UMOD/data_public/`, see `../locus_followup/umod/`).

## FUMA

Jobs are submitted by hand at FUMA v1.8.2 (MAGMA v1.08, GWAS Catalog e0_r2022-11-29). Download each job's results and unpack them into the folder given above.

**SNP2GENE job for the Dudbridge-corrected SPARE scan.** Input `DIR_RECUR/fuma/spare_pooled_dudbridge_fuma_grch38_6col.txt.gz`. Settings:
- input in GRCh38, beta column `beta`;
- N = 14,906;
- lead P < 1e-5, GWAS P < 0.05, r² 0.6 / 0.1, reference panel 1000 Genomes Phase 3 ALL, MAF 0 (the file is already MAF ≥ 1%), loci merged within 250 kb;
- MHC excluded, Ensembl v102, all gene types;
- positional mapping off;
- eQTL mapping on, all eQTL datasets, significant eQTLs only;
- xQTL mapping with GTEx v10 kidney cortex eQTL and sQTL (P < 1e-3);
- chromatin-interaction mapping off;
- MAGMA on (window 5 kb, GTEx v8 tissue expression).

`spare_pooled_uncorrected_fuma_grch38_6col.txt.gz` (the uncorrected pooled scan) is written in the same layout; none of the downstream steps here read a FUMA job on it.

## Inputs not produced by code in this repository

- AoU per-ancestry GWAS exported from the workbench (`aou/notebooks/03_spare_gwas.ipynb`, `04_ksd_gwas.ipynb`), unpacked in `DIR_AOU_GWAS`:
  - `POOLED_SPARE/spare_pooled_autosomes.txt.gz`, `POOLED_TOPUP_SPARE/spare_pooled_topup_autosomes.txt.gz`, `<ANC>_SPARE/spare_<anc>_autosomes.txt.gz` (AFR, AMR, EAS, EUR);
  - `<ANC>/ksd_<anc>_autosomes.txt.gz` (AFR, AMR, EAS, EUR, SAS, MID).
- `DIR_AOU_RES/gwas_sample_sizes_aou.csv`: aggregate GWAS sample sizes exported from the workbench (stone formers per ancestry for the SPARE N).
- FUMA SNP2GENE job results for the Dudbridge-corrected scan (`GenomicRiskLoci.txt`, `snps.txt`, `genes.txt`, `IndSigSNPs.txt`, `eqtl.txt`, `gwascatalog.txt`).
- Broadaway et al. 2024 liver eQTL meta-analysis archive `Liver_eQTL_Meta_Marginal_20240530.tar.gz` (Zenodo), in `DIR_RECUR/coloc_grhpr/external/broadaway2024/`.
- Liu et al. 2022 kidney eQTL meta-analysis, significant pairs (`Kidney_eQTL_Meta_S686_Significant.q0.01.txt.gz`, figshare), in `DIR_UMOD/data_public/`.

The UCSC hg19→hg38 chain, eQTL Catalogue slices, GWAS Catalog metabolite slices and REST responses (Ensembl, GTEx, HPA, NCBI, IMPC) are fetched by the scripts and cached.

## Reference tables (`reference/`)

Public look-up values entered by hand from the NephQTL2 portal (Kidney Precision Medicine Project / HuGeAMP KPN portal, https://hugeampkpn.org; Han et al., Nat Commun 2023). They are read by the reporting code, not by the scripts here.
- `nephqtl2_portal_grhpr_locus.csv`: lead proxy rs12376809 of the chr9 locus against the locus genes, tubulointerstitium and glomerulus.
- `nephqtl2_portal_all_loci.csv`: each suggestive locus lead (or proxy) against every gene within 1 Mb, both compartments.

## Requirements

R with data.table, bigsnpr, SlopeHunter (1.1.0), indexevent (0.2.0), ggplot2, coloc, Rsamtools, rtracklayer, jsonlite; MR-MEGA v0.2; `gzcat`, `awk`, `tar`, `gzip`. Remote tabix access (https) for the eQTL Catalogue and GWAS Catalog steps.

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
