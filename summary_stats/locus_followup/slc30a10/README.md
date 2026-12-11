# SLC30A10 locus follow-up (rs4846607)

Follow-up of rs4846607 (chr1:219,919,846 G>A, GRCh38) near SLC30A10: lead variants by trait, LD partners and their predicted consequences, colocalisation with serum calcium and whole-blood manganese (coloc.abf, SuSiE + coloc.susie, HyPrColoc), cis-Mendelian randomisation, joint models of the stone and manganese signals, a GWAS Catalog competing-signal search, AlphaGenome predictions and the locus figures. Everything here runs on aggregate data.

## Paths

Run every script from this folder. Paths come from `../config_local.R` / `.py` / `.sh` (the shared `summary_stats/config.*`, with relative paths taken from `summary_stats/`). The scripts change into `DIR_SLC` (default `$KSD_WORK/slc30a10`), which holds `data_ours/` (project region files and AoU aggregate outputs), `data_public/` (public region files, LD references, cached look-ups), `results/`, `figures/` and `alphagenome/`. `15_hyprcoloc_slc30a10.R` sources `../shared/hyprcoloc_helpers.R`.

## Run order

| Step | Script | Output (below `DIR_SLC`) |
|---|---|---|
| 00 | `00_extract_region.sh` | `data_ours/occ_<cohort>.region.tsv`, `aou_spare_<ANC>.region.tsv`, `aou_spare_pooled_export.region.tsv`, `meta_occ_*.region.tsv` (rs4846607 ± 500 kb) |
| 01 | `01_kg_eur_region.sh` | `data_public/kg_eur_region.gt.tsv` (1000 Genomes 30x EUR genotypes), `eur_ids.txt`, `kg_samples.txt` |
| 02 | `02_r2_1000g_hc_eur.R` | `results/slc30a10_r2_1000g_hc_eur.csv` (r, r² with rs4846607) |
| 03 | `03_fetch_moksnes_manganese.py` | `data_public/moksnes2024/Manganese_meta.region_grch37.tsv` (the folder must exist) |
| 04 | `04_prep_manganese.py` | `data_public/manganese.region.std.tsv` (GRCh38) |
| 05 | `05_prep_ukb_ld_polyfun.py data_public/ukb_ld_polyfun` | `data_public/ukb_ld/ukb_ld_slc30a10_region.{pvar,ld.bin,afreq}` (UK Biobank LD) |
| 06 | `06_vep_ld_from_genotypes.py` | `results/slc30a10_ld_partners_vep_hc.csv` |
| 07 | `07_region_leads.py` | `results/slc30a10_region_leads.csv` |
| 08 | `08_coloc_abf_slc30a10.R` | `results/slc30a10_coloc_abf.csv` |
| 09 | `09_susie_slc30a10.R` | `results/slc30a10_susie_cs.csv`, `slc30a10_susie_kriging.csv`, `slc30a10_coloc_susie.csv` |
| 10 | `EXPOSURE={calcium,manganese} LD_SOURCE=ukb Rscript 10_cis_mr_slc30a10.R` (and the 1000G default) | `results/slc30a10_cis_mr_<exposure>_<ld>.csv`, `slc30a10_lead_wald_<exposure>.csv` |
| 11 | `[LD_SOURCE=ukb] Rscript 11_joint_two_signals.R` | `results/slc30a10_joint_two_signals[_ukb].csv` |
| 12 | `12_fetch_gwas_catalog_region.py` | `data_public/gwas_catalog_slc30a10_region/raw/*.json` |
| 13 | `13_parse_gwas_catalog_region.py` | `data_public/gwas_catalog_slc30a10_region/associations_gw.tsv` |
| 14 | `14_catalog_competing_slc30a10.R` | `results/slc30a10_gwas_catalog_assigned.csv`, `slc30a10_competing_signals.csv`, `slc30a10_conditional_joint.csv` |
| 15 | `15_hyprcoloc_slc30a10.R` | `results/slc30a10_hyprcoloc{,_grid,_pairs}.csv` |
| 16 | `16_alphagenome_slc30a10.py` | `alphagenome/` (needs `ALPHAGENOME_API_KEY` in the environment) |
| 17 | `17_make_slc30a10_figures.R` | `figures/slc30a10_figure1_locus.{pdf,png}`, `figures/slc30a10_figure2_recurrence.{pdf,png}` |
| 18 | `18_make_slc30a10_supp_table12_integrated.R` | Supplementary Table 12: `slc30a10_supp_table12_integrated.{csv,docx}` and the split tables `slc30a10_supp_table12{a,b,c,d,e,f}.docx` |
| 19 | `python3 19_make_slc30a10_supp_table12a_cohort.py` | `slc30a10_supp_table12a_cohort.docx` (Table 12a in the cohort layout, published rows only); also edits the intro of `slc30a10_supp_table12{b,c,d,e}.docx` |

The figures use the UK Biobank-LD MR and joint-model files (`*_ukb.csv`), so run steps 10 and 11 with `LD_SOURCE=ukb`. `../shared/mr_power.R` runs after steps 10 (here) and the UMOD MR panel. Step 18 reads the results of steps 07–15 (MR with both LD sources), `results/slc30a10_mr_power.csv` and the SPARE look-up below, and writes to `DIR_SLC` itself; step 19 runs after step 18.

## Inputs not produced by code in this repository

- **Project GWAS read by step 00:**
  - harmonised occurrence cohorts `DIR_META/harmonised/<cohort>.txt.gz` (`../../occurrence_meta/01_harmonise.R`);
  - the leave-AoU-out metas `DIR_META/leaveout_ldsc/aou/{all,eur}_ivw.txt.gz` (`08_leaveout_metas.R`);
  - the primary meta `DIR_META/primary/new_meta_ivw_ldsc.txt.gz`;
  - AoU SPARE per-chromosome exports `DIR_AOU_GWAS/<ANC>_SPARE/spare_chr1.txt.gz` (EUR, AFR, AMR, EAS, POOLED; `aou/notebooks/03_spare_gwas.ipynb`);
  - the pooled SPARE export (`../../recurrence_gwas/01_aou_spare_ksd_metas.R`).
- **AoU aggregate outputs of `aou/notebooks/16_slc30a10.ipynb`** in `data_ours/`:
  - `slc30a10_conditional_models_aou.csv`, `slc30a10_conditional_multi_aou.csv`;
  - `slc30a10_genotype_by_ancestry_aou.csv`;
  - `slc30a10_labs_by_genotype_aou.csv`, `slc30a10_labs_joint_aou.csv`;
  - `slc30a10_mcf_aou.csv`, `slc30a10_mcf_all_aou.csv`;
  - `slc30a10_calcium_adjusted_recurrence_aou.csv`, `slc30a10_pv_{occurrence,recurrence,labs}_aou.csv`, `slc30a10_four_model_{reclass,wald}_aou.csv`, `slc30a10_prs_model_set_reclass_aou.csv` (step 18);
  - optional in-sample AoU LD `slc30a10_ld_{eur,pooled}.{pvar,ld.bin,afreq}` (section 3). Without these, step 09 uses UK Biobank LD for the recurrence scans and flags it.
- **SPARE look-up (step 18):** `DIR_FIGURES/gwas/newma_occ_loci_in_recurrence.csv` (`SPARE_LOOKUP` in `../config_local.R`), written by `summary_stats/reporting/table_occurrence_loci_in_recurrence.R`.
- **`results/slc30a10_phewas_3snps_all.csv` (step 18):** public PheWeb results for rs4846607, rs3011 and rs6541114, one row per variant and phenotype, columns `source` (`bbj`, `finngen_r12`, `ukb_saige`, `ukb_topmed`), `snp`, `phenocode`, `pheno`, `category`, `beta_alt` (per ALT allele), `se`, `p`, `n_cases`, `n`, `n_tests`.
- **`results/slc30a10_allbyall_gene_burden.csv` (step 18):** the SLC30A10 gene-burden results of the public All of Us All by All browser (all masks, MAF cut-offs and phenotypes; column `pvalue` is read).
- **`data_public/GCST90468065.region.tsv`:** serum calcium (Loya et al. 2025, UK Biobank). This is the GWAS Catalog harmonised file sliced to chr1:219,419,846-220,419,846 with its header row (columns `chromosome … variant_id rsid rs_id n hm_coordinate_conversion hm_code`), for example `tabix -h <harmonised .h.tsv.gz> 1:219419846-220419846`.
- **`data_public/ukb_ld_polyfun/chr1_219000001_222000001.{npz,gz}`:** PolyFun UK Biobank LD matrices.
- **`data_public/ucsc_refseq_region.json`:** the UCSC REST response for the `ncbiRefSeqSelect` track, hg38 chr1:219,400,000-220,420,000: `https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqSelect;chrom=chr1;start=219400000;end=220420000`.

## Requirements

- **R:** data.table, coloc, susieR, MendelianRandomization, hyprcoloc (patched 0.0.2 build, see `../shared/`), ggplot2, patchwork, jsonlite.
- **Python 3:** pandas, numpy, scipy; alphagenome for step 16; python-docx for step 19.
- **pandoc** (`PANDOC`, default `pandoc` on the path) for step 18.
- **Command-line tools:** bcftools, curl, `gzcat`, awk.
- **Graphics:** step 17 writes PDFs through the macOS `quartz` device.

## External resources

- **Whole-blood manganese:** Moksnes et al. 2024, HUNT + MoBa + PIVUS (CC0). DataverseNO doi:10.18710/UYPCL0, file `META.zip`, read by range requests from https://dataverse.no/api/access/datafile/207184.
- **Serum calcium:** GWAS Catalog GCST90468065 (Loya et al. 2025), https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90468001-GCST90469000/GCST90468065/.
- **GWAS Catalog REST API v2:** https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=
- **PolyFun UK Biobank LD** (Weissbrod et al. 2020): https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD/chr1_219000001_222000001.{npz,gz}
- **1000 Genomes high-coverage (30x) phased panel:**
  - https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/
  - pedigree `20130606_g1k_3202_samples_ped_population.txt`
- **Ensembl REST VEP:** https://rest.ensembl.org/vep/human/region
- **UCSC Genome Browser REST API:** https://api.genome.ucsc.edu/
- **AlphaGenome API:** https://deepmind.google.com/science/alphagenome
- **GTEx portal API v2** (single-tissue eQTL values in step 18): https://gtexportal.org/api/v2/
- **PheWebs:** FinnGen R12 https://r12.finngen.fi/, UK Biobank SAIGE https://pheweb.org/UKB-SAIGE/, UK Biobank TOPMed-imputed https://pheweb.org/UKB-TOPMed/, BioBank Japan https://pheweb.jp/
- **All of Us All by All browser:** https://allbyall.researchallofus.org/
