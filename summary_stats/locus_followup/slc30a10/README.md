# SLC30A10 locus follow-up (rs4846607)

Follow-up of rs4846607 (chr1:219,919,846 G>A, GRCh38) near SLC30A10: lead variants by trait, LD partners and their predicted consequences, colocalisation with serum calcium and whole-blood manganese (coloc.abf, SuSiE + coloc.susie, HyPrColoc), cis-Mendelian randomisation, joint models of the stone and manganese signals, a GWAS Catalog competing-signal search, AlphaGenome predictions and the locus figures. Everything here runs on aggregate data, on a local machine.

## Before you start

- Complete the one-off set-up in `../../README.md`, with an absolute `KSD_WORK` (the R config here takes a relative path from `locus_followup/`, the Python and shell configs from `summary_stats/`).
- Install the patched HyPrColoc build (`../shared/README.md`).
- Run every script from this folder. Paths come from `../config_local.R` / `.py` / `.sh` (the shared `summary_stats/config.*`). The scripts change into `DIR_SLC` (default `$KSD_WORK/slc30a10`), which holds `data_ours/` (project region files and AoU aggregate outputs), `data_public/` (public region files, LD references, cached look-ups), `results/`, `figures/` and `alphagenome/`. `15_hyprcoloc_slc30a10.R` sources `../shared/hyprcoloc_helpers.R`.

```bash
mkdir -p "$KSD_WORK/slc30a10/data_ours" "$KSD_WORK/slc30a10/results" \
         "$KSD_WORK/slc30a10/data_public/moksnes2024" "$KSD_WORK/slc30a10/data_public/ukb_ld_polyfun"
```

### Inputs not produced by code in this repository

- **Project GWAS read by Step 1:**
  - harmonised occurrence cohorts `DIR_META/harmonised/<cohort>.txt.gz` (`../../occurrence_meta/01_harmonise.R`);
  - the leave-AoU-out metas `DIR_META/leaveout_ldsc/aou/{all,eur}_ivw.txt.gz` (`08_leaveout_metas.R`);
  - the primary meta `DIR_META/primary/new_meta_ivw_ldsc.txt.gz`;
  - AoU SPARE per-chromosome exports `DIR_AOU_GWAS/<ANC>_SPARE/spare_chr1.txt.gz` (EUR, AFR, AMR, EAS, POOLED; `aou/notebooks/03_spare_gwas.ipynb`);
  - the pooled SPARE export (`../../recurrence_gwas/01_aou_spare_ksd_metas.R`).
- **AoU aggregate outputs of `aou/notebooks/16_slc30a10.ipynb`** in `data_ours/`, downloaded from the workbench:
  - `slc30a10_conditional_models_aou.csv`, `slc30a10_conditional_multi_aou.csv`;
  - `slc30a10_genotype_by_ancestry_aou.csv`;
  - `slc30a10_labs_by_genotype_aou.csv`, `slc30a10_labs_joint_aou.csv`;
  - `slc30a10_mcf_aou.csv`, `slc30a10_mcf_all_aou.csv`;
  - `slc30a10_calcium_adjusted_recurrence_aou.csv`, `slc30a10_pv_{occurrence,recurrence,labs}_aou.csv`, `slc30a10_four_model_{reclass,wald}_aou.csv`, `slc30a10_prs_model_set_reclass_aou.csv` (Step 18);
  - optional in-sample AoU LD `slc30a10_ld_{eur,pooled}.{pvar,ld.bin,afreq}` (section 3). Without these, Step 10 uses UK Biobank LD for the recurrence scans and flags it.
- **SPARE look-up (Step 18):** `DIR_FIGURES/gwas/newma_occ_loci_in_recurrence.csv` (`SPARE_LOOKUP` in `../config_local.R`), written by `summary_stats/reporting/table_occurrence_loci_in_recurrence.R`.
- **`results/slc30a10_phewas_3snps_all.csv` (Step 18):** public PheWeb results for rs4846607, rs3011 and rs6541114, one row per variant and phenotype, columns `source` (`bbj`, `finngen_r12`, `ukb_saige`, `ukb_topmed`), `snp`, `phenocode`, `pheno`, `category`, `beta_alt` (per ALT allele), `se`, `p`, `n_cases`, `n`, `n_tests`.
- **`results/slc30a10_allbyall_gene_burden.csv` (Step 18):** the SLC30A10 gene-burden results of the public All of Us All by All browser (all masks, MAF cut-offs and phenotypes; column `pvalue` is read).
- **`data_public/GCST90468065.region.tsv`:** serum calcium (Loya et al. 2025, UK Biobank). This is the GWAS Catalog harmonised file sliced to chr1:219,419,846-220,419,846 with its header row (columns `chromosome … variant_id rsid rs_id n hm_coordinate_conversion hm_code`), for example `tabix -h <harmonised .h.tsv.gz> 1:219419846-220419846`. Needed from Step 5 on.
- **`data_public/ukb_ld_polyfun/chr1_219000001_222000001.{npz,gz}`:** PolyFun UK Biobank LD matrices.
- **`data_public/ucsc_refseq_region.json`:** the UCSC REST response for the `ncbiRefSeqSelect` track, hg38 chr1:219,400,000-220,420,000: `https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqSelect;chrom=chr1;start=219400000;end=220420000`.

```bash
cd "$KSD_WORK/slc30a10/data_public"
curl -o ucsc_refseq_region.json 'https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqSelect;chrom=chr1;start=219400000;end=220420000'
for e in npz gz; do curl -o "ukb_ld_polyfun/chr1_219000001_222000001.$e" "https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD/chr1_219000001_222000001.$e"; done
```

## Steps

From `summary_stats/locus_followup/slc30a10/`. Outputs are below `DIR_SLC`.

### Step 1. Extract the regional summary statistics (`00_extract_region.sh`)

rs4846607 ± 500 kb from the harmonised occurrence cohorts, the AoU SPARE recurrence GWAS and the occurrence metas.
- **Run:**
  ```bash
  cd summary_stats/locus_followup/slc30a10 && bash 00_extract_region.sh
  ```
- **Outputs:** `data_ours/occ_<cohort>.region.tsv`, `aou_spare_<ANC>.region.tsv`, `aou_spare_pooled_export.region.tsv`, `meta_occ_*.region.tsv`.

### Step 2. Fetch the 1000 Genomes EUR genotypes (`01_kg_eur_region.sh`)

- **Run:** `bash 01_kg_eur_region.sh`
- **Outputs:** `data_public/kg_eur_region.gt.tsv` (1000 Genomes 30x EUR genotypes), `eur_ids.txt`, `kg_samples.txt`.

### Step 3. Compute LD with rs4846607 (`02_r2_1000g_hc_eur.R`)

- **Inputs:** Step 2.
- **Run:** `Rscript 02_r2_1000g_hc_eur.R`
- **Outputs:** `results/slc30a10_r2_1000g_hc_eur.csv` (r, r² with rs4846607).

### Step 4. Fetch the manganese GWAS region (`03_fetch_moksnes_manganese.py`)

Streams the region from the remote META.zip with HTTP range requests; the output folder must exist.
- **Run:** `python3 -I 03_fetch_moksnes_manganese.py`
- **Outputs:** `data_public/moksnes2024/Manganese_meta.region_grch37.tsv`.

### Step 5. Lift the manganese GWAS to GRCh38 (`04_prep_manganese.py`)

- **Inputs:** Step 4; `data_public/GCST90468065.region.tsv`.
- **Run:** `python3 -I 04_prep_manganese.py`
- **Outputs:** `data_public/manganese.region.std.tsv` (GRCh38).

### Step 6. Build the UK Biobank LD matrix (`05_prep_ukb_ld_polyfun.py`)

- **Inputs:** `data_public/ukb_ld_polyfun/`; `data_public/GCST90468065.region.tsv`; Step 2.
- **Run:** `python3 -I 05_prep_ukb_ld_polyfun.py data_public/ukb_ld_polyfun`
- **Outputs:** `data_public/ukb_ld/ukb_ld_slc30a10_region.{pvar,ld.bin,afreq}` (UK Biobank LD).

### Step 7. Annotate the LD partners (`06_vep_ld_from_genotypes.py`)

Ensembl VEP for every variant with r² ≥ 0.2 with rs4846607.
- **Inputs:** Step 3.
- **Run:** `python3 -I 06_vep_ld_from_genotypes.py`
- **Outputs:** `results/slc30a10_ld_partners_vep_hc.csv`.

### Step 8. Find the lead variant of each trait (`07_region_leads.py`)

- **Inputs:** Step 1.
- **Run:** `python3 -I 07_region_leads.py`
- **Outputs:** `results/slc30a10_region_leads.csv`.

### Step 9. Run coloc.abf (`08_coloc_abf_slc30a10.R`)

- **Inputs:** Steps 1 and 5; `data_public/GCST90468065.region.tsv`.
- **Run:** `Rscript 08_coloc_abf_slc30a10.R`
- **Outputs:** `results/slc30a10_coloc_abf.csv`.

### Step 10. Fine-map with SuSiE (`09_susie_slc30a10.R`)

- **Inputs:** Steps 1, 5 and 6; the optional in-sample AoU LD.
- **Run:** `Rscript 09_susie_slc30a10.R`
- **Outputs:** `results/slc30a10_susie_cs.csv`, `slc30a10_susie_kriging.csv`, `slc30a10_coloc_susie.csv`.

### Step 11. Run the cis-MR panel and the joint models (`10_cis_mr_slc30a10.R`, `11_joint_two_signals.R`)

Both exposures with UK Biobank LD (used by the figures and `../shared/mr_power.R`) and with the 1000 Genomes default.
- **Inputs:** Steps 1, 2, 5 and 6.
- **Run:**
  ```bash
  for x in calcium manganese; do
    EXPOSURE=$x LD_SOURCE=ukb Rscript 10_cis_mr_slc30a10.R
    EXPOSURE=$x Rscript 10_cis_mr_slc30a10.R
  done
  LD_SOURCE=ukb Rscript 11_joint_two_signals.R
  Rscript 11_joint_two_signals.R
  ```
- **Outputs:** `results/slc30a10_cis_mr_<exposure>_<ld>.csv`, `slc30a10_lead_wald_<exposure>.csv`, `slc30a10_joint_two_signals[_ukb].csv`.

### Step 12. Query the GWAS Catalog (`12_fetch_gwas_catalog_region.py`, `13_parse_gwas_catalog_region.py`)

- **Inputs:** Step 6.
- **Run:**
  ```bash
  python3 -I 12_fetch_gwas_catalog_region.py
  python3 -I 13_parse_gwas_catalog_region.py
  ```
- **Outputs:** `data_public/gwas_catalog_slc30a10_region/raw/*.json`, `data_public/gwas_catalog_slc30a10_region/associations_gw.tsv`.

### Step 13. Search for competing signals (`14_catalog_competing_slc30a10.R`)

Re-uses the set-up of `09_susie_slc30a10.R`.
- **Inputs:** Steps 10 and 12.
- **Run:** `Rscript 14_catalog_competing_slc30a10.R`
- **Outputs:** `results/slc30a10_gwas_catalog_assigned.csv`, `slc30a10_competing_signals.csv`, `slc30a10_conditional_joint.csv`.

### Step 14. Run HyPrColoc (`15_hyprcoloc_slc30a10.R`)

- **Inputs:** Steps 1 and 5.
- **Run:** `Rscript 15_hyprcoloc_slc30a10.R`
- **Outputs:** `results/slc30a10_hyprcoloc{,_grid,_pairs}.csv`.

### Step 15. Predict variant effects with AlphaGenome (`16_alphagenome_slc30a10.py`)

Needs `ALPHAGENOME_API_KEY` in the environment and a Python environment with the `alphagenome` package.
- **Inputs:** `data_public/ucsc_refseq_region.json`.
- **Run:**
  ```bash
  export ALPHAGENOME_API_KEY=<your key>
  python 16_alphagenome_slc30a10.py
  ```
- **Outputs:** `alphagenome/`.

### Step 16. Compute the cis-MR power (`../shared/mr_power.R`)

`../shared/mr_power.R` runs after Step 11 here and the UMOD MR panel (`../umod/` Step 8).
- **Run:** `(cd ../shared && Rscript mr_power.R)`
- **Outputs:** `results/slc30a10_mr_power.csv`.

### Step 17. Draw the locus figures (`17_make_slc30a10_figures.R`)

The figures use the UK Biobank-LD MR and joint-model files (`*_ukb.csv`) from Step 11. PDFs are written through the macOS `quartz` device.
- **Inputs:** Steps 1, 5, 6 and 11; the `data_ours/` AoU outputs; `data_public/GCST90468065.region.tsv`, `data_public/ucsc_refseq_region.json`.
- **Run:** `Rscript 17_make_slc30a10_figures.R`
- **Outputs:** `figures/slc30a10_figure1_locus.{pdf,png}`, `figures/slc30a10_figure2_recurrence.{pdf,png}`.

### Step 18. Build Supplementary Table 12 (`18_make_slc30a10_supp_table12_integrated.R`)

Reads the results of Steps 8–16 (MR with both LD sources), `results/slc30a10_mr_power.csv`, the PheWeb and All by All files and the SPARE look-up, and writes to `DIR_SLC` itself.
- **Run:** `Rscript 18_make_slc30a10_supp_table12_integrated.R`
- **Outputs:** `slc30a10_supp_table12_integrated.{csv,docx}` and the split tables `slc30a10_supp_table12{a,b,c,d,e,f}.docx`.

### Step 19. Write Table 12a in the cohort layout (`19_make_slc30a10_supp_table12a_cohort.py`)

Table 12a in the cohort layout, published rows only; also edits the intro of `slc30a10_supp_table12{b,c,d,e}.docx`. Runs after Step 18.
- **Run:** `python3 19_make_slc30a10_supp_table12a_cohort.py`
- **Outputs:** `slc30a10_supp_table12a_cohort.docx`.

## Outputs passed on

- `results/slc30a10_cis_mr_*_ukb.csv` and the region files → `../shared/mr_power.R`.
- Supplementary Table 12 and the two locus figures are reported as they are.

## Requirements

- **R:** data.table, coloc, susieR, MendelianRandomization, hyprcoloc (patched 0.0.2 build, see `../shared/`), ggplot2, patchwork, jsonlite.
- **Python 3:** pandas, numpy, scipy; alphagenome for Step 15; python-docx for Step 19.
- **pandoc** (`PANDOC`, default `pandoc` on the path) for Step 18.
- **Command-line tools:** bcftools, curl, `gzcat` (see `../../README.md` for Linux), awk.
- **Graphics:** Step 17 writes PDFs through the macOS `quartz` device.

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
- **GTEx portal API v2** (single-tissue eQTL values in Step 18): https://gtexportal.org/api/v2/
- **PheWebs:** FinnGen R12 https://r12.finngen.fi/, UK Biobank SAIGE https://pheweb.org/UKB-SAIGE/, UK Biobank TOPMed-imputed https://pheweb.org/UKB-TOPMed/, BioBank Japan https://pheweb.jp/
- **All of Us All by All browser:** https://allbyall.researchallofus.org/
