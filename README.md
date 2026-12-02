# ksd-genomics

Code for clinical and genomic prediction of kidney stone disease (KSD) occurrence and recurrence in UK Biobank and All of Us

## Author: 
- Rob Geraghty 
- Newcastle University 
- ORCID [0000-0002-9128-5173](https://orcid.org/0000-0002-9128-5173)

## This Repo covers:

- **Recurrence phenotyping and clinical risk stratification:** symptomatic stone episodes, recurrence, and the European Association of Urology (EAU) risk criteria, in UK Biobank and All of Us.
- **Recurrence prediction models:** machine-learning and recurrent-event models developed in UK Biobank and validated externally in All of Us.
- **Genome-wide association:**
  - a 13-cohort, multi-ancestry meta-analysis of KSD occurrence;
  - a recurrent-event GWAS (SPARE) of stone recurrence, with index-event-bias correction;
  - a pre-specified look-up of occurrence loci in the recurrence GWAS.
- **Polygenic risk scores (C+T, LDpred2-auto, PRS-CSx):** for occurrence and recurrence, with risk groups, decision curves and comparison with published scores.
- **Locus follow-up:** UMOD rs77924615 and SLC30A10 rs4846607, using colocalisation, fine-mapping and cis-Mendelian randomisation.

## Recurrence definition

Recurrent kidney stone disease can be defined in two ways:

- **Radiologically:** a new stone on imaging. This is the most accurate measure.
- **Symptomatically:** renal colic or a stone intervention. This is the definition patients prefer, but it is affected by asymptomatic stones and by residual fragments after treatment.

Imaging is not available in UK Biobank or All of Us, so recurrence here is symptomatic, and the same definition is used in both biobanks:

- A **stone event** is an episode of renal colic or a stone intervention, ascertained from ICD-9/10, OPCS-3/4, SNOMED and Read codes.
- An event is assumed to be complete within 6 months, allowing time for spontaneous passage or definitive treatment. An intervention within 6 months of colic is treated as part of the same event.
- A **recurrence** is a stone event more than 6 months after the preceding one (Geraghty et al. 2026, *BJU Int*).

In UK Biobank, the dates of ICD-coded hospital diagnoses are assigned in two ways, the original and the ICD-pair definitions. Both are reported; see [`ukb/README.md`](ukb/README.md).

## Publications

- Geraghty RM, Lovegrove CE, Sagoo GS, Sayer JA, Howles SA. Utility of the European Association of Urology risk stratification recommendation to predict likelihood of future kidney stone events. *BJU Int* 2026. [doi:10.1111/bju.70525](https://doi.org/10.1111/bju.70525)
  - Code: `ukb/phenotype/`, `ukb/recurrence_models/`, `aou/notebooks/01`–`02`.
- *Investigation of Genetic Loci and Development of a Polygenic Risk Score for Kidney Stone Recurrence.* Manuscript in preparation.
  - Code: the GWAS, polygenic scores and locus follow-up (`aou/notebooks/03`–`05`, `08`–`13`, `15`–`16`, `summary_stats/`, `ukb/occurrence_gwas/`, `ukb/prs/`, `ukb/spare_gwas/`).
- Geraghty RM. *Development and Feasibility Evaluation of a New Standard of Care for Investigation of Patients with Kidney Stone Disease: A Multi-Omic Machine Learning Approach.* PhD thesis, Newcastle University, 2026.
  - Code: all of the above, plus the recurrence prediction models (`ukb/ml/`, `aou/notebooks/06`, `07`, `14`).

## Repository layout

| Folder | Runs in | Content |
|---|---|---|
| [`aou/`](aou/README.md) | All of Us Researcher Workbench | 16 notebooks in run order, plus `lib/` functions |
| [`ukb/`](ukb/README.md) | UK Biobank Research Analysis Platform and the analysis environment its derived files are uploaded to | phenotype, recurrence models, ML pipeline (`ml/`), occurrence GWAS, PRS scoring, SPARE GWAS |
| [`summary_stats/`](summary_stats/README.md) | Any machine | meta-analysis, PRS weights, recurrence GWAS post-processing, locus follow-up, figures and tables (summary statistics and aggregate results only) |
| [`dummy_data/`](dummy_data/README.md) | Any machine | synthetic UK Biobank-shaped extracts and synthetic PRS result tables for testing |

Each folder's README gives its run order, inputs and outputs. The biobank and summary-statistic steps interleave, because the PRS weights are built from a meta-analysis that includes the All of Us GWAS:

1. **Phenotypes, models and GWAS in each biobank:**
   - UK Biobank: phenotype, recurrence models, then the ML pipeline, whose slim model bundles are exported to All of Us; the occurrence GWAS (`ukb/occurrence_gwas/`).
   - All of Us: notebooks `01`–`04`, exporting the occurrence summary statistics.
2. **Meta-analysis and PRS weights** (`summary_stats/occurrence_meta/`, `prs_weights/`). The weights are uploaded to All of Us and to the UK Biobank RAP.
3. **Scoring and follow-up in each biobank:**
   - All of Us: notebooks `05`–`16`.
   - UK Biobank: `ukb/prs/`, `ukb/recurrence_models/04`, and the SPARE GWAS (`ukb/spare_gwas/`).
4. **Recurrence GWAS, locus follow-up, figures and tables** (`summary_stats/recurrence_gwas/`, `locus_followup/`, `reporting/`), from the aggregate results exported in step 3.

## Data access

No individual-level data are included. Access to the source data:

- **UK Biobank:** application 43879, via the UK Biobank Access Management System (https://www.ukbiobank.ac.uk/enable-your-research). Analyses ran on the Research Analysis Platform.
- **All of Us:** Controlled Tier, v9 curated data repository (CDR), via the Researcher Workbench (https://www.researchallofus.org). Exported results follow the All of Us Data and Statistics Dissemination Policy: no counts below 20.
- **Third-party GWAS summary statistics used in the meta-analysis:**

  | Source | Access |
  |---|---|
  | FinnGen R12 and R8 (`N14_CALCUKIDUR`) | https://www.finngen.fi/en/access_results |
  | BioBank Japan urolithiasis (`hum0197.v3.BBJ.Uro.v1`) | https://humandbs.dbcls.jp/en/hum0197-v3 |
  | Million Veteran Program | GWAS Catalog [GCST90476145](https://www.ebi.ac.uk/gwas/studies/GCST90476145) (EUR), [GCST90478566](https://www.ebi.ac.uk/gwas/studies/GCST90478566) (AFR), [GCST90476144](https://www.ebi.ac.uk/gwas/studies/GCST90476144) (Hispanic) |
  | China Kadoorie Biobank (N20) | on application, https://www.ckbiobank.org. CKB data, and files derived from them, may not be redistributed. |
  | Cao et al. 2025 trans-ancestry meta-analysis | Zenodo [14790324](https://zenodo.org/records/14790324) |

## Summary statistics

These will be deposited in the GWAS Catalog. Accession numbers are added here on release.

| Dataset | Accession |
|---|---|
| All of Us KSD occurrence GWAS, six genetic ancestries (MAF ≥ 1%, MAC ≥ 20) | pending |
| All of Us recurrence GWAS, SPARE, pooled across ancestries | pending |
| UK Biobank WGS KSD occurrence GWAS, European ancestry | pending |
| UK Biobank recurrence GWAS, SPARE | pending |
| 13-cohort KSD occurrence meta-analysis, IVW with LDSC correction (with MR-MEGA heterogeneity) | pending; includes China Kadoorie Biobank data, subject to its terms |

## Public resources

**Software:**
- R packages: [bigsnpr](https://privefl.github.io/bigsnpr/) (LDpred2), [SPARE](https://github.com/JasperHof/SPARE), coloc, susieR, MendelianRandomization, [hyprcoloc](https://github.com/jrs95/hyprcoloc), [SlopeHunter](https://github.com/Osmahmoud/SlopeHunter), [indexevent](https://github.com/DudbridgeLab/indexevent).
- [PRS-CSx](https://github.com/getian107/PRScsx) (commit bdf5f30).
- [MR-MEGA v0.2](https://genomics.ut.ee/en/tools).
- [PLINK 1.9/2](https://www.cog-genomics.org/plink/).
- [FUMA v1.8.2](https://fuma.ctglab.nl) with MAGMA v1.08.
- [pycox](https://github.com/havakv/pycox) (DeepSurv/DeepHit).

**Linkage disequilibrium (LD) references:**
- LDpred2 HapMap3 LD (figshare [19213299](https://doi.org/10.6084/m9.figshare.19213299));
- PRS-CSx 1000 Genomes LD panels;
- 1000 Genomes phase 3 via `bigsnpr::download_1000G()` and the [30x high-coverage release](https://www.internationalgenome.org/data-portal/data-collection/30x-grch38);
- [MAGMA](https://cncr.nl/research/magma/) 1000 Genomes EAS reference;
- PolyFun UK Biobank LD (`broad-alkesgroup-ukbb-ld` on AWS S3).

**QTL and trait GWAS for colocalisation and MR:**
- QTL data:
  - [eQTL Catalogue](https://www.ebi.ac.uk/eqtl/) release 7;
  - Liu et al. 2022 kidney eQTL (figshare [15183495](https://doi.org/10.6084/m9.figshare.15183495));
  - Broadaway et al. 2024 liver eQTL (Zenodo);
  - [NephQTL2](https://hugeampkpn.org).
- Trait GWAS:
  - Joseph et al. 2022 urinary uromodulin (Edinburgh DataShare, [doi:10.7488/ds/3012](https://doi.org/10.7488/ds/3012));
  - Moksnes et al. 2024 manganese (DataverseNO, doi:10.18710/UYPCL0);
  - GWAS Catalog GCST90471009, GCST90129631, GCST90129632, GCST90103634, GCST90468065 and the GCST902652xx/2657xx metabolite studies;
  - Lovegrove et al. 2025 published signals ([doi:10.1172/JCI186915](https://doi.org/10.1172/JCI186915)).

**Annotation:**
- Ensembl REST/VEP, UCSC REST, GTEx, Human Protein Atlas, NCBI Gene, IMPC;
- ClinVar, CADD v1.7;
- `EnsDb.Hsapiens.v86`;
- UCSC liftOver chain hg19→hg38.

## Licence and citation

Code: MIT licence (see `LICENSE`). Please cite the publications above and this repository (`CITATION.cff`).
