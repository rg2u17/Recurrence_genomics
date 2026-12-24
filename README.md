# Kidney Stone Disease Genomics

Code for the clinical and genomic prediction of kidney stone disease (KSD) occurrence and recurrence in UK Biobank and All of Us.

## Author

Rob Geraghty
- ORCID [0000-0002-9128-5173](https://orcid.org/0000-0002-9128-5173)

## What this repository covers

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

## Where each part runs

The analyses run in three places. Participant-level data never leave the biobank platform they belong to; only summary statistics, model bundles and aggregate results move between them.

| Environment | Folder | What runs there |
|---|---|---|
| UK Biobank Research Analysis Platform (RAP) | [`ukb/`](ukb/README.md) | Every UK Biobank analysis: phenotypes, recurrent-event models, the ML pipeline and its reporting, the occurrence GWAS, polygenic scoring and the SPARE GWAS |
| All of Us Researcher Workbench | [`aou/`](aou/README.md) | Every All of Us analysis: 16 notebooks in run order, plus `lib/` functions |
| Local machine | [`summary_stats/`](summary_stats/README.md) | Meta-analysis, PRS weights, recurrence GWAS post-processing, locus follow-up, figures and tables, from summary statistics and aggregate results only |

[`dummy_data/`](dummy_data/README.md) holds synthetic UK Biobank-shaped extracts and synthetic PRS result tables, for testing the code without access to either biobank.

Files are moved by hand:

- **From the RAP:** download with `dx download` (aggregate results only, following UK Biobank's rules on exporting results); upload to the RAP with `dx upload`.
- **From All of Us:** download from the workspace bucket (aggregate results only, counts below 20 suppressed); upload to the bucket with `gsutil cp`, as each notebook describes.

```mermaid
flowchart LR
  subgraph RAP["UK Biobank RAP"]
    U1["Phenotype and recurrence models"]
    U2["Occurrence GWAS"]
    U3["ML pipeline"]
    U4["PRS scoring, SPARE GWAS"]
    U5["ML reporting"]
  end
  subgraph LOCAL["Local machine (summary_stats/)"]
    L1["Occurrence meta-analysis"]
    L2["PRS weights"]
    L3["Recurrence GWAS, locus follow-up, reporting"]
  end
  subgraph AOU["All of Us Workbench"]
    A1["01-04 Phenotype and GWAS"]
    A2["05-16 PRS, ML validation, locus follow-up"]
  end
  U2 -- "UKB GWAS summary statistics" --> L1
  A1 -- "AoU GWAS summary statistics" --> L1
  L1 --> L2
  L2 -- "leave-AoU-out meta, weights" --> A2
  L2 -- "leave-UKB-out weights" --> U4
  U3 -- "slim model bundles" --> A2
  A1 -- "AoU EUR GWAS, LDpred2 weights" --> U4
  A2 -- "aggregate exports" --> L3
  A2 -- "aggregate validation and PRS exports" --> U5
  U1 --> U3
```

## How to run the project, step by step

The biobank and summary-statistic steps interleave, because the PRS weights are built from a meta-analysis that includes the All of Us GWAS, and the All of Us validation uses models trained in UK Biobank. Each folder README gives the exact commands, inputs and outputs of every step named here, and ends with an "Outputs passed on" section listing what to download or upload next.

### Step 1. Set up the three environments

1. **UK Biobank RAP:** create a project with access to the approved dataset, start a JupyterLab or RStudio session (instance sizes in [`ukb/README.md`](ukb/README.md), "Before you start"), clone this repository into the session and install the R packages with `Rscript ukb/rap/install_packages.R`.
2. **All of Us Workbench:** create a Controlled Tier workspace on the v9 CDR, upload the files in `aou/lib/` and the notebooks in `aou/notebooks/` to the Jupyter home folder, and set the CDR dataset in each notebook's setup cell ([`aou/README.md`](aou/README.md), "Before you start").
3. **Local machine:** clone this repository, set `KSD_WORK` in `summary_stats/config.R`, install the packages and tools, and download the third-party summary statistics and public resources ([`summary_stats/README.md`](summary_stats/README.md)).

### Step 2. Phenotypes, recurrence models and occurrence GWAS in each biobank

1. **RAP:** the grid analysis (phenotype, recurrence identification under both definitions, EAU ascertainment, recurrent-event models), the PWP sensitivity analyses and the occurrence GWAS (`ukb/` steps 1–3).
2. **RAP:** the ML pipeline for both recurrence definitions (`ukb/ml/`, steps 1–9). Download the slim model bundles (`outputs_original/models_slim/`; for the ICD-pair definition `outputs_icd_pair/models_slim_cox/`, `models_slim/` plus the Cox models of step 9) and upload them to the All of Us bucket as `models_slim_sets/<model set>/`.
3. **All of Us:** notebooks `01`–`04` (EAU risk, recurrence phenotype, SPARE recurrence GWAS, KSD occurrence GWAS).
4. **Download:** from the RAP, the UK Biobank occurrence summary statistics (`plink_wgs_ksd_no_ksd_gwas_add.txt.gz`); from All of Us, the per-chromosome occurrence GWAS results of each ancestry (`04`), the SPARE results (`03`) and the GWAS sample sizes (`lib/gwas_sample_sizes_aou.R`).

### Step 3. Meta-analysis and PRS weights (local)

1. `summary_stats/occurrence_meta/`: harmonisation, LDSC, the primary IVW-LDSC meta-analysis, MR-MEGA, sensitivity analyses and the leave-target-out metas.
2. `summary_stats/prs_weights/`: PRS-CSx and LDpred2 inputs and weights.
3. **Upload:** the leave-All-of-Us-out meta-analysis and the PRS-CSx and Cao et al. 2025 weights to the All of Us bucket; the leave-UK-Biobank-out weights to the RAP.

### Step 4. Scoring, validation and follow-up in each biobank

1. **All of Us:** notebooks `05`–`16` (PRS builds and scoring, external validation of the UK Biobank models, LDpred2 weights, split-sample SPARE PRS, UMOD and SLC30A10 follow-up). Download their aggregate exports.
2. **RAP:** upload the All of Us European occurrence GWAS and LDpred2 weights, then run the polygenic scoring (`ukb/prs/`), the PRS recurrence models (`ukb/recurrence_models/04`) and the SPARE GWAS (`ukb/spare_gwas/`).

### Step 5. Recurrence GWAS, locus follow-up, figures and tables

1. **Local:** `summary_stats/recurrence_gwas/`, `locus_followup/` and `reporting/`, from the aggregate results downloaded in step 4.
2. **RAP:** upload the All of Us validation and PRS exports into the ML working directory (`aou_results/`), then run the ML reporting scripts (`ukb/ml/reporting/`).

## Data access

No individual-level data are included. Access to the source data:

- **UK Biobank:** application 43879, via the UK Biobank Access Management System (https://www.ukbiobank.ac.uk/enable-your-research). All analyses ran on the Research Analysis Platform.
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
