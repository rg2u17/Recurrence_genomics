# Locus follow-up: shared code

Code used by both locus follow-ups (`../umod/`, `../slc30a10/`): the HyPrColoc helpers, the post hoc power of the cis-MR analyses and the generic methods flow diagram. It runs on a local machine, on aggregate results only.

## Before you start

- Complete the one-off set-up in `../../README.md`. Set `KSD_WORK` to an absolute path: the R config here takes a relative path from `locus_followup/`, while the Python and shell configs take it from `summary_stats/`.
- Run scripts from this folder. Paths come from `../config_local.R` / `.py` (the shared `summary_stats/config.*`).
- Install the patched HyPrColoc build (below) before `../umod/10_umod_hyprcoloc.R` and `../slc30a10/15_hyprcoloc_slc30a10.R`.

### HyPrColoc build

The analyses use HyPrColoc 0.0.2 (Foley et al., Nat Commun 2021; https://github.com/jrs95/hyprcoloc). The GitHub source does not compile against current RcppEigen, because a `double` is used as a matrix index in `src/align2.cpp` and `src/regional2.cpp`. The build used here casts those 11 indices to `int`, with no other change. It reproduces the package example (traits T1–T5 colocalise at rs11591147, posterior 1.00). To reproduce:
1. Clone the repository.
2. Wrap each floating-point index expression used to subscript an Eigen matrix or vector in those two files in `(int)`.
3. Install with `R CMD INSTALL`.

```bash
git clone https://github.com/jrs95/hyprcoloc
# edit hyprcoloc/src/align2.cpp and hyprcoloc/src/regional2.cpp as in item 2
R CMD INSTALL hyprcoloc
```

## Files

| File | What it does | Inputs | Outputs |
|---|---|---|---|
| `hyprcoloc_helpers.R` | HyPrColoc helpers (allele alignment, trait matrix, primary and coloc-matched clusters, stability grid, two-trait checks); sourced by `../umod/10_umod_hyprcoloc.R` and `../slc30a10/15_hyprcoloc_slc30a10.R` | – | – |
| `mr_power.R` | Post hoc power of the primary cis-MR analyses (UK Biobank LD, LD-pruned r² ≤ 0.1, IVW) | `DIR_UMOD/results/umod_cis_mr_panel_ukb*.csv`, `DIR_SLC/results/slc30a10_cis_mr_*_ukb.csv`, exposure region files and UK Biobank LD in both follow-ups | `DIR_UMOD/results/umod_mr_power.csv`, `DIR_SLC/results/slc30a10_mr_power.csv` |
| `make_locus_flow.py` | Generic methods flow diagram: layout spec and an editable PowerPoint | – | `DIR_FIGURES/locus_followup/locus_followup_spec.json`, `locus_followup_flow.pptx` |
| `make_locus_flow_figure.R` | PDF/PNG of the flow diagram from the spec | the spec above | `DIR_FIGURES/locus_followup/locus_followup_flow.{pdf,png}` |

## Steps

### Step 1. Compute the cis-MR power (`mr_power.R`)

Smallest detectable effect at 80% power for each primary exposure–outcome pair, with a cross-check from the observed standard error.
- **Inputs:** the MR steps of both follow-ups: `../umod/07_cis_mr_panel.R` via the UMOD Rmd (`../umod/` Step 8), and `../slc30a10/10_cis_mr_slc30a10.R` with `LD_SOURCE=ukb` (`../slc30a10/` Step 11).
- **Run:**
  ```bash
  cd summary_stats/locus_followup/shared && Rscript mr_power.R
  ```
- **Outputs:** `DIR_UMOD/results/umod_mr_power.csv`, `DIR_SLC/results/slc30a10_mr_power.csv`. Render the UMOD Rmd again afterwards (its power and instrument tables read the first file).

### Step 2. Draw the methods flow diagram (`make_locus_flow.py`, `make_locus_flow_figure.R`)

Generic flow diagram of the locus follow-up framework; runs at any time.
- **Inputs:** none.
- **Run:**
  ```bash
  python3 make_locus_flow.py && Rscript make_locus_flow_figure.R
  ```
- **Outputs:** `DIR_FIGURES/locus_followup/locus_followup_spec.json`, `locus_followup_flow.pptx`, `locus_followup_flow.{pdf,png}`.

## Outputs passed on

- `umod_mr_power.csv` → the UMOD Rmd (`../umod/08_rs77924615_followup.Rmd`) and `../umod/mr_instrument_summary.R`.
- `slc30a10_mr_power.csv` → `../slc30a10/18_make_slc30a10_supp_table12_integrated.R`.

## Requirements

- **R:** data.table, hyprcoloc (patched build above), ggplot2, jsonlite.
- **Python 3:** python-pptx.
