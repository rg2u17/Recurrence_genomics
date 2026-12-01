# Locus follow-up: shared code

Code used by both locus follow-ups (`../umod/`, `../slc30a10/`). Run scripts from this folder; paths come from `../config_local.R` / `.py` (the shared `summary_stats/config.*`, relative paths taken from `summary_stats/`).

| File | What it does | Inputs | Outputs |
|---|---|---|---|
| `hyprcoloc_helpers.R` | HyPrColoc helpers (allele alignment, trait matrix, primary and coloc-matched clusters, stability grid, two-trait checks); sourced by `../umod/10_umod_hyprcoloc.R` and `../slc30a10/15_hyprcoloc_slc30a10.R` | – | – |
| `mr_power.R` | Post hoc power of the primary cis-MR analyses (UK Biobank LD, LD-pruned r² ≤ 0.1, IVW) | `DIR_UMOD/results/umod_cis_mr_panel_ukb*.csv`, `DIR_SLC/results/slc30a10_cis_mr_*_ukb.csv`, exposure region files and UK Biobank LD in both follow-ups | `DIR_UMOD/results/umod_mr_power.csv`, `DIR_SLC/results/slc30a10_mr_power.csv` |
| `make_locus_flow.py` | Generic methods flow diagram: layout spec and an editable PowerPoint | – | `DIR_FIGURES/locus_followup/locus_followup_spec.json`, `locus_followup_flow.pptx` |
| `make_locus_flow_figure.R` | PDF/PNG of the flow diagram from the spec | the spec above | `DIR_FIGURES/locus_followup/locus_followup_flow.{pdf,png}` |

Run order: `mr_power.R` after the MR steps of both follow-ups (`../umod/07_cis_mr_panel.R` via the UMOD Rmd, `../slc30a10/10_cis_mr_slc30a10.R` with `LD_SOURCE=ukb`); `python3 make_locus_flow.py && Rscript make_locus_flow_figure.R` at any time.

## HyPrColoc build

The analyses use HyPrColoc 0.0.2 (Foley et al., Nat Commun 2021; https://github.com/jrs95/hyprcoloc). The GitHub source does not compile against current RcppEigen, because a `double` is used as a matrix index in `src/align2.cpp` and `src/regional2.cpp`. The build used here casts those 11 indices to `int`, with no other change. It reproduces the package example (traits T1–T5 colocalise at rs11591147, posterior 1.00). To reproduce:
1. Clone the repository.
2. Wrap each floating-point index expression used to subscript an Eigen matrix or vector in those two files in `(int)`.
3. Install with `R CMD INSTALL`.

## Requirements

- **R:** data.table, hyprcoloc (patched build above), ggplot2, jsonlite.
- **Python 3:** python-pptx.
