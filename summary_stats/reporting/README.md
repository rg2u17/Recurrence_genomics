# Reporting: figure and table scripts

Standalone scripts that draw the reported PRS and GWAS figures and write the comparison tables. They read aggregate results only (All of Us exports, UK Biobank and meta-analysis summary statistics); nothing is fitted here except the summary-statistic look-up of occurrence loci in the recurrence scan and the SWL stone-free meta-analysis. They run on a local machine.

## Before you start

- Complete the one-off set-up in `../README.md`.
- Run every script from this folder (`cd summary_stats/reporting`). Paths come from `../config.R` (set `KSD_WORK`, `KSD_AOU_RESULTS`, `KSD_AOU_GWAS`, `KSD_UKB_GWAS` as needed). Outputs go to `DIR_FIGURES/prs/`, `DIR_FIGURES/gwas/` and `DIR_FIGURES/stone_free/`.
- The GWAS scripts need `../occurrence_meta/` and `../recurrence_gwas/`. The PRS scripts need the All of Us exports of `aou/notebooks/09_prs_case_control` (and `13_spare_split_prs`) in `DIR_AOU_RES`, and source `../../aou/lib/prs_splits.R` (split definitions).

### Prepared inputs

- All of Us aggregate result CSVs in `DIR_AOU_RES` (exported from the workbench; the Outputs index below lists which file each script reads, with its `09_prs_case_control` section).
- FUMA SNP2GENE job for the 13-cohort IVW + LDSC meta, downloaded to `DIR_FUMA/FUMA_job790327/` (`GenomicRiskLoci.txt`, `snps.txt`, `genes.txt`, `gwascatalog.txt`). The folder name is set in `R/gwas_lookup.R` (no environment variable); a job under another number must be saved under this name.
- Cao et al. 2025 (Nat Commun) Supplementary Data 2, `41467_2025_58782_MOESM4_ESM.xls`, in `DIR_RESOURCES/cao2025_supplementary/`.
- UK Biobank WGS occurrence GWAS `plink_wgs_ksd_no_ksd_gwas.txt` in `DIR_UKB_GWAS` (downloaded from the RAP, `../README.md`).
- SWL RCT extraction tables for `stone_free_swl_sfr_meta.R`, in the folder named by `KSD_SWL_RCT` (default `KSD_WORK/swl_rct`): `Rearranged_for_MA_new.csv` (alpha-blocker RCTs) and `Stent.csv` (pre-stenting RCTs), one row per comparison, with per-study control-arm counts from the published RCTs (`Author`, `Year`, `Control_n`, stone-free count `Control SF_n` / `Control_SF_n`, stone-location counts `Control_{UP,MP,LP,RP,Prox_ureter,Mid_ureter,Dist_ureter,Renal_and_ureteric}_n`, control-arm follow-up in months).

### Synthetic data (no All of Us access)

If the core All of Us files (`four_model_*_aou.csv`, `prs_splits_{occurrence,recurrence,recurrence_mcf}_aou.csv`) are not found in `DIR_AOU_RES`, the PRS scripts read the synthetic copies in `../../dummy_data/nb13_sections9_10` instead and print a warning. Figures 6, 9, 10 and 11 and most PRS tables are then drawn from synthetic numbers; outputs that need other All of Us files (figures 7A, 7B, 8, the raw recurrence figure, the paired comparison, per-event and training-choice tables, Supplementary Table 9) are skipped. The scripts of Steps 10, 12 and 13 read `DIR_AOU_RES` only and have no synthetic fallback. Synthetic outputs must not be reported.

## Steps

The GWAS steps (2–5) run after `../recurrence_gwas/`; Step 4 also needs `../occurrence_meta/13_manhattan_fuma_style.R`. The PRS steps (6–13) can run in any order once the All of Us exports are in place, except where stated.

### Step 1. Pool the SWL stone-free rate (`stone_free_swl_sfr_meta.R`)

Stone-free rate after SWL for renal stones: random-effects meta-analysis of published RCT control arms. Its pooled rate is an input of `09_prs_case_control` section 10i, so run it before that notebook section.
- **Inputs:** the RCT extraction tables in `KSD_SWL_RCT`.
- **Run:**
  ```bash
  cd summary_stats/reporting && Rscript stone_free_swl_sfr_meta.R
  ```
- **Outputs:** `DIR_FIGURES/stone_free/swl_renal_sfr_studies.csv`, `swl_renal_sfr_meta.csv`, `swl_renal_sfr_forest.png`.

### Step 2. Draw the recurrence Manhattan (`fig02_recurrence_manhattan.R`)

Figure 2 (Dudbridge-corrected pooled SPARE scan) and the supplementary uncorrected Manhattan, with scan-against-scan insets.
- **Inputs:** `DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz`, `spare_mrmega_sumstats.txt.gz` (aou `03_spare_gwas` + recurrence_gwas AoU meta build); `DIR_RECUR/spare_pooled_ieb_dudbridge.txt.gz`, `DIR_RECUR/by_ancestry/spare_mrmega_ieb_dudbridge.txt.gz` (recurrence_gwas, index event bias).
- **Run:** `Rscript fig02_recurrence_manhattan.R`
- **Outputs:** `DIR_FIGURES/gwas/aou_recurrence_meta_dudbridge_manhattan.png` (Figure 2); supplementary `aou_recurrence_meta_manhattan.png` (+ `_qq.png`); `spare_scan_comparison_insets.csv`.

### Step 3. Look up the occurrence loci in the recurrence scan (`table_occurrence_loci_in_recurrence.R`)

Pre-specified look-up of occurrence loci in the uncorrected pooled SPARE scan (`R/gwas_lookup.R`): per locus at Bonferroni 0.05/n, sign test and weighted slope.
- **Inputs:** `DIR_META/leaveout_ldsc/aou/all_ivw.txt.gz`, `primary/new_meta_ivw_ldsc.txt.gz`, `harmonised/rsid_map.txt.gz` (occurrence_meta / prs_weights leave-out metas); `DIR_FUMA/FUMA_job790327`; `DIR_AOU_GWAS/{AFR,AMR,EAS,EUR}_SPARE/spare_chr*.txt.gz` (aou `03_spare_gwas`), pooled SPARE meta.
- **Run:** `Rscript table_occurrence_loci_in_recurrence.R`
- **Outputs:** `DIR_FIGURES/gwas/newma_occ_loci_in_recurrence.csv` (read by both `../locus_followup/` folders as `SPARE_LOOKUP`), `newma_occ_loci_in_recurrence_tests.csv`, `_tests_noUMOD.csv`, `loci_meta_xaou_ivw_ldsc.csv`, `loci_meta_12cohort_ivw_ldsc_fuma.csv`.

### Step 4. Draw the locus Miami plot (`fig03_locus_miami.R`)

Figure 3: each occurrence lead upward, the same variant in the recurrence scan downward.
- **Inputs:** as Step 3, plus `DIR_META/leaveout/aou/all_ivw.txt.gz` (genome axis) and `DIR_META/plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv` (occurrence_meta Step 14, figure 1 labels); the Cao supplementary table; `../reference/`.
- **Run:** `Rscript fig03_locus_miami.R`
- **Outputs:** `DIR_FIGURES/gwas/locus_miami_xaou_ldsc_primary_genes.{png,pdf,csv}`.

### Step 5. Tabulate the suggestive recurrence loci (`table_spare_suggestive_loci.R`)

Recurrence look-up table of each suggestive locus of the pooled SPARE scan.
- **Inputs:** pooled and per-ancestry SPARE scans, `DIR_AOU_GWAS/ksd_mrmega_sumstats.txt.gz` (aou `04_ksd_gwas` + AoU meta build), `DIR_UKB_GWAS/plink_wgs_ksd_no_ksd_gwas.txt` (UK Biobank WGS GWAS, ~8 GB), `../reference/stone_genes_monogenic.csv`.
- **Run:** `Rscript table_spare_suggestive_loci.R`
- **Outputs:** `DIR_FIGURES/gwas/spare_suggestive_loci.csv`.

### Step 6. Draw the PRS figures 6–11 (`fig06_*.R` … `fig11_*.R`)

Forest plots, risk groups, risk-group curves, decision curves, Nelson-Aalen curves, AUC and C-index plots (Updated MA, LDpred2-auto, where a figure shows one score). Figures 7A and 9 take their estimates and participant-bootstrap CIs from section 10k2 of `09_prs_case_control` where its files are present (otherwise from 10d / 10f and 10b / 10g).
- **Inputs:** `DIR_AOU_RES` files listed in the Outputs index.
- **Run:**
  ```bash
  for f in fig06_prs_forest.R fig07a_risk_groups_5y.R fig07b_riskgroup_curves.R fig08_dca_rules.R \
           fig09_na_prs_eau.R fig10_auc_all_models.R fig11_recurrence_c_index.R; do Rscript "$f"; done
  ```
- **Outputs:** `DIR_FIGURES/prs/` (Outputs index).

### Step 7. Draw figures 6–11 with the ancestries side by side (`fig_all_ancestries.R`)

Trans-ancestry + EUR (`*_ta_eur`) and every ancestry with enough data (`*_all_ancestries`). It sources the figure scripts, so it also rewrites figures 6–9.
- **Inputs:** as Step 6.
- **Run:** `Rscript fig_all_ancestries.R`
- **Outputs:** `DIR_FIGURES/prs/fig_*_{ta_eur,all_ancestries}.{pdf,png}`.

### Step 8. Write the PRS comparison tables (`tables_prs.R`, `tables_prs_training_sensitivity.R`)

Four-model tables, PRS splits tables, paired comparisons, the Updated MA against published scores, training choices and the combination sensitivity analysis.
- **Inputs:** `DIR_AOU_RES` files listed in the Outputs index.
- **Run:**
  ```bash
  Rscript tables_prs.R
  Rscript tables_prs_training_sensitivity.R
  ```
- **Outputs:** CSVs (and `supp_sensitivity_combination.{pdf,png}`) in `DIR_FIGURES/prs/`.

### Step 9. Build Supplementary Table 9 (`supp_table9_values.R`, `supp_table9_docx.js`)

The values, then the Word table.
- **Inputs:** `four_model_*_aou.csv`, `prs_splits_{occurrence,recurrence}_aou.csv`, `prs_train_selection_aou.csv`; `spare_split_four_model_eur.csv`, `spare_split_prs_splits_eur.csv` (13).
- **Run:**
  ```bash
  npm install                       # once, in this folder (docx package, package.json)
  Rscript supp_table9_values.R
  node supp_table9_docx.js supp_table9.docx "$KSD_WORK/figures/prs/supp_table9_values.json"   # <output.docx> <DIR_FIGURES>/prs/supp_table9_values.json
  ```
- **Outputs:** `DIR_FIGURES/prs/supp_table9_values.json`; the docx named on the command line.

### Step 10. Draw the stone-free bias analysis figures (`fig_stone_free_bias_analysis.R`, `fig_stone_free_states.R`, `table_stone_free_group_sizes.R`)

5-year recurrence risk and de-escalation net benefit if stone-free; the 5-year risks by stone-free state (2-state: stone-free / not stone-free; 3-state: stone-free / fragments < 4 mm / fragments ≥ 4 mm) against the original statistic; and the size of each PRS × EAU group with the estimated number stone-free. Runs after sections 10d, 10f, 10g, 10h and 10i of `09_prs_case_control` (10i uses Step 1).
- **Inputs:** `DIR_AOU_RES/prs_splits_stonefree_qba_recurrence_aou.csv` (10i), `prs_splits_dca_rule_boot_recurrence_aou.csv` (10h), `prs_splits_lowrisk5y_recurrence_aou.csv` (10d), `prs_splits_highrisk5y_recurrence_aou.csv` (10f), `prs_splits_recurrence_mcf_eaucross_aou.csv` (10g).
- **Run:**
  ```bash
  Rscript fig_stone_free_bias_analysis.R
  Rscript fig_stone_free_states.R        # optional arguments: [prs_csv] [out_dir]
  Rscript table_stone_free_group_sizes.R
  ```
- **Outputs:** `DIR_FIGURES/stone_free/ch6_stonefree_bias_analysis.{png,pdf}`, `ch6_stonefree_bias_analysis_values.csv`; `ch6_stonefree_forest_2state_prs.{png,pdf}`, `ch6_stonefree_forest_3state_prs.{png,pdf}`, `prs_splits_stonefree_qba_recurrence_aou_states_plotted.csv`; `ch6_stonefree_group_sizes.csv`.

### Step 11. Draw the raw recurrence figure (`fig_recurrence_rate_gap.R`)

Supplementary figure, descriptive and unadjusted: (A) crude recurrence rate per 100 person-years by PRS decile; (B) median gap time to the next stone by transition and PRS group (log scale; not reached = NR), with participant-bootstrap CIs; a 25th-percentile version as a sensitivity.
- **Inputs:** `DIR_AOU_RES/prs_splits_crude_rate_recurrence_aou.csv`, `prs_splits_gap_median_recurrence_aou.csv` (10l).
- **Run:** `Rscript fig_recurrence_rate_gap.R`
- **Outputs:** `DIR_FIGURES/prs/supp_recurrence_rate_gap_prs.{pdf,png}`, `supp_recurrence_rate_gap_prs_p25.pdf`, `supp_recurrence_rate_gap_prs_by_ancestry*`, `supp_recurrence_rate_gap_prs_values.csv`.

### Step 12. Draw the EAU × PRS group figure and tables (`fig12_eau_prs_groups.R`)

EAU low / high risk crossed with a high PRS (top 20%; top 5% as sensitivity): 5-year risks, mean cumulative recurrences and decision curves (figure); Table 21 (recurrence by group); Table 22 and Supplementary Table 23c (accuracy of the follow-up policies); Supplementary Table 23 (accuracy of the de-escalation rules); Supplementary Table 24 (every panel and cut).
- **Inputs:** `DIR_AOU_RES/prs_splits_eauprs_{metrics,pwp,pwpdca,mcf,counts}_recurrence_aou.csv` (10k), `prs_splits_rule_accuracy_recurrence_aou.csv` (10j), `prs_splits_dca_rule_boot_recurrence_aou.csv` (10h), `prs_splits_lowrisk5y_recurrence_aou.csv` (10d); where present, `prs_splits_{riskgroups_boot,eauprs_nacurve,eauprs_pwp_boot,eauprs_2plus_counts,followup_accuracy_boot}_recurrence_aou.csv` (10k2), which supply the bootstrap CIs, the second-stone-onwards analysis and Supplementary Table 23c.
- **Run:** `Rscript fig12_eau_prs_groups.R`
- **Outputs:** `DIR_FIGURES/prs/fig12_eau_prs_groups.{pdf,png}`, `Table_21_EAU_PRS_groups.docx`, `Table_22_followup_accuracy.docx`, `Supplementary_Table_23_rule_accuracy.docx`, `Supplementary_Table_23c_followup_accuracy.docx`, `Supplementary_Table_24_EAU_PRS_groups.docx`.

### Step 13. Build Supplementary Table 25 (`supp_table25_prs_calibration.R`)

Calibration (Brier score, Brier skill score, E/O, calibration in the large, calibration slope, observed against predicted by decile) and Nagelkerke's R² of the occurrence and recurrence models.
- **Inputs:** `DIR_AOU_RES/four_model_{occurrence,recurrence}_aou.csv`, `four_model_{occurrence,recurrence}_calib_aou.csv` (9b), `prs_splits_nagelkerke_r2_aou.csv` (10m).
- **Run:** `Rscript supp_table25_prs_calibration.R`
- **Outputs:** `DIR_FIGURES/prs/Supplementary_Table_25_PRS_calibration.docx`, `Supplementary_Table_25_PRS_calibration.csv` (section A).

### Step 14. Draw the calibration figure of the best score (`fig_calibration_best_prs.R`)

Supplementary figure: observed against mean predicted risk by decile for the best score (Updated MA, LDpred2-auto, learned combination), with E/O and calibration slope as in Supplementary Table 25. (A) occurrence, null and null + PRS; (B) 5-year recurrence (any event), null + EAU and null + EAU + PRS, observed by Kaplan–Meier. Deciles with fewer than 20 events or non-events are not exported from All of Us, so some ancestry panels have fewer than ten points.
- **Inputs:** `DIR_AOU_RES/four_model_{occurrence,recurrence}_aou.csv`, `four_model_{occurrence,recurrence}_calib_aou.csv` (9b).
- **Run:** `Rscript fig_calibration_best_prs.R`
- **Outputs:** `DIR_FIGURES/prs/supp_calibration_best_prs.{pdf,png}`, `supp_calibration_best_prs_by_ancestry.pdf`, `supp_calibration_best_prs_by_ancestry_{EUR,AMR,AFR}.png`.

## Outputs index

| Output | Script | Inputs (upstream step) |
|---|---|---|
| Fig 1 occurrence Manhattan | `summary_stats/occurrence_meta/` (not here) | 13-cohort IVW + LDSC meta, FUMA job; uses `summary_stats/R/` (`gwas_core.R`, `gwas_manhattan.R`, `gwas_occurrence_labels.R`) |
| Fig 2 `aou_recurrence_meta_dudbridge_manhattan.png` (Dudbridge-corrected); supplementary `aou_recurrence_meta_manhattan.png` (uncorrected); `spare_scan_comparison_insets.csv` | `fig02_recurrence_manhattan.R` | `DIR_AOU_GWAS/spare_method_compare/spare_pooled_sumstats.txt.gz`, `spare_mrmega_sumstats.txt.gz` (aou `03_spare_gwas` + recurrence_gwas AoU meta build); `DIR_RECUR/spare_pooled_ieb_dudbridge.txt.gz`, `DIR_RECUR/by_ancestry/spare_mrmega_ieb_dudbridge.txt.gz` (recurrence_gwas, index event bias) |
| Fig 3 `locus_miami_xaou_ldsc_primary_genes.png/.pdf/.csv` | `fig03_locus_miami.R` | as the look-up below, plus `DIR_META/leaveout/aou/all_ivw.txt.gz` (genome axis) and `DIR_META/plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv` (occurrence_meta, figure 1 labels); `DIR_RESOURCES/cao2025_supplementary/41467_2025_58782_MOESM4_ESM.xls`, `reference/` |
| Look-up of occurrence loci in recurrence: `newma_occ_loci_in_recurrence.csv`, `_tests.csv`, `_tests_noUMOD.csv`, `loci_meta_xaou_ivw_ldsc.csv`, `loci_meta_12cohort_ivw_ldsc_fuma.csv` | `table_occurrence_loci_in_recurrence.R` (`R/gwas_lookup.R`) | `DIR_META/leaveout_ldsc/aou/all_ivw.txt.gz`, `primary/new_meta_ivw_ldsc.txt.gz`, `harmonised/rsid_map.txt.gz` (occurrence_meta / prs_weights leave-out metas); `DIR_FUMA/FUMA_job790327`; `DIR_AOU_GWAS/{AFR,AMR,EAS,EUR}_SPARE/spare_chr*.txt.gz` (aou `03_spare_gwas`), pooled SPARE meta |
| Recurrence look-up table `spare_suggestive_loci.csv` | `table_spare_suggestive_loci.R` | pooled and per-ancestry SPARE scans, `DIR_AOU_GWAS/ksd_mrmega_sumstats.txt.gz` (aou `04_ksd_gwas` + AoU meta build), `DIR_UKB_GWAS/plink_wgs_ksd_no_ksd_gwas.txt` (UK Biobank WGS GWAS, ~8 GB), `reference/stone_genes_monogenic.csv` |
| Tables 19, 20 | `summary_stats/occurrence_meta/` (not here) | |
| Fig 6 `fig_summary_cao_layout.*`, `supp_summary_cao_layout_{all_scores,by_ancestry,all_scores_by_ancestry}*` | `fig06_prs_forest.R` | `four_model_{occurrence,recurrence}_aou.csv`, `prs_splits_{occurrence,recurrence}_aou.csv` (aou `09_prs_case_control` 9b, 10b); `spare_split_four_model_eur.csv`, `spare_split_prs_splits_eur.csv` (aou `13_spare_split_prs`) |
| Fig 7A `fig_recurrence_riskgroups_5y.*`, `recurrence_riskgroups_5y_values.csv`, `supp_recurrence_riskgroups_5y_by_ancestry*`, `recurrence_lowrisk_5y.csv` | `fig07a_risk_groups_5y.R` | `prs_splits_lowrisk5y_recurrence_aou.csv` (10d), `prs_splits_highrisk5y_recurrence_aou.csv` (10f); estimates and bootstrap CIs from `prs_splits_riskgroups_boot_recurrence_aou.csv` (10k2) where present |
| Fig 7B `fig_recurrence_riskgroup_curves.*`, `supp_recurrence_riskgroup_curves_by_ancestry*` | `fig07b_riskgroup_curves.R` | `prs_splits_riskgroup_curves_aou.csv` (10f) |
| Fig 8 `fig_recurrence_dca_rules.*`, `supp_recurrence_dca_rules_by_ancestry*`, `recurrence_dca_deescalation_gain_by_panel.csv` | `fig08_dca_rules.R` | `prs_splits_dca_recurrence_aou.csv` (10c); bootstrap CIs of the de-escalation gain from `prs_splits_dca_rule_boot_recurrence_aou.csv` (10h), drawn when present |
| Fig 9 `fig_recurrence_na_prs_eau.*`, `recurrence_na_prs_eau_values.csv`, `supp_recurrence_na_prs_eau_by_ancestry*` | `fig09_na_prs_eau.R` | `prs_splits_eauprs_nacurve_recurrence_aou.csv` (10k2, bootstrap CIs) where present; otherwise `prs_splits_recurrence_mcf_aou.csv` (10b), `prs_splits_recurrence_mcf_eaucross_aou.csv` (10g) |
| Fig 10 `fig_auc_all_models.*`, `auc_all_models_values.csv`, `supp_auc_*` | `fig10_auc_all_models.R` (`R/prs_auc_figure.R`) | `four_model_*_aou.csv` (9b), `spare_split_four_model_eur.csv` |
| Fig 11 `fig_recurrence_c_index_all_models.*`, `recurrence_c_index_all_models_values.csv`, `supp_recurrence_c_index_*` | `fig11_recurrence_c_index.R` (`R/prs_auc_figure.R`) | as figure 10 |
| Four-model tables: `occurrence_auc.csv`, `recurrence_c_index.csv`, `prs_vs_null_per_sd.csv`, `supp_recurrence_5y_reclassification.csv` | `tables_prs.R` | `four_model_*_aou.csv` (9b) |
| PRS splits tables: `occurrence_odds_ratios.csv`, `recurrence_hazard_ratios.csv`, `*_vs_null.csv`, `occurrence_sens_spec.csv`, `recurrence_sens_spec.csv`, `recurrence_sens_spec_per_event.csv`, `supp_*_sens_spec_top10_cutpoints.csv`, `supp_top25_top5_top10.csv` | `tables_prs.R` | `prs_splits_*_aou.csv` (10a, 10b); `prs_splits_recurrence_diag_aou.csv` where present |
| Figures 6–11 with the ancestries side by side: `fig_*_ta_eur.*` (trans-ancestry + EUR), `fig_*_all_ancestries.*` (trans-ancestry, EUR, AFR, AMR, EAS) | `fig_all_ancestries.R` | as figures 6–11 |
| Paired comparison `updated_ma_pair_comparison.csv`: the Updated MA against Cao et al. 2025, and the learned combination against ancestry-matched and single-weight scoring | `tables_prs.R` | `four_model_pair_compare_aou.csv` (9c) |
| Combination sensitivity: `sensitivity_combination_vs_ancestry_matched.csv`, `supp_sensitivity_combination.*` | `tables_prs_training_sensitivity.R` | `four_model_*_aou.csv` (9b) |
| Training choices: `supp_train_ct_selection.csv`, `supp_train_combination_weights.csv` | `tables_prs_training_sensitivity.R` | `prs_train_selection_aou.csv`, `prs_train_weights_aou.csv` (8b) |
| Supplementary Table 9 (Word): `supp_table9_values.json`, then the docx | `supp_table9_values.R`, `supp_table9_docx.js` | `four_model_*_aou.csv`, `prs_splits_{occurrence,recurrence}_aou.csv`, `prs_train_selection_aou.csv`; `spare_split_four_model_eur.csv`, `spare_split_prs_splits_eur.csv` (13) |
| Stone-free rate after SWL for renal stones (random-effects meta-analysis of published RCT control arms): `stone_free/swl_renal_sfr_studies.csv`, `swl_renal_sfr_meta.csv`, `swl_renal_sfr_forest.png` | `stone_free_swl_sfr_meta.R` | RCT extraction tables in `KSD_SWL_RCT` (prepared input) |
| Stone-free bias analysis figure `stone_free/ch6_stonefree_bias_analysis.{png,pdf}`, `ch6_stonefree_bias_analysis_values.csv` | `fig_stone_free_bias_analysis.R` | `prs_splits_stonefree_qba_recurrence_aou.csv` (10i), `prs_splits_dca_rule_boot_recurrence_aou.csv` (10h), `prs_splits_lowrisk5y_recurrence_aou.csv` (10d), `prs_splits_highrisk5y_recurrence_aou.csv` (10f) |
| Stone-free state forests `stone_free/ch6_stonefree_forest_{2state,3state}_prs.{png,pdf}`, `prs_splits_stonefree_qba_recurrence_aou_states_plotted.csv` | `fig_stone_free_states.R` | `prs_splits_stonefree_qba_recurrence_aou.csv` (10i), `prs_splits_lowrisk5y_recurrence_aou.csv` (10d), `prs_splits_highrisk5y_recurrence_aou.csv` (10f) |
| Group sizes and estimated number stone-free `stone_free/ch6_stonefree_group_sizes.csv` | `table_stone_free_group_sizes.R` | `prs_splits_recurrence_mcf_eaucross_aou.csv` (10g), `prs_splits_stonefree_qba_recurrence_aou.csv` (10i) |
| Raw recurrence by PRS `supp_recurrence_rate_gap_prs*`, `supp_recurrence_rate_gap_prs_values.csv` | `fig_recurrence_rate_gap.R` | `prs_splits_crude_rate_recurrence_aou.csv`, `prs_splits_gap_median_recurrence_aou.csv` (10l) |
| EAU × PRS groups: `fig12_eau_prs_groups.*`, `Table_21_EAU_PRS_groups.docx`, `Table_22_followup_accuracy.docx`, `Supplementary_Table_23_rule_accuracy.docx`, `Supplementary_Table_23c_followup_accuracy.docx`, `Supplementary_Table_24_EAU_PRS_groups.docx` | `fig12_eau_prs_groups.R` | `prs_splits_eauprs_*_recurrence_aou.csv` (10k, 10k2), `prs_splits_rule_accuracy_recurrence_aou.csv` (10j), `prs_splits_riskgroups_boot_recurrence_aou.csv`, `prs_splits_followup_accuracy_boot_recurrence_aou.csv` (10k2), `prs_splits_dca_rule_boot_recurrence_aou.csv` (10h), `prs_splits_lowrisk5y_recurrence_aou.csv` (10d) |
| Supplementary Table 25 (calibration, Nagelkerke's R²): `Supplementary_Table_25_PRS_calibration.{docx,csv}` | `supp_table25_prs_calibration.R` | `four_model_{occurrence,recurrence}_aou.csv`, `four_model_*_calib_aou.csv` (9b), `prs_splits_nagelkerke_r2_aou.csv` (10m) |
| Calibration of the best score `supp_calibration_best_prs*` | `fig_calibration_best_prs.R` | `four_model_{occurrence,recurrence}_aou.csv`, `four_model_*_calib_aou.csv` (9b) |
| Updated MA against published scores: `updated_ma_vs_published_cao.csv`, `updated_ma_ratio_comparison.csv` | `tables_prs.R` | `prs_splits_occurrence_aou.csv`, `prs_splits_recurrence_aou.csv`; `prs_splits_ratio_compare_aou.csv` (10e) if present, else an unpaired (conservative) test |

## Outputs passed on

- `DIR_FIGURES/gwas/newma_occ_loci_in_recurrence.csv` → `../locus_followup/umod/13_make_umod_supp_table.R` and `../locus_followup/slc30a10/18_make_slc30a10_supp_table12_integrated.R` (`SPARE_LOOKUP`).
- The pooled SWL stone-free rate and its 95% CI (`DIR_FIGURES/stone_free/swl_renal_sfr_meta.csv`) → `aou/notebooks/09_prs_case_control` section 10i, where it is written by hand into the "ESWL renal" row of `SFR_IN`.

## Shared code

In `R/`, used only by these scripts:

- `prs_helpers.R`: inputs, score grid (`GRID`, the 2 × 3 scores reported; `GRID_SENS`, the combination sensitivity), labels, reference estimates (Cao et al. 2025 published ORs; EAU high risk), `.save_by_anc`.
- `prs_auc_figure.R`: the discrimination figure behind figures 10 and 11.
- `gwas_helpers.R`: paths, cached scan readers, gene labels for lead tables; loads `../R/gwas_core.R`.
- `gwas_lookup.R`: the look-up of occurrence loci in the recurrence scan.

In `summary_stats/R/`, shared with `occurrence_meta/` (figure 1 and the occurrence loci table):

- `gwas_core.R`: thresholds, palettes, distance clumping, figure caching, Ensembl v86 gene annotation, manual relabels, label layout.
- `gwas_manhattan.R`: `fuma_manhattan()` (labelled or plain Manhattan with inset QQ and further insets), FUMA locus placement, known / novel rule.
- `gwas_occurrence_labels.R`: the occurrence Manhattan's labels and known / novel lists.

## Reference files (`reference/`)

| File | Content | Source |
|---|---|---|
| `published_ksd_signals_s4.tsv` | 79 independent kidney-stone signals (rsID, GRCh37 position, gene) | Lovegrove et al. 2025, J Clin Invest 135:e186915, Supplementary Table S4 |
| `stone_genes_monogenic.csv` | monogenic stone-disease genes: disorder, inheritance, OMIM, Genomics England PanelApp rating | curated panel (manual); OMIM phenotype numbers and Genomics England PanelApp ratings |
| `locus_label_overrides.csv` | manual gene labels by GRCh38 lead position for the gene-labelled plots | manual labels |

## Requirements

R (tested with 4.5). CRAN: tidyverse, data.table, ggplot2, patchwork, ggh4x, ggnewscale, ggrepel, gtable, scales, hexbin, readxl, ragg (needed by `fig_stone_free_bias_analysis.R`, `fig_stone_free_states.R` and `fig12_eau_prs_groups.R`, optional elsewhere), meta (stone-free meta-analysis), flextable and officer (Word tables of `fig12_eau_prs_groups.R` and `supp_table25_prs_calibration.R`). Bioconductor: ensembldb, EnsDb.Hsapiens.v86 (Ensembl v86 gene annotation for labels and the suggestive-loci table). The Dudbridge readers call `gzcat` (macOS; install a wrapper elsewhere, `../README.md`). Supplementary Table 9: Node.js with the `docx` package (`package.json`).

## External resources

- FUMA v1.8.2: https://fuma.ctglab.nl/
- Ensembl v86 annotation: https://bioconductor.org/packages/EnsDb.Hsapiens.v86/
- Cao et al. 2025, Nat Commun, Supplementary Data 2 (`41467_2025_58782_MOESM4_ESM.xls`, from the article's supplementary information)
- Genomics England PanelApp: https://panelapp.genomicsengland.co.uk/ ; OMIM: https://www.omim.org/

## Notes

- Scan readers cache parsed scans as `collated_*.rds` (in `DIR_AOU_GWAS/mirror_manhattan/`, or beside a meta file) and figures carry a `.key` file, so a repeated run redraws only what changed. The first pass over the full scans reads several GB.
- The PDFs of the by-ancestry figures and of the raw recurrence figure use the `quartz` device on macOS and `pdf()` elsewhere.
