# Figure 10: AUC of every model. Occurrence: AUC of the null model and null + each PRS; recurrence: 5-year
# time-dependent AUC (any event) of null + EAU, null + PRS and null + EAU + PRS; SPARE on the held-out EUR test set.
# Inputs: see R/prs_helpers.R. Outputs: DIR_FIGURES/prs/fig_auc_all_models.*, auc_all_models_values.csv,
# supp_auc_all_models_by_ancestry*, supp_auc_occurrence_by_ancestry_eas_mid_sas*, supp_auc_all_models_by_ancestry_values.csv.
# Run from summary_stats/reporting/: Rscript fig10_auc_all_models.R
source("R/prs_helpers.R")
source("R/prs_auc_figure.R")

F10 <- .fig10(.TRANS); p_auc <- F10$g
write_csv(F10$tab %>% select(outcome, model = row, est, lo, hi, `AUC (95% CI)` = txt), file.path(OUT, "auc_all_models_values.csv"))
ggsave(file.path(OUT, "fig_auc_all_models.pdf"), p_auc, width = 11, height = 11)
ggsave(file.path(OUT, "fig_auc_all_models.png"), p_auc, width = 11, height = 11, dpi = 300)
# supplementary: each ancestry; recurrence only where it was modelled (EUR, AMR, AFR: EAS, MID, SAS too few events)
AUC_PANELS <- intersect(c(SUPP_ANC, "EAS", "MID", "SAS"), as.character(unique(X$occ$panel)))
F10_ANC <- setNames(lapply(AUC_PANELS, function(pan) .fig10(pan, pan)), AUC_PANELS)
.save_by_anc(lapply(F10_ANC[intersect(SUPP_ANC, AUC_PANELS)], `[[`, "g"), "supp_auc_all_models_by_ancestry", 11, 11)
.save_by_anc(lapply(F10_ANC[setdiff(AUC_PANELS, SUPP_ANC)], `[[`, "g"), "supp_auc_occurrence_by_ancestry_eas_mid_sas", 11, 5.5)
write_csv(bind_rows(lapply(names(F10_ANC), function(pan) F10_ANC[[pan]]$tab %>%
                             transmute(panel = pan, outcome, model = row, est, lo, hi, `AUC (95% CI)` = txt))),
          file.path(OUT, "supp_auc_all_models_by_ancestry_values.csv"))
