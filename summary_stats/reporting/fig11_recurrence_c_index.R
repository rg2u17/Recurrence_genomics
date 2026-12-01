# Figure 11: recurrence C-index of every model: Harrell's C of the PWP gap-time model (pairs within event number;
# any event), 5-fold cross-validated, 95% CI from participant bootstrap; null + EAU reference, then each PRS source.
# Inputs: see R/prs_helpers.R. Outputs: DIR_FIGURES/prs/fig_recurrence_c_index_all_models.*,
# recurrence_c_index_all_models_values.csv, supp_recurrence_c_index_all_models_by_ancestry*.
# Run from summary_stats/reporting/: Rscript fig11_recurrence_c_index.R
source("R/prs_helpers.R")
source("R/prs_auc_figure.R")

FC <- .fig10(.TRANS, metric = "C_pwp", occ = FALSE)
write_csv(FC$tab %>% select(model = row, est, lo, hi, `C (95% CI)` = txt), file.path(OUT, "recurrence_c_index_all_models_values.csv"))
ggsave(file.path(OUT, "fig_recurrence_c_index_all_models.pdf"), FC$g, width = 11, height = 7.5)
ggsave(file.path(OUT, "fig_recurrence_c_index_all_models.png"), FC$g, width = 11, height = 7.5, dpi = 300)
C_PANELS <- intersect(SUPP_ANC, as.character(unique(X$rec$panel)))
FC_ANC <- setNames(lapply(C_PANELS, function(pan) .fig10(pan, pan, metric = "C_pwp", occ = FALSE)), C_PANELS)
.save_by_anc(lapply(FC_ANC, `[[`, "g"), "supp_recurrence_c_index_all_models_by_ancestry", 11, 7.5)
write_csv(bind_rows(lapply(names(FC_ANC), function(pan) FC_ANC[[pan]]$tab %>%
                             transmute(panel = pan, model = row, est, lo, hi, `C (95% CI)` = txt))),
          file.path(OUT, "supp_recurrence_c_index_all_models_by_ancestry_values.csv"))
