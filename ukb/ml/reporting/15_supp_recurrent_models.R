## 15_supp_recurrent_models.R: supplementary table of every recurrent-event model on the UK Biobank
## test split (Harrell's C at 5 years), pre-specified and exploratory, for both definitions. Reads
## 10_cindex_comparison.csv from each cache.  Run from ukb/ml/: Rscript reporting/15_supp_recurrent_models.R
source("reporting/common.R")

cc <- both(function(s) cache(s, "10_cindex_comparison.csv"))
if (nrow(cc)) cc %>% filter(source == "ML model", metric == "Cindex_5y", test_cohort == "UKB (MA PRS)") %>%
  mutate(Model = case_when(label == "eau_components" ~ paste0(model_name(model), ", EAU components only"),
                           label == "umap_global"    ~ paste0(model_name(model), ", UMAP embedding"),
                           model == "lasso"          ~ "LASSO-selected Cox",
                           TRUE                      ~ model_name(model)),
         Role = ifelse(model %in% main_rec & label %in% c("all_portable", "all_portable_prs"), "Pre-specified", "Exploratory"),
         col = paste(definition, ifelse(label == "all_portable_prs", "+ PRS", "no PRS")),
         v = sprintf("%.3f (%.3f–%.3f)", value, ci_lo, ci_hi)) %>%
  select(Role, Model, col, v) %>%
  pivot_wider(names_from = col, values_from = v, values_fill = "–", values_fn = first) %>%
  select(Role, Model, any_of(c("ICD-pair no PRS", "ICD-pair + PRS", "Original no PRS", "Original + PRS"))) %>%
  arrange(Role != "Pre-specified", Model) %>%
  tab("Harrell's C at 5 years (95% CI).", align = "llcccc") %>%
  collapse_rows(columns = 1, valign = "top") %>%
  footnote(general = "CPIU, counting-process information unit (discrete-time). The EAU-components, UMAP and LASSO variants were fitted without the PRS.") %>%
  save_tab("supp_recurrent_models")
