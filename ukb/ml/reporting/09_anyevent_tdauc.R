## 09_anyevent_tdauc.R: any-event and 1st-stone 5-year cumulative/dynamic AUC, UK Biobank test split
## and All of Us, from the prepared table thesis_anyevent_tdauc5y.csv (see README).
## Run from ukb/ml/: Rscript reporting/09_anyevent_tdauc.R
source("reporting/common.R")

th <- rd("thesis_anyevent_tdauc5y.csv")
if (!is.null(th)) th %>%
  transmute(Definition = definition, Analysis = sub(" \\(all starting events pooled\\)", "", analysis),
            Model = ifelse(model == "EAU", "EAU high risk", ml_lab(model, label)),
            `UKB test td-AUC (95% CI)` = gsub("-", "–", UKB_holdout_tdAUC5y),
            `UKB n (events)` = sprintf("%s (%s)", UKB_n, UKB_events),
            `AoU td-AUC (95% CI)` = gsub("-", "–", AoU_tdAUC5y),
            `AoU n (events)` = sprintf("%s (%s)", format(AoU_n, big.mark = ","), format(AoU_events, big.mark = ","))) %>%
  tab("Cumulative/dynamic AUC at 5 years for ≥1 further stone. Any event = all starting stones pooled.", align = "lllcccc") %>%
  collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("anyevent_tdauc5y")
