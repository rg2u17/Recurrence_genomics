## 12_eau_head_to_head.R: All of Us, each model against EAU high risk on the same patients (IPCW,
## >= 1 further stone within 5 years): EAU as comparator, same workload / same sensitivity, the
## EAU x model reclassification, and net benefit per 1,000 at 15-30% (recalibrated models). Reads the
## aou_eau_head_to_head{,_reclass} exports in aou_results/<model set>/ (07_ml_external_validation, the estimator of
## R/ml_27_eau_head_to_head.R).  Run from ukb/ml/: Rscript reporting/12_eau_head_to_head.R
source("reporting/common.R")

h2h <- function(s, base, eur = FALSE) aou(s, base, eur, dir = "aou_results")
H  <- both(function(s) bind_rows(h2h(s, "aou_eau_head_to_head"), h2h(s, "aou_eau_head_to_head", TRUE)))
HR <- both(function(s) bind_rows(h2h(s, "aou_eau_head_to_head_reclass"), h2h(s, "aou_eau_head_to_head_reclass", TRUE)))
if (is.null(H) || !nrow(H)) stop("no head-to-head exports in aou_results")
h_panel <- function(p) factor(recode(p, `Any starting stone (pooled)` = "Any event (pooled)"), panel_ord)
h_strat <- function(x) sub("episode-([0-9]) model", "stone-\\1 model", x)
hw <- function(pop, ver) H %>% filter(population == pop, version == ver) %>%
  mutate(panel = h_panel(panel), strategy = h_strat(strategy)) %>%
  select(definition, panel, key, strategy, metric, est, lo, hi, n_rows)
pp  <- function(e, l, h, k = 100, d = 1) sprintf(paste0("%+.", d, "f (%.", d, "f to %.", d, "f)"), k * e, k * l, k * h)

## EAU as comparator; model minus EAU at the same workload and the same sensitivity
mw <- hw("all ancestries", "UKB model as is")
base <- mw %>% filter(definition == "ICD-pair", metric %in% c("prevalence", "eau_flagged", "eau_sens", "eau_spec")) %>%
  group_by(panel, metric) %>% slice(1) %>% ungroup() %>% select(panel, metric, est, n_rows) %>%
  pivot_wider(names_from = metric, values_from = est)
base %>% arrange(panel) %>%
  transmute(`Starting stone` = panel, `Rows` = format(n_rows, big.mark = ","),
            `5-y recurrence` = sprintf("%.1f%%", 100 * prevalence), `EAU flags` = sprintf("%.1f%%", 100 * eau_flagged),
            `EAU sensitivity` = sprintf("%.1f%%", 100 * eau_sens), `EAU specificity` = sprintf("%.1f%%", 100 * eau_spec),
            `EAU Youden` = sprintf("%+.2f", eau_sens + eau_spec - 1)) %>%
  tab("All of Us: EAU high risk as the comparator (IPCW-weighted). Youden = sensitivity + specificity − 1; 0 is a coin toss.",
      align = "lcccccc") %>%
  save_tab("h2h_eau_comparator")
mw %>% filter(metric %in% c("d_sens_mw", "d_spec_mw", "d_caught_mw", "d_fu_ms_pct")) %>%
  mutate(v = case_when(metric %in% c("d_sens_mw", "d_spec_mw") ~ pp(est, lo, hi),
                       metric == "d_caught_mw" ~ pp(est, lo, hi, 1, 0),
                       TRUE ~ pp(est, lo, hi, 1, 0)),
         v = ifelse(lo > 0, paste0("**", v, "**"), v)) %>%
  select(definition, panel, strategy, metric, v) %>%
  pivot_wider(names_from = metric, values_from = v) %>%
  arrange(definition, panel) %>%
  transmute(Definition = definition, `Starting stone` = panel, Model = strategy,
            `Δ sensitivity, pp` = d_sens_mw, `Δ specificity, pp` = d_spec_mw,
            `Extra recurrences caught per 1,000` = d_caught_mw, `Follow-ups saved at EAU's sensitivity, %` = d_fu_ms_pct) %>%
  tab("All of Us, all ancestries, UKB model as is: model minus EAU at the same workload (first three columns) and at the same sensitivity (last column). Bold = 95% CI above zero.",
      align = "lllcccc", escape = FALSE) %>% collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("h2h_matched")

## Reclassification (ICD-pair models)
HR %>% filter(population == "all ancestries", version == "UKB model as is", definition == "ICD-pair",
              panel %in% c("1st stone", "Any starting stone (pooled)", "2nd stone")) %>%
  mutate(panel = h_panel(panel), strategy = h_strat(strategy),
         cell = paste(eau, "/", model),
         v = ifelse(is.na(n), "suppressed", sprintf("%.1f%% (%.1f%% of patients)", risk5, pct_rows))) %>%
  select(panel, strategy, cell, v) %>%
  pivot_wider(names_from = cell, values_from = v) %>% arrange(panel) %>%
  select(`Starting stone` = panel, Model = strategy, `EAU high / Model high`, `EAU low / Model high`,
         `EAU high / Model low`, `EAU low / Model low`) %>%
  tab("All of Us, ICD-pair models, all ancestries: 5-year recurrence (IPCW) in each EAU × model cell at the same workload, with the share of patients in that cell. The off-diagonal cells are where the model disagrees with EAU.",
      align = "llcccc") %>% collapse_rows(columns = 1, valign = "top") %>%
  save_tab("h2h_reclassification")

## Net benefit per 1,000 (recalibrated models)
nbw <- hw("all ancestries", "Recalibrated in All of Us") %>% filter(grepl("^gain_(model|eau)_", metric)) %>%
  mutate(who = ifelse(grepl("^gain_eau", metric), "EAU high risk", strategy),
         pt = paste0(sub(".*_", "", metric), "%"), v = sprintf("%+.0f (%.0f to %.0f)", est, lo, hi)) %>%
  filter(panel %in% c("1st stone", "Any event (pooled)")) %>%
  distinct(definition, panel, who, pt, .keep_all = TRUE) %>%
  select(definition, panel, who, pt, v) %>% pivot_wider(names_from = pt, values_from = v) %>%
  arrange(definition, panel, who != "EAU high risk")
nbw %>% filter(!(definition == "Original" & who == "EAU high risk")) %>%
  rename(Definition = definition, `Starting stone` = panel, Strategy = who) %>%
  tab("All of Us, recalibrated: net benefit per 1,000 patients over the better of follow-up-all and follow-up-none. Negative = worse than simply following everyone up (or no one, above the recurrence rate). The EAU rows are shared by both definitions.",
      align = "lllcccc") %>% collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("h2h_net_benefit")
