## 05_instability.R: UK Biobank prediction instability (test split) for both definitions: the primary
## model (bootstrap) and every tree / XGBoost-Cox model with a finished out-of-bag summary. Reads the
## 26_instability_* summaries in each cache.  Run from ukb/ml/: Rscript reporting/05_instability.R
source("reporting/common.R")

inst_dir <- function(s) file.path(UKB_SETS[[s]]$cache, "26_instability")
inst_file <- function(s, type, k) {
  for (f in c(sprintf("26_instability_%s_%s_oob.csv", type, k), sprintf("26_instability_%s_%s.csv", type, k)))
    if (file.exists(file.path(UKB_SETS[[s]]$cache, f))) return(f)
  NULL }
inst_prog <- both(function(s) {
  ks <- list.dirs(inst_dir(s), full.names = FALSE, recursive = FALSE)
  tibble(key = ks,
         refits = vapply(ks, function(k) length(list.files(file.path(inst_dir(s), k), "^b[0-9]+\\.rds$", recursive = TRUE)), integer(1)),
         summarised = vapply(ks, function(k) !is.null(inst_file(s, "overall", k)), logical(1))) })

slope_dist <- function(s, k) {
  f <- inst_file(s, "calibration", k); if (is.null(f)) return(c(NA, NA, NA))
  cal <- cache(s, f) %>% filter(b > 0)
  sl <- cal %>% group_by(b) %>%
    summarise(sl = if (sd(pred) > 1e-8) unname(coef(lm(obs ~ pred))[2]) else NA_real_, .groups = "drop") %>% pull(sl)
  stats::quantile(sl, c(.5, .025, .975), na.rm = TRUE) }
inst_row <- function(s, k) {
  fo <- inst_file(s, "overall", k); if (is.null(fo)) return(NULL)
  o  <- cache(s, fo) %>% filter(split == "test")
  bt <- cache(s, inst_file(s, "by_tier", k)) %>% filter(split == "test")
  tr <- setNames(bt$pct_tier_change_gt20, bt$tier0)
  sl <- slope_dist(s, k)
  tibble(key = k, refits = round(o$mean_n_models), mape = o$mean_mape, width = o$mean_width95,
         low = tr["low"], int = tr["intermediate"], high = tr["high"],
         slope = sl[1], slope_lo = sl[2], slope_hi = sl[3]) }
fmt_inst <- function(d) d %>% transmute(
  Definition = definition, Model = key_label(key), Refits = refits, `Mean MAPE` = f3(mape), `Mean 95% width` = f3(width),
  `Reassigned by >20% of refits (low / int / high)` =
    sprintf("%s / %s / %s", ifelse(is.na(low), "—", sprintf("%.0f%%", low)),
            ifelse(is.na(int), "—", sprintf("%.0f%%", int)), ifelse(is.na(high), "—", sprintf("%.0f%%", high))),
  `Decile calibration slope, median (95% range)` =
    ifelse(is.na(slope), "—", sprintf("%.2f (%.2f to %.2f)", slope, slope_lo, slope_hi)))

## Primary model (PWP gap-time + PRS, bootstrap refits)
ip <- both(function(s) inst_row(s, PRIMARY_KEY))
fmt_inst(ip) %>% select(-Model) %>% tab("Test-set instability, primary model.", align = "lccccc") %>%
  save_tab("instability_primary")
both(function(s) { f <- inst_file(s, "cuts", PRIMARY_KEY); if (is.null(f)) NULL else cache(s, f) }) %>%
  transmute(Definition = definition, `Cut-off` = recode(cut, rule_out = "Rule-out", rule_in = "Rule-in"),
            Original = f3(original), `Bootstrap median` = f3(boot_median),
            `95% range` = sprintf("%s to %s", f3(boot_lo), f3(boot_hi))) %>%
  tab("Cut-off stability (linear-predictor scale).", align = "llccc") %>% collapse_rows(columns = 1, valign = "top") %>%
  save_tab("instability_primary_cuts")
both(function(s) { f <- inst_file(s, "coefs", PRIMARY_KEY); if (is.null(f)) NULL else filter(cache(s, f), term == "PRS_cont") }) %>%
  transmute(Definition = definition,
            `Log-hazard per SD of PRS` = sprintf("%.3f", original * prs_sd),
            `Bootstrap SD` = sprintf("%.3f", boot_sd * prs_sd),
            `Refits with a positive coefficient` = sprintf("%.0f%%", pct_positive)) %>%
  tab("PRS coefficient in the primary model across refits (per UK Biobank SD of the score).", align = "lccc") %>%
  save_tab("instability_primary_prs_coef")

p <- both(function(s) { f <- inst_file(s, "by_tier", PRIMARY_KEY); if (is.null(f)) NULL else filter(cache(s, f), split == "test") }) %>%
  mutate(tier0 = factor(tier0, c("low", "intermediate", "high"), c("Low", "Intermediate", "High"))) %>%
  ggplot(aes(tier0, pct_tier_change_gt20, fill = definition)) +
  geom_col(position = position_dodge(width = 0.65), width = 0.6) +
  geom_text(aes(label = sprintf("%.0f%%", pct_tier_change_gt20)), position = position_dodge(width = 0.65), vjust = -0.4, size = 3.2) +
  scale_fill_manual(values = DCOL, name = "Definition") +
  scale_y_continuous(limits = c(0, 100), labels = function(x) paste0(x, "%")) +
  labs(x = "Original risk group", y = "Test intervals reassigned by >20% of refits",
       title = "Primary model: tier changes across refits")
save_fig(p, "instability_primary_tier_change", height = 3.4)

## Tree and XGBoost-Cox models (out-of-bag)
done_keys <- function(s) setdiff(inst_prog$key[inst_prog$definition == DEFS[[s]] & inst_prog$summarised], PRIMARY_KEY)
it <- both(function(s) bind_rows(lapply(done_keys(s), function(k) inst_row(s, k))))
if (nrow(it)) fmt_inst(it %>% arrange(definition, key)) %>%
  tab("Test-set instability, finished runs.", align = "llccccc") %>% collapse_rows(columns = 1, valign = "top") %>%
  save_tab("instability_trees")
hp <- both(function(s) bind_rows(lapply(done_keys(s), function(k) {
  f <- inst_file(s, "hp", k); if (is.null(f)) return(NULL)
  d <- cache(s, f); tibble(key = k, configs = nrow(d), orig_pct = sum(d$pct[d$original]), top_pct = max(d$pct)) })))
if (nrow(hp)) hp %>% arrange(definition, key) %>%
  transmute(Definition = definition, Model = key_label(key), `Distinct configurations chosen` = configs,
            `Original configuration re-chosen` = sprintf("%.0f%%", orig_pct),
            `Most-chosen configuration` = sprintf("%.0f%%", top_pct)) %>%
  tab("Hyperparameter selection across refits.", align = "llccc") %>% collapse_rows(columns = 1, valign = "top") %>%
  save_tab("instability_trees_hyperparameters")
