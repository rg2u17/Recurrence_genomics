## 16_ukb_recurrent_calibration.R: UK Biobank calibration of the recurrent-event models, test split, both
## definitions (R/run_recurrent_calibration_ukb.R).
## - Count scale (primary recurrent-event calibration; Bonnett et al., Diagn Progn Res 2025): number of further
##   stones within 5 and 10 years of each test participant's first test interval, predicted by Monte Carlo
##   through the PWP stratum-specific baselines (1,000 paths per participant) vs the Nelson-Aalen mean
##   cumulative function; prediction bias, RMSPE and MAPE among participants followed for the whole horizon;
##   overall, by frozen primary tier and by decile of predicted count.
## - 5-year risk of >= 1 further stone at the start of every test interval vs the IPCW-weighted observed
##   proportion: as is, and recalibrated (logit P = alpha_stone + beta * logit(p_hat), fitted on the
##   calibration split and applied unchanged to the test split); participant-clustered bootstrap, B = 200.
## - Decision curves, as is and recalibrated, with the EAU comparators.
## Reads outputs_<def>/recurrent_calibration_{metrics,deciles}.csv, recurrent_count_calibration{,_groups}.csv,
## recurrent_dca.csv. Run from ukb/ml/: Rscript reporting/16_ukb_recurrent_calibration.R
source("reporting/common.R")

## Count scale
rcc <- both(function(s) outp(s, "recurrent_count_calibration.csv"))
rcg <- both(function(s) outp(s, "recurrent_count_calibration_groups.csv"))
cnt_tab <- function(d) d %>%
  mutate(h = sub("^.*_([0-9]+)y$", "\\1", metric), what = sub("_.*$", "", metric)) %>%
  select(definition, label, level, h, what, est, lo, hi, n_participants) %>%
  pivot_wider(names_from = what, values_from = c(est, lo, hi)) %>%
  transmute(Definition = definition, Model = label, Group = level, Horizon = paste(h, "y"),
            Participants = n_participants,
            Observed = ci(est_obs, lo_obs, hi_obs, 2), Predicted = f3(est_pred),
            `O/E (95% CI)` = ci(est_OE, lo_OE, hi_OE, 2),
            `Followed to horizon` = ifelse(is.na(est_ncomplete), "—", format(round(est_ncomplete), big.mark = ",")),
            `Bias (95% CI)` = ci(est_bias, lo_bias, hi_bias, 3),
            RMSPE = f3(est_rmspe), MAPE = f3(est_mape))
bind_rows(mutate(rcc, level = "All"), filter(rcg, grouping == "tier")) %>%
  cnt_tab() %>% arrange(Definition, Model, factor(Group, c("All", "Low", "Intermediate", "High")), Horizon) %>%
  tab("Mean number of further stones per participant. O/E compares Nelson–Aalen observed with predicted mean counts (all participants). Bias = mean predicted − observed count, with RMSPE and MAPE (Bonnett et al. 2025), among participants followed for the whole horizon. Tiers use the frozen validation-split cut-offs (primary model only).",
      align = "lllccccccccc") %>% collapse_rows(columns = 1:3, valign = "top") %>%
  save_tab("ukb_recurrent_count_calibration")

p <- rcg %>% filter(grouping == "decile", grepl("^(obs|pred)_", metric)) %>%
  mutate(h = paste(sub("^.*_([0-9]+)y$", "\\1", metric), "years"), what = sub("_.*$", "", metric)) %>%
  select(definition, label, level, h, what, est, lo, hi) %>%
  pivot_wider(names_from = what, values_from = c(est, lo, hi)) %>%
  ggplot(aes(est_pred, est_obs, colour = label)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_errorbar(aes(ymin = lo_obs, ymax = hi_obs), width = 0, alpha = .5, na.rm = TRUE) + geom_point(na.rm = TRUE) +
  facet_grid(h ~ definition) + scale_colour_manual(values = c("#1565c0", "#00897b", "#6a1b9a", "#c0703a"), name = NULL) +
  labs(x = "Predicted mean number of further stones (decile)", y = "Observed (Nelson–Aalen MCF)",
       title = "PWP models: count-scale calibration by decile of predicted count")
save_fig(p, "ukb_recurrent_count_calibration", height = 4.6)

## 5-year risk of a further stone, as is and recalibrated
rcm <- both(function(s) outp(s, "recurrent_calibration_metrics.csv"))
rcm %>% filter(group == "All") %>%
  mutate(val = ifelse(metric == "OE" | metric == "slope", ci(est, lo, hi, 2), ci(est, lo, hi))) %>%
  select(definition, label, version, metric, val) %>%
  pivot_wider(names_from = metric, values_from = val) %>%
  arrange(definition, match(label, unique(label)), version) %>%
  transmute(Definition = definition, Model = label, Version = version,
            `O/E (95% CI)` = OE, `Calibration-in-the-large` = citl, `Slope (95% CI)` = slope) %>%
  tab("UK Biobank test split, every starting stone. O/E > 1 means the model under-predicts.",
      align = "lllccc") %>% collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("ukb_recurrent_calibration")

rcm %>% filter(model == PRIMARY_KEY, group != "All") %>%
  mutate(val = ci(est, lo, hi, 2)) %>% select(definition, version, group, n_events, metric, val) %>%
  filter(metric %in% c("OE", "slope")) %>% pivot_wider(names_from = metric, values_from = val) %>%
  transmute(Definition = definition, Version = version, `Starting stone` = sub("Stone ", "", group),
            Events = n_events, `O/E (95% CI)` = OE, `Slope (95% CI)` = slope) %>%
  tab("Primary model (PWP gap-time + PRS) by starting stone, UK Biobank test split.", align = "llcccc") %>%
  collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("ukb_recurrent_calibration_by_stone")

rcd <- both(function(s) outp(s, "recurrent_calibration_deciles.csv"))
p <- ggplot(rcd, aes(pred, obs, colour = version)) +
  geom_abline(linetype = 2, colour = "grey60") +
  geom_errorbar(aes(ymin = obs_lo, ymax = obs_hi), width = 0, alpha = .5, na.rm = TRUE) +
  geom_line(na.rm = TRUE) + geom_point(size = 1.3, na.rm = TRUE) +
  facet_grid(definition ~ factor(label, unique(rcd$label))) +
  coord_equal(xlim = c(0, .8), ylim = c(0, .8)) +
  scale_colour_manual(values = c(`as is` = COL[["UKB"]], recalibrated = COL[["AoU"]]), name = NULL) +
  scale_x_continuous(labels = function(x) paste0(100 * x, "%")) + scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
  labs(x = "Predicted 5-year risk (decile mean)", y = "Observed (IPCW)",
       title = "Recurrent-event models: 5-year calibration, UK Biobank test split") +
  theme(strip.text.x = element_text(size = 7))
save_fig(p, "ukb_recurrent_calibration", width = 10, height = 6.5)

## Decision curves: primary model plus the best two others by recalibrated net benefit at 5-30%
rdc <- both(function(s) outp(s, "recurrent_dca.csv"))
rk <- rdc %>% filter(kind == "model", version == "recalibrated", pt >= .05, pt <= .30) %>%
  group_by(definition, model) %>% summarise(m = mean(nb), .groups = "drop") %>%
  group_by(definition) %>% arrange(desc(m), .by_group = TRUE) %>%
  filter(model == PRIMARY_KEY | rank(-m) <= 3) %>% ungroup()
show <- rdc %>% filter(kind == "model") %>% semi_join(rk, by = c("definition", "model"))
cmpd <- rdc %>% filter(kind != "model") %>% select(-version) %>% tidyr::crossing(version = c("as is", "recalibrated"))
d <- bind_rows(cmpd, show) %>% filter(pt <= 0.4 + 1e-9) %>%
  mutate(series = dplyr::recode(strategy, `EAU high risk or >= 2 stones` = "EAU high risk or ≥2 stones"))
p <- ggplot(d, aes(pt, nb, colour = series)) + geom_hline(yintercept = 0, colour = "grey85") + geom_line(linewidth = .6) +
  facet_grid(definition ~ version) +
  scale_colour_manual(values = c(CMP, setNames(rep(MODEL_PAL, 3)[seq_along(unique(show$strategy))], unique(show$strategy))), name = NULL) +
  scale_x_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  coord_cartesian(ylim = c(-0.03, max(d$nb[d$series == "Follow up all"]) * 1.05)) +
  guides(colour = guide_legend(nrow = 3)) +
  labs(x = "Threshold probability", y = "Net benefit",
       title = "Recurrent-event models vs EAU, UK Biobank test intervals",
       subtitle = "Primary model plus the best two others by recalibrated net benefit at 5–30%. A gain shared by every model reflects stone count, not the model.")
save_fig(p, "ukb_recurrent_dca", height = 4.8)
