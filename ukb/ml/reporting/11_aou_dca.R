## 11_aou_dca.R: All of Us decision curves (IPCW net benefit, >= 1 further stone within 5 years), UK
## Biobank model as is and recalibrated in All of Us, net benefit at chosen thresholds, and the 5-year
## risk either side of the EAU high-risk cut recovered from the EAU decision curve (All of Us and UK
## Biobank). Reads the aou_dca / aou_dca_summary exports and dca_*.csv from each output folder.
## Run from ukb/ml/: Rscript reporting/11_aou_dca.R
source("reporting/common.R")

dca_aou <- both(function(s) aou(s, "aou_dca")) %>%
  filter(population == "all ancestries", shown) %>%
  mutate(strat = recode(strategy, `EAU high risk or >= 2 stones` = "EAU high risk or ≥2 stones"),
         # the export labels models "any-episode" / "episode-k"; report terms are any-event / stone-k
         strat = sub("any-episode model", "any-event model", strat),
         strat = sub("episode-([0-9]) model", "stone-\\1 model", strat),
         kind = ifelse(kind == "model", "model", "comparator"),
         rank = suppressWarnings(as.integer(rank)))
dca_aou <- dca_aou %>% select(-rank) %>%
  left_join(dca_aou %>% filter(kind == "model") %>% distinct(definition, panel, version, strat, rank) %>%
              group_by(definition, panel, version) %>% mutate(rank = dense_rank(rank)) %>% ungroup(),
            by = c("definition", "panel", "version", "strat")) %>%
  mutate(panel = factor(sprintf("%s\nn = %s rows, 5-y risk %.0f%%",
                                recode(panel, `Any starting stone (pooled)` = "Any event (pooled)"),
                                format(n_rows, big.mark = ","), 100 * prevalence_ipcw)))
panel_levels <- function(d) { l <- unique(as.character(d$panel)); l[order(!grepl("^Any", l), l)] }
dca_aou_plot <- function(dn, ver) {
  d <- dca_aou %>% filter(definition == dn, version == ver)
  d$panel <- factor(as.character(d$panel), panel_levels(d))
  dca_plot(d, sprintf("All of Us, %s definition: %s", dn, ver), "Top 3 models per panel by All of Us IPCW AUC")
}
for (s in names(DEFS)) {
  save_fig(dca_aou_plot(DEFS[[s]], "UKB model as is"), sprintf("aou_dca_%s_as_is", s), height = 7.5)
  save_fig(dca_aou_plot(DEFS[[s]], "Recalibrated in All of Us"), sprintf("aou_dca_%s_recalibrated", s), height = 7.5)
}

## Net benefit at chosen thresholds
sm <- both(function(s) aou(s, "aou_dca_summary")) %>% filter(population == "all ancestries") %>%
  mutate(pt = round(threshold, 2), rank = suppressWarnings(as.integer(rank)),
         panel = recode(panel, `Any starting stone (pooled)` = "Any event (pooled)"),
         strategy = recode(strategy, `EAU high risk or >= 2 stones` = "EAU high risk or ≥2 stones"),
         strategy = sub("episode-([0-9]) model", "stone-\\1 model", sub("any-episode model", "any-event model", strategy)),
         gain =suppressWarnings(as.numeric(gain)))
best <- sm %>% filter(!is.na(rank)) %>% group_by(definition, panel, version) %>% filter(rank == min(rank)) %>% ungroup() %>%
  mutate(strategy = paste0("Top model: ", strategy))
bind_rows(sm %>% filter(is.na(rank), version == "UKB model as is") %>% mutate(version = "—"), best) %>%
  filter(panel %in% c("Any event (pooled)", "1st stone"), pt %in% c(0.10, 0.20, 0.25, 0.30)) %>%
  transmute(Definition = definition, Panel = panel, Strategy = strategy, Version = version,
            pt = sprintf("%d%%", round(100 * pt)), gain = sg(gain)) %>%
  pivot_wider(names_from = pt, values_from = gain) %>%
  arrange(Definition, Panel, Version != "—", Version) %>%
  tab("All of Us: gain in net benefit over the better of follow-up-all and follow-up-none. Positive means the strategy beats both defaults. Top model = highest All of Us IPCW AUC in that panel.",
      align = "llllcccc") %>% collapse_rows(columns = 1:2, valign = "top") %>%
  save_tab("aou_dca_net_benefit")

## Risk either side of the EAU cut. Net benefit is linear in p/(1 - p) for a fixed rule, so the EAU
## curve at 10% and 30% gives the share flagged and the risk on each side exactly.
eau_split <- function(x, prev) {
  a <- x$nb[round(x$threshold, 3) == 0.1]; b <- x$nb[round(x$threshold, 3) == 0.3]
  wa <- 0.1 / 0.9; wb <- 0.3 / 0.7
  FP <- (a - b) / (wb - wa); TP <- a + FP * wa; hi <- TP + FP
  tibble(prev = prev, flagged = hi, risk_hi = TP / hi, risk_lo = (prev - TP) / (1 - hi))
}
# The All of Us outcome is the same under both definitions (identical EAU curves), so it is shown once.
.aou_set <- AOU_MODEL_SETS[["icd_pair"]]
eau_aou <- bind_rows(lapply(c(All = "", EUR = "_eur"), function(e) {
  d <- read.csv(file.path("aou_results", .aou_set, sprintf("aou_dca%s__%s.csv", e, .aou_set))) %>%
    filter(strategy == "EAU high risk", version == "UKB model as is")
  bind_rows(lapply(split(d, d$panel), function(x) eau_split(x, x$prevalence_ipcw[1]) %>% mutate(panel = x$panel[1])))
}), .id = "pop") %>%
  mutate(cohort = ifelse(pop == "All", "All of Us (validation outcome, both definitions)", "All of Us, European ancestry"),
         panel = recode(panel, `Any starting stone (pooled)` = "Any event (pooled)"))
eau_ukb <- bind_rows(lapply(names(UKB_SETS), function(s) {
  d <- bind_rows(outp(s, "dca_any_event.csv"), outp(s, "dca_per_event.csv"))
  bind_rows(lapply(split(d, d$facet), function(x) {
    fa <- x %>% filter(strategy == "Follow-up all", round(threshold, 3) == 0.1) %>% pull(nb)
    eau_split(x %>% filter(strategy == "EAU high-risk"), (fa + 1/9) / (1 + 1/9)) %>% mutate(panel = x$facet[1])
  })) %>% mutate(cohort = sprintf("UK Biobank held-out, %s definition", DEFS[[s]]))
})) %>% mutate(panel = recode(panel, `Any event, >=1 subsequent` = "Any event (pooled)",
                              `1st event` = "1st stone", `2nd event` = "2nd stone", `3rd event` = "3rd stone", `4th event` = "4th stone"))
eau_grp <- bind_rows(eau_aou, eau_ukb) %>% mutate(panel = factor(panel, panel_ord)) %>% arrange(cohort, panel)
eau_grp %>%
  transmute(Cohort = cohort, `Starting stone` = panel, `5-y risk, all` = sprintf("%.1f", 100 * prev),
            `Flagged EAU high risk` = sprintf("%.0f%%", 100 * flagged),
            `5-y risk if high risk` = sprintf("%.1f", 100 * risk_hi),
            `5-y risk if not high risk` = sprintf("**%.1f**", 100 * risk_lo),
            `EAU crosses follow-up all at` = sprintf("≈ %.0f%%", 100 * risk_lo)) %>%
  tab("5-year risk (%) of ≥1 further stone either side of the EAU high-risk cut, IPCW-weighted, recovered exactly from the EAU decision curve. EAU beats follow-up all only at thresholds above the risk in the not-high-risk group.",
      align = "llccccc", escape = FALSE) %>% collapse_rows(columns = 1, valign = "top") %>%
  save_tab("eau_risk_either_side")
