## 01_recurrence_levels.R: five-year (and 2/10-year) Kaplan-Meier recurrence levels for the literature
## comparison. Reads the participant-level counting-process intervals of both UK Biobank caches and
## the aggregate All of Us recurrence-phenotype exports; writes aggregate KM summaries to
## <ADHOC_DIR>/recurrence_levels_ukb_vs_aou.csv.  Run from the ml/ working directory: Rscript reporting/01_recurrence_levels.R
source("reporting/config_local.R")
suppressMessages({library(dplyr); library(survival)})
km <- function(x, t) { s <- summary(survfit(Surv(gap, event) ~ 1, data = x, id = participant_id), times = t, extend = TRUE)
  tibble(years = t, n = nrow(x), rec = 100*(1-s$surv), lo = 100*(1-s$upper), hi = 100*(1-s$lower)) }
rows <- list()
for (nm in c("original", "icd_pair")) {
  s <- UKB_SETS[[nm]]$cache
  def <- if (nm == "original") "UKB original" else "UKB ICD-pair"
  d <- read.csv(file.path(s, "04_ag_intervals.csv")) %>% mutate(gap = tstop - tstart,
    tx = case_when(last_stone_eswl == 1 ~ "ESWL", last_stone_urs == 1 ~ "URS", last_stone_pcnl_open == 1 ~ "PCNL/open", TRUE ~ "Colic"))
  add <- function(x, analysis, group, t = c(2, 5, 10)) rows[[length(rows) + 1]] <<- km(x, t) %>% mutate(source = def, analysis, group)
  add(filter(d, from_event_num == 1), "1st stone", "All")
  for (k in 2:4) add(filter(d, from_event_num == k), "Per-event", paste0(k, "->", k + 1), 5)
  add(d, "Any event", "All")
  add(filter(d, tx != "Colic"), "Any event", "Treated (any procedure)")
  for (g in c("ESWL", "URS", "PCNL/open", "Colic")) add(filter(d, tx == g), "Any event", g, 5)
  add(filter(d, from_event_num >= 2, tx != "Colic"), "Any event", "Treated, 2nd or later stone", 5)
}
iet <- read.csv("inter_event_time_km_summary_aou.csv", check.names = FALSE)
vsc <- read.csv("virtual_stone_clinic_recurrence_rates_aou.csv")
aou <- bind_rows(
  tibble(source = "AoU", analysis = "1st stone", group = "All", years = c(2, 5), n = iet$n_at_risk[1],
         rec = c(iet$km_2yr[1], iet$km_5yr[1]), lo = c(iet$km_2yr_lo[1], iet$km_5yr_lo[1]), hi = c(iet$km_2yr_hi[1], iet$km_5yr_hi[1])),
  tibble(source = "AoU", analysis = "Per-event", group = sub("→", "->", iet$transition[2:4]), years = 5, n = iet$n_at_risk[2:4],
         rec = iet$km_5yr[2:4], lo = iet$km_5yr_lo[2:4], hi = iet$km_5yr_hi[2:4]),
  tibble(source = "AoU", analysis = "Any event", group = "All", years = vsc$horizon_years, n = NA_integer_,
         rec = vsc$rec_pct, lo = vsc$rec_lo_pct, hi = vsc$rec_hi_pct))
out <- bind_rows(rows) %>% bind_rows(aou) %>% select(source, analysis, group, years, n, rec, lo, hi) %>%
  mutate(across(c(rec, lo, hi), ~ round(., 1)))
dir.create(ADHOC_DIR, showWarnings = FALSE, recursive = TRUE)
write.csv(out, file.path(ADHOC_DIR, "recurrence_levels_ukb_vs_aou.csv"), row.names = FALSE)
cat("Wrote", file.path(ADHOC_DIR, "recurrence_levels_ukb_vs_aou.csv"), "(", nrow(out), "rows )\n")
