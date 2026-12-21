# Size of each PRS x EAU group and the estimated number stone-free, all ancestries.
# Group counts: n_group of prs_splits_recurrence_mcf_eaucross_aou.csv (09_prs_case_control section 10g; EAU at the
# index stone). Stone-free share: section 10i primary scenario, share of intervals estimated stone-free (median, 95%
# uncertainty interval), pooled over groups and applied to every group alike (10i has no group-specific share).
# Inputs: DIR_AOU_RES/prs_splits_recurrence_mcf_eaucross_aou.csv, prs_splits_stonefree_qba_recurrence_aou.csv.
# Output: DIR_FIGURES/stone_free/ch6_stonefree_group_sizes.csv.
# Run from summary_stats/reporting/: Rscript table_stone_free_group_sizes.R
source("../config.R")
suppressMessages(library(dplyr)); library(readr)
R <- DIR_AOU_RES
FIG <- file.path(DIR_FIGURES, "stone_free"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
m <- read_csv(file.path(R, "prs_splits_recurrence_mcf_eaucross_aou.csv"), show_col_types = FALSE) %>%
  filter(panel == "All ancestries", split == "PRS group x EAU (index stone)") %>% distinct(group, n_group)
N <- sum(m$n_group)
s <- read_csv(file.path(R, "prs_splits_stonefree_qba_recurrence_aou.csv"), show_col_types = FALSE) %>%
  filter(panel == "All ancestries", scenario == "primary", measure == "share", group_or_rule == "stone-free intervals")
d <- m %>% mutate(prs = sub(" [|].*", "", group), eau = sub(".*[|] ", "", group), n_total = N,
                  pct_of_total = 100 * n_group / N, sf_share = s$est, sf_share_lo = s$lo, sf_share_hi = s$hi,
                  n_sf_est = n_group * sf_share, n_sf_lo = n_group * sf_share_lo, n_sf_hi = n_group * sf_share_hi,
                  pct_sf_of_total = 100 * n_sf_est / N, pct_sf_lo = 100 * n_sf_lo / N, pct_sf_hi = 100 * n_sf_hi / N) %>%
  select(-group) %>% relocate(prs, eau)
write_csv(d, file.path(FIG, "ch6_stonefree_group_sizes.csv"))
print(as.data.frame(d %>% mutate(across(where(is.numeric), ~ round(.x, 1)))))
