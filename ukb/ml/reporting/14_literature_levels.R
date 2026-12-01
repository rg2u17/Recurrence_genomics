## 14_literature_levels.R: five-year recurrence in each cohort against published benchmarks (after a
## 1st stone, by number of previous stones, and any event by treatment). Reads
## <ADHOC_DIR>/recurrence_levels_ukb_vs_aou.csv from 01_recurrence_levels.R; literature values are
## entered as published.  Run from ukb/ml/: Rscript reporting/14_literature_levels.R
source("reporting/common.R")

LV <- rd(file.path(ADHOC_DIR, "recurrence_levels_ukb_vs_aou.csv"))
lv <- function(src, an, grp, y = 5) { x <- LV %>% filter(source == src, analysis == an, group == grp, years == y)
  if (!nrow(x)) "—" else sprintf("%.1f (%.1f–%.1f)", x$rec, x$lo, x$hi) }

## After a 1st stone
tibble(
  Source = c("UKB ICD-pair", "All of Us", "UKB original definition",
             "Rule 2014, JASN (ROKS, Olmsted County, n = 2,239)", "Vaughan 2019, Mayo Clin Proc (n = 3,364)",
             "D'Costa 2019, JASN: clinical care (self-report)", "D'Costa 2019, JASN: new stone on CT",
             "Ferraro 2017, J Nephrol (RCT control arms): first-time formers"),
  `2 y` = c(lv("UKB ICD-pair", "1st stone", "All", 2), lv("AoU", "1st stone", "All", 2), lv("UKB original", "1st stone", "All", 2),
            "11", "—", "—", "—", "—"),
  `5 y` = c(lv("UKB ICD-pair", "1st stone", "All"), lv("AoU", "1st stone", "All"), lv("UKB original", "1st stone", "All"),
            "20", "17", "19 (25)", "35", "26"),
  `10 y` = c(lv("UKB ICD-pair", "1st stone", "All", 10), "—", lv("UKB original", "1st stone", "All", 10), "31", "—", "—", "—", "—")) %>%
  tab("Five-year recurrence after a 1st stone (%): biobanks against population cohorts. Literature values as published; ROKS reports 39% at 15 years.",
      align = "lccc") %>% row_spec(3, color = "#9a3b2a") %>%
  save_tab("literature_first_stone")
tibble(
  Source = c("UKB ICD-pair", "All of Us", "UKB original definition", "Vaughan 2019 (estimated 5-y risk)"),
  `After 1st` = c(lv("UKB ICD-pair", "1st stone", "All"), lv("AoU", "1st stone", "All"), lv("UKB original", "1st stone", "All"), "17 (14–20)"),
  `After 2nd` = c(lv("UKB ICD-pair", "Per-event", "2->3"), lv("AoU", "Per-event", "2->3"), lv("UKB original", "Per-event", "2->3"), "32 (26–38)"),
  `After 3rd` = c(lv("UKB ICD-pair", "Per-event", "3->4"), lv("AoU", "Per-event", "3->4"), lv("UKB original", "Per-event", "3->4"), "47 (36–57)"),
  `After 4th` = c(lv("UKB ICD-pair", "Per-event", "4->5"), lv("AoU", "Per-event", "4->5"), lv("UKB original", "Per-event", "4->5"), "60 (38–74)")) %>%
  tab("Five-year recurrence by number of previous stones (%). Vaughan's last column is 4th or later.", align = "lcccc") %>%
  row_spec(3, color = "#9a3b2a") %>%
  save_tab("literature_by_stone_number")

## Any event, against the EAU follow-up review (Tzelves et al. 2023)
tibble(
  Source = c("UKB ICD-pair: all starting stones", "UKB ICD-pair: treated (any procedure)",
             "UKB ICD-pair: ESWL", "UKB ICD-pair: PCNL / open", "UKB ICD-pair: URS", "UKB ICD-pair: colic (no procedure)",
             "UKB ICD-pair: treated, 2nd or later stone",
             "All of Us: all starting stones",
             "UKB original: all starting stones", "UKB original: treated (any procedure)",
             "EAU review, composite with the economic model's inputs (72.5% SF / 24.7% ≤4 mm / 2.8% >4 mm)",
             "EAU review, composite rebuilt from the paper's own figures (same mix)",
             "Ferraro 2017 (cited in the review): RCT control arms, overall"),
  `5-y recurrence, % (95% CI)` = c(
    lv("UKB ICD-pair", "Any event", "All"), lv("UKB ICD-pair", "Any event", "Treated (any procedure)"),
    lv("UKB ICD-pair", "Any event", "ESWL"), lv("UKB ICD-pair", "Any event", "PCNL/open"), lv("UKB ICD-pair", "Any event", "URS"),
    lv("UKB ICD-pair", "Any event", "Colic"), lv("UKB ICD-pair", "Any event", "Treated, 2nd or later stone"),
    lv("AoU", "Any event", "All"),
    lv("UKB original", "Any event", "All"), lv("UKB original", "Any event", "Treated (any procedure)"),
    "30.5 (23.8–38.7)", "≈24 (≈18–31)", "53")) %>%
  tab("Any-event five-year recurrence against the EAU follow-up review. The All of Us export has no split by treatment.", align = "lc") %>%
  row_spec(9:10, color = "#9a3b2a") %>% row_spec(11:13, italic = TRUE) %>%
  save_tab("literature_any_event")
