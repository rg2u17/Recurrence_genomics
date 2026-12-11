## 20_risk_tiers.R: three risk tiers after a 1st stone, from aggregate results only. The pre-specified
## sensitivity/specificity tiers of the any-event logistic regression (all features), ICD-pair definition, frozen
## in the UK Biobank validation set:
##   Low (rule-out)  : predicted 5-y risk below the cut maximising Youden with sensitivity >= 90%
##   High (rule-in)  : at or above the cut maximising Youden with specificity >= 90%
##   Intermediate    : between the two
## A: Kaplan-Meier cumulative risk of >= 1 further stone (ml_21 / 07 cell 12a-ii curves)
## B: Nelson-Aalen mean cumulative number of further stones (participant-clustered CI)
## Reads outputs_icd_pair/models_slim/tier_cuts.csv, ukb_km_by_tier_curves.csv, km_by_tier_5yr_risk_any_event.csv,
## ukb_mcf_by_tier_curves.csv; aou_results/<ICD-pair set>/aou_km_by_tier_curves, aou_km_by_tier_5yr_risk,
## aou_mcf_by_tier_curves exports. Writes fig2_risk_tiers_km_mcf.{pdf,png} and fig2_risk_tiers_values.csv to report/.
## Run from ukb/ml/: Rscript reporting/20_risk_tiers.R
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
source("reporting/config_local.R")
OUT <- REPORT_DIR
A   <- file.path("aou_results", AOU_MODEL_SETS[["icd_pair"]])
U   <- UKB_SETS$icd_pair$out
af  <- function(base) file.path(A, sprintf("%s__%s.csv", base, AOU_MODEL_SETS[["icd_pair"]]))
KEY <- "glm_all_portable_from_eventAny_rec_def1"
COH <- c("UK Biobank (internal test)", "All of Us (external validation)")
pdf_dev <- function(filename, width, height, ...) grDevices::quartz(file = filename, type = "pdf", width = width, height = height)
TL  <- c(`Low (discharge)` = "Low risk", Intermediate = "Intermediate risk", `High (investigate)` = "High risk")
cut <- read.csv(file.path(U, "models_slim", "tier_cuts.csv")) %>% filter(key == KEY, scheme == "sens_spec")

km_u <- read.csv(file.path(U, "ukb_km_by_tier_curves.csv"))
km_a <- read.csv(af("aou_km_by_tier_curves"))
n_u  <- read.csv(file.path(U, "km_by_tier_5yr_risk_any_event.csv")) %>% filter(trained)
n_a  <- read.csv(af("aou_km_by_tier_5yr_risk")) %>% filter(key == KEY) %>% mutate(n = as.numeric(n))   # n is text elsewhere (suppressed cells)
mc_u <- read.csv(file.path(U, "ukb_mcf_by_tier_curves.csv"))
mc_a <- read.csv(af("aou_mcf_by_tier_curves"))

KMT <- "A  Cumulative risk of ≥1 further stone (%)"; MCT <- "B  Mean further stones per patient"
km <- bind_rows(km_u %>% mutate(cohort = COH[1]), km_a %>% mutate(cohort = COH[2])) %>%
  filter(key == KEY, from_event == 1, k == 1) %>% transmute(cohort, grp = TL[group], time, est = risk, lo, hi, type = KMT)
mc <- bind_rows(mc_u %>% mutate(cohort = COH[1]), mc_a %>% mutate(cohort = COH[2])) %>%
  filter(key == KEY) %>% transmute(cohort, grp = TL[group], time, est, lo, hi, type = MCT)
F2 <- bind_rows(km, mc) %>% filter(time <= 10) %>%
  mutate(col = factor(cohort, COH), grp = factor(grp, TL), type = factor(type, c(KMT, MCT)))

ns <- bind_rows(n_u %>% mutate(cohort = COH[1]), n_a %>% mutate(cohort = COH[2])) %>%
  filter(key == KEY, from_event == 1, k == 1) %>% transmute(cohort, grp = TL[tier], n, r5 = risk5, r5lo = lo95, r5hi = hi95)
m5 <- mc %>% group_by(cohort, grp) %>% slice_min(abs(time - 5), n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(cohort, grp, m5 = est, m5lo = lo, m5hi = hi)
V <- ns %>% left_join(m5, by = c("cohort", "grp")) %>% group_by(cohort) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(col = factor(cohort, COH), grp = factor(grp, TL)) %>% arrange(col, grp)
write.csv(V %>% select(cohort, grp, n, pct, r5, r5lo, r5hi, m5, m5lo, m5hi), file.path(OUT, "fig2_risk_tiers_values.csv"), row.names = FALSE)

## labels: one boxed block per cohort and panel, tiers in order
LK <- V %>% group_by(col) %>% summarise(type = factor(KMT, levels(F2$type)),
  lab = paste(sprintf("%-17s %4.1f%% (%.1f–%.1f)  n = %s (%.0f%%)", as.character(grp), r5, r5lo, r5hi,
                      formatC(n, big.mark = ",", format = "d"), pct), collapse = "\n"), .groups = "drop")
LM <- V %>% group_by(col) %>% summarise(type = factor(MCT, levels(F2$type)),
  lab = paste(sprintf("%-17s %.2f (%.2f–%.2f)", as.character(grp), m5, m5lo, m5hi), collapse = "\n"), .groups = "drop")

GCOL <- c(`Low risk` = "#1b9e77", `Intermediate risk` = "#e6a100", `High risk` = "#c0392b")
p <- ggplot(F2, aes(time, est, colour = grp, fill = grp)) +
  geom_hline(data = tibble(type = factor(KMT, levels(F2$type)), y = 20), aes(yintercept = y), linetype = "dashed", colour = "grey35") +
  geom_vline(xintercept = 5, linetype = "dotted", colour = "grey55") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
  geom_step(linewidth = 0.9) +
  geom_label(data = bind_rows(LK, LM), aes(x = 0.2, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.08, hjust = 0,
             size = 2.75, family = "mono", fill = "white", label.size = 0, lineheight = 1.0) +
  facet_grid(type ~ col, scales = "free_y", switch = "y") +
  scale_colour_manual(values = GCOL, name = NULL) + scale_fill_manual(values = GCOL, name = NULL) +
  scale_x_continuous(breaks = seq(0, 10, 2), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.45))) +
  labs(x = "Years from the 1st stone", y = NULL,
       title = "Three risk tiers after a 1st stone",
       subtitle = sprintf(paste0("Logistic regression (all features, any-event model), ICD-pair definition. Tiers frozen in UK Biobank: ",
                                 "low < %.1f%% predicted (sensitivity ≥ 90%%), high ≥ %.1f%% (specificity ≥ 90%%)"),
                          100 * cut$tier_low, 100 * cut$tier_high)) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.placement = "outside", strip.background = element_rect(fill = "grey95"),
        panel.spacing = unit(0.8, "lines"), strip.text = element_text(face = "bold"), strip.text.y.left = element_text(angle = 90),
        plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 9, colour = "grey30"),
        legend.position = "bottom")
ggsave(file.path(OUT, "fig2_risk_tiers_km_mcf.pdf"), p, width = 10.5, height = 8.5, device = pdf_dev)
ggsave(file.path(OUT, "fig2_risk_tiers_km_mcf.png"), p, width = 10.5, height = 8.5, dpi = 300, bg = "white", device = ragg::agg_png)
print(as.data.frame(V %>% select(cohort, grp, n, pct, r5, m5) %>% mutate(across(where(is.numeric), ~ round(.x, 2)))))
