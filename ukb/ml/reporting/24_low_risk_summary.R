## 24_low_risk_summary.R: low-risk summary figure: does any low-risk group fall below a 20% 5-year recurrence
## risk, and does not following up that group beat following up everyone?
## A  Forest: 5-year risk of >= 1 further stone (95% CI) in each group, by population (each population has its
##    own "everyone" and "EAU low risk" reference):
##      UK Biobank, ML test split          : everyone | EAU low | ML low-risk group
##      All of Us, ML validation           : everyone | EAU low | ML low-risk group
##      All of Us, genotyped (PRS)         : everyone | EAU low | PRS bottom 5% + EAU low
##    Columns: after the 1st stone | after any stone (every starting stone pooled).
## B  Decision curves after any stone: net benefit of following up everyone except the low-risk group, minus
##    that of following up everyone, for the ML group, the EAU version of the same rule (= follow up EAU high
##    risk only) and the PRS group, per population. Positive = better than following up everyone.
## ML low-risk group = any-event logistic regression (all features) below the rule-out cut frozen in UK Biobank
## (ml_22; the 'Low (discharge)' tier of reporting/20_risk_tiers.R).
## Estimators:
##   UK Biobank: Kaplan-Meier 5-y risk in each group (timing from the AG intervals as ml_21), Greenwood CI;
##     any stone = size-weighted mixture of the 1st-4th stone estimates.
##   All of Us everyone / EAU low: 07 cell 10j head-to-head export (IPCW; EAU low = 1 - NPV).
##   All of Us ML low: Kaplan-Meier tier risk (07 cell 12a); any stone = size-weighted mixture of the 1st-4th
##     stone curves.
##   PRS: the 5-year risk-group values of summary_stats/reporting/fig07a_risk_groups_5y.R (Kaplan-Meier) and the
##     IPCW decision curves of 09_prs_case_control (section 10c; rule bootstrap, section 10h).
## For a yes/no rule that skips follow-up in group g (share p, risk r), net benefit minus following up everyone
## = p * [(1 - r) * t / (1 - t) - r]: positive exactly when the threshold t exceeds the group's risk r.
## Reads cache_icd_pair/11_predictions.rds, 07b_clean_dr.csv, 04_ag_intervals.csv (participant level, summarised
## to group risks here); outputs_icd_pair/models_slim/tier_cuts.csv; aou_results/<ICD-pair set>/
## aou_eau_head_to_head and aou_km_by_tier_5yr_risk exports; PRS_AOU_DIR/prs_splits_dca_recurrence_aou.csv,
## prs_splits_dca_rule_boot_recurrence_aou.csv and PRS_RISK5_FILE (reporting/config_local.R).
## Writes fig_ch6_lowrisk_summary.{pdf,png}, fig_ch6_lowrisk_values.csv, fig_ch6_dca_at20.csv to report/.
## Run from ukb/ml/: Rscript reporting/24_low_risk_summary.R
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
set.seed(20261209)
source("reporting/config_local.R")
OUT  <- REPORT_DIR; dir.create(OUT, showWarnings = FALSE)
AOU  <- file.path("aou_results", AOU_MODEL_SETS[["icd_pair"]])
PRSD <- file.path(PRS_AOU_DIR, "prs_splits_dca_recurrence_aou.csv")
F7A  <- PRS_RISK5_FILE
UC   <- UKB_SETS$icd_pair$cache
af   <- function(base) file.path(AOU, sprintf("%s__%s.csv", base, AOU_MODEL_SETS[["icd_pair"]]))
KEY  <- "glm_all_portable_from_eventAny_rec_def1"
CUT  <- read.csv(file.path(UKB_SETS$icd_pair$out, "models_slim", "tier_cuts.csv")) %>% filter(key == KEY, scheme == "sens_spec") %>% pull(tier_low)
stopifnot(length(CUT) == 1, abs(CUT - 0.0930) < 1e-3)
pdf_dev <- function(filename, width, height, ...) grDevices::quartz(file = filename, type = "pdf", width = width, height = height)
POP <- c(ukb = "UK Biobank\nML test set (Ch 5)", aou = "All of Us\nML validation (Ch 5)", prs = "All of Us\ngenotyped (Ch 4)")
GRP <- c("Everyone", "EAU low risk", "ML low-risk group", "PRS bottom 5% + EAU low")
PAN <- c(first = "After the 1st stone", any = "After any stone")

## ---- UK Biobank: from the test-split prediction cache (aggregated here) ----
pr  <- readRDS(file.path(UC, "11_predictions.rds"))
pr  <- pr[pr$key == KEY & pr$kind == "binary" & pr$cohort == "UKB (MA PRS)", ]
eau <- data.table::fread(file.path(UC, "07b_clean_dr.csv"), select = c("participant_id", "eau_high"))
pr$participant_id <- as.character(pr$participant_id); eau$participant_id <- as.character(eau$participant_id)
pr  <- merge(pr, eau, by = "participant_id")        # as run_eau_head_to_head_ukb.R
## Kaplan-Meier 5-y risk, as the risk-tier figure. Timing from the AG intervals as ml_21_km_by_tier.R
## (same helpers): from starting stone j, time to the next stone, censored at end of follow-up. After any
## stone = size-weighted mixture of the 1st-4th stone estimates (as for All of Us ML low).
source("R/ml_21_km_by_tier.R")                      # .event_times(), .surv_from()
et <- .event_times(data.table::fread(file.path(UC, "04_ag_intervals.csv")))
km_j <- function(j) {
  d  <- pr[pr$from_event == j, c("participant_id", "pred", "eau_high")]
  sv <- merge(as.data.frame(.surv_from(et, j, 1)), d, by = "participant_id")
  g  <- list(Everyone = rep(TRUE, nrow(sv)), `EAU low risk` = sv$eau_high %in% 0, `ML low-risk group` = sv$pred < CUT)
  bind_rows(lapply(names(g), function(gn) {
    if (!any(g[[gn]])) return(tibble(j = j, grp = gn, n = 0L, N = nrow(sv), r = 0, se = 0))   # empty: zero weight
    f <- survival::survfit(survival::Surv(time, status) ~ 1, data = sv[g[[gn]], ])
    s5 <- summary(f, times = 5, extend = TRUE)
    tibble(j = j, grp = gn, n = sum(g[[gn]]), N = nrow(sv), r = 100 * (1 - s5$surv), se = 100 * s5$std.err)
  }))
}
KMJ <- bind_rows(lapply(1:4, km_j))
ukb_rows <- bind_rows(
  KMJ %>% filter(j == 1) %>% mutate(panel = "first"),
  KMJ %>% group_by(grp) %>% mutate(w = n / sum(n)) %>%
    summarise(r = sum(w * r), se = sqrt(sum(w^2 * se^2)), n = sum(n), N = sum(N), .groups = "drop") %>% mutate(panel = "any")) %>%
  transmute(pop = "ukb", panel, grp, n, p = n / N, r, lo = pmax(0, r - 1.96 * se), hi = r + 1.96 * se)
print(ukb_rows)
rm(pr)

## ---- All of Us, ML cohort ----
h2h <- read.csv(af("aou_eau_head_to_head")) %>%
  filter(population == "all ancestries", version == "UKB model as is", metric %in% c("prevalence", "eau_flagged", "eau_npv")) %>%
  distinct(panel, metric, .keep_all = TRUE)
hv <- function(pn, m) h2h %>% filter(panel == pn, metric == m)
aou_ref <- bind_rows(lapply(names(PAN), function(pn) {
  P <- c(first = "1st stone", any = "Any starting stone (pooled)")[[pn]]
  pv <- hv(P, "prevalence"); fl <- hv(P, "eau_flagged"); nv <- hv(P, "eau_npv")
  tibble(pop = "aou", panel = pn, grp = c("Everyone", "EAU low risk"),
         n = c(pv$n_rows, round(pv$n_rows * (1 - fl$est))), p = c(1, 1 - fl$est),
         r = 100 * c(pv$est, 1 - nv$est), lo = 100 * c(pv$lo, 1 - nv$hi), hi = 100 * c(pv$hi, 1 - nv$lo))
}))
tk <- read.csv(af("aou_km_by_tier_5yr_risk")) %>% filter(key == KEY, k == 1) %>% mutate(n = as.numeric(n)) %>%
  mutate(se = (hi95 - lo95) / (2 * 1.96))
mix <- function(x) {
  N <- sum(x$n); low <- x %>% filter(tier == "Low (discharge)"); w <- low$n / sum(low$n)
  r <- sum(w * low$risk5); se <- sqrt(sum(w^2 * low$se^2))
  tibble(pop = "aou", grp = "ML low-risk group", n = sum(low$n), p = sum(low$n) / N, r = r, lo = r - 1.96 * se, hi = r + 1.96 * se)
}
aou_rows <- bind_rows(aou_ref, mix(tk %>% filter(from_event == 1)) %>% mutate(panel = "first"),
                      mix(tk) %>% mutate(panel = "any"))

## ---- All of Us, genotyped (PRS) ----
f7 <- read.csv(F7A)
fv <- function(o, e, c) f7 %>% filter(outcome == o, eau == e, abs(cut - c) < 1e-9)
prs_rows <- bind_rows(lapply(names(PAN), function(pn) {
  o <- c(first = "First event", any = "Any event")[[pn]]
  x <- bind_rows(fv(o, "EAU any", 1), fv(o, "EAU low", 1), fv(o, "EAU low", 0.05))
  tibble(pop = "prs", panel = pn, grp = c("Everyone", "EAU low risk", "PRS bottom 5% + EAU low"),
         r = x$risk5, lo = x$lo, hi = x$hi)
}))

A <- bind_rows(ukb_rows, aou_rows, prs_rows) %>%
  mutate(Population = factor(unname(POP[pop]), unname(POP)), panel_lab = factor(unname(PAN[panel]), unname(PAN)),
         grp = factor(grp, rev(GRP)), Cohort = ifelse(pop == "ukb", "UK Biobank", "All of Us"),
         below20 = hi < 20)
write.csv(A %>% select(pop, panel, grp, n, p, r, lo, hi), file.path(OUT, "fig_ch6_lowrisk_values.csv"), row.names = FALSE)
SUP <- A %>% filter(is.na(r)) %>% mutate(lab = "suppressed (<20 people)")

## ---- B: decision curves, after any stone ----
TT <- seq(0.05, 0.50, by = 0.01)
dnb <- function(p, r, t) p * ((1 - r) * t / (1 - t) - r)
form <- A %>% filter(panel == "any", grp != "Everyone", !is.na(p)) %>%
  tidyr::expand_grid(t = TT) %>%
  mutate(y = dnb(p, r / 100, t), ylo = dnb(p, hi / 100, t), yhi = dnb(p, lo / 100, t)) %>%
  select(pop, grp, t, y, ylo, yhi)
pd <- data.table::fread(PRSD) %>% filter(panel == "All ancestries", threshold %in% round(TT, 2)) %>%
  filter(model %in% c("Treat all", "Rule: EAU high risk", "Rule: all except low-risk PRS + EAU low (bottom 5%)")) %>%
  select(threshold, model, net_benefit) %>% tidyr::pivot_wider(names_from = model, values_from = net_benefit)
## PRS, EAU rule: the IPCW curve is exactly p * (t - r) / (1 - t); back out the EAU-low share p and IPCW
## risk r, and give it the same kind of band as the other EAU curves (risk 95% CI, share fixed), using the
## half-width of the Kaplan-Meier CI for EAU low in PRS_RISK5_FILE.
ye  <- pd$`Rule: EAU high risk` - pd$`Treat all`
fe  <- lm(I(ye * (1 - pd$threshold)) ~ pd$threshold); p_e <- unname(coef(fe)[2]); r_e <- -unname(coef(fe)[1]) / p_e
stopifnot(max(abs(resid(fe))) < 1e-9)
hw_e <- with(fv("Any event", "EAU low", 1), (hi - lo) / 2) / 100
prs_b <- bind_rows(
  tibble(pop = "prs", grp = "EAU low risk", t = pd$threshold, y = ye,
         ylo = dnb(p_e, r_e + hw_e, pd$threshold), yhi = dnb(p_e, r_e - hw_e, pd$threshold)),
  tibble(pop = "prs", grp = "PRS bottom 5% + EAU low", t = pd$threshold,
         y = pd$`Rule: all except low-risk PRS + EAU low (bottom 5%)` - pd$`Treat all`))
## PRS, bottom 5% rule: participant-clustered bootstrap CIs (B = 1000) from the rule bootstrap of
## 09_prs_case_control (section 10h), drawn as a ribbon. If the bootstrap file covers every threshold of the
## curve the ribbon is computed at every threshold; otherwise it is joined linearly between the thresholds
## present. The caption follows the file.
PRSB <- sub("prs_splits_dca_recurrence_aou.csv", "prs_splits_dca_rule_boot_recurrence_aou.csv", PRSD, fixed = TRUE)
pb <- read.csv(PRSB) %>% filter(panel == "All ancestries", rule == "Follow up all except low-risk PRS + EAU low (bottom 5%)") %>%
  transmute(pop = "prs", grp = "PRS bottom 5% + EAU low", t = threshold, y = delta, ylo = delta_lo, yhi = delta_hi, n_boot = B)
chk <- inner_join(pb, prs_b %>% filter(grp == "PRS bottom 5% + EAU low") %>% mutate(t = round(t, 2)), by = "t")
stopifnot(nrow(chk) == nrow(pb), max(abs(chk$y.x - chk$y.y)) < 1e-9)    # bootstrap point estimates = curve
B <- bind_rows(form, prs_b) %>%
  mutate(Population = factor(unname(POP[pop]), unname(POP)),
         Rule = factor(c(`EAU low risk` = "Skip follow-up: EAU low risk", `ML low-risk group` = "Skip follow-up: ML low-risk group",
                         `PRS bottom 5% + EAU low` = "Skip follow-up: PRS bottom 5% + EAU low")[as.character(grp)],
                       c("Skip follow-up: EAU low risk", "Skip follow-up: ML low-risk group", "Skip follow-up: PRS bottom 5% + EAU low")))
## values at the 20% threshold (net follow-ups avoided per 1,000 = dNB * (1 - t) / t * 1000)
PB_FULL <- all(round(TT, 2) %in% round(pb$t, 2))
PB_TXT  <- if (PB_FULL) "computed at every threshold" else
  sprintf("computed at %s%% and joined linearly; no band outside %.0f–%.0f%%",
          paste(round(100 * sort(pb$t)), collapse = ", "), 100 * min(pb$t), 100 * max(pb$t))
PB <- pb %>% mutate(Population = factor(unname(POP[pop]), unname(POP)),
                    Rule = factor("Skip follow-up: PRS bottom 5% + EAU low", levels(B$Rule)))
at20 <- B %>% filter(abs(t - 0.20) < 1e-9) %>%
  left_join(pb %>% filter(abs(t - 0.20) < 1e-9) %>% select(pop, grp, blo = ylo, bhi = yhi), by = c("pop", "grp")) %>%
  mutate(ylo = coalesce(ylo, blo), yhi = coalesce(yhi, bhi)) %>%
  mutate(fu_avoided_per1000 = 1000 * y * 0.8 / 0.2, dnb_lo = ylo, dnb_hi = yhi)
write.csv(at20 %>% select(pop, grp, dnb = y, dnb_lo, dnb_hi, fu_avoided_per1000), file.path(OUT, "fig_ch6_dca_at20.csv"), row.names = FALSE)

## ---- plot ----
TH <- theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey95"), strip.text = element_text(face = "bold"),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1),
        panel.grid.minor = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 13), plot.subtitle = element_text(colour = "grey30"))
CC <- c(`UK Biobank` = "#1b9e77", `All of Us` = "#d95f02")
pA <- ggplot(A %>% filter(!is.na(r)), aes(y = grp)) +
  annotate("rect", xmin = -Inf, xmax = 20, ymin = -Inf, ymax = Inf, fill = "#A6D96A", alpha = 0.2) +
  annotate("rect", xmin = 20, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#F4A3A3", alpha = 0.2) +
  geom_vline(xintercept = 20, linetype = "dashed", colour = "grey30", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = pmax(lo, 0), xmax = hi, colour = Cohort), height = 0.25, linewidth = 0.9) +
  geom_point(aes(x = r, colour = Cohort, shape = Cohort), size = 3.2) +
  geom_text(aes(x = 52, label = sprintf("%.1f%% (%.1f–%.1f)", r, lo, hi)), hjust = 1, size = 3, colour = "grey20") +
  geom_text(data = SUP, aes(x = 2, y = grp, label = lab), hjust = 0, size = 3, colour = "grey40", fontface = "italic") +
  facet_grid(Population ~ panel_lab, scales = "free_y", space = "free_y", switch = "y") +
  scale_colour_manual(values = CC, name = NULL) + scale_shape_manual(values = c(`UK Biobank` = 16, `All of Us` = 17), name = NULL) +
  scale_x_continuous(limits = c(0, 52), breaks = seq(0, 50, 10), labels = function(x) paste0(x, "%")) +
  labs(x = "5-year risk of ≥1 further stone (95% CI)", y = NULL, title = "A  Who falls below a 20% 5-year recurrence risk?") +
  TH + theme(legend.position = "none")
RC <- c(`Skip follow-up: EAU low risk` = "grey25", `Skip follow-up: ML low-risk group` = "#d95f02",
        `Skip follow-up: PRS bottom 5% + EAU low` = "#0072B2")
pB <- ggplot(B, aes(t, y, colour = Rule, fill = Rule)) +
  geom_hline(yintercept = 0, colour = "grey55", linetype = "dashed") +
  geom_vline(xintercept = 0.20, linetype = "dotted", colour = "grey30") +
  geom_ribbon(aes(ymin = ylo, ymax = yhi), alpha = 0.12, colour = NA, na.rm = TRUE) +
  geom_line(linewidth = 0.8) +
  geom_ribbon(data = PB, aes(x = t, ymin = ylo, ymax = yhi), inherit.aes = FALSE, fill = RC[[3]], alpha = 0.15) +
  annotate("text", x = 0.205, y = Inf, label = "20%", hjust = 0, vjust = 1.4, size = 3, colour = "grey30") +
  facet_grid(. ~ Population) +
  scale_colour_manual(values = RC, name = NULL) + scale_fill_manual(values = RC, name = NULL) +
  scale_x_continuous(labels = scales::percent, breaks = seq(0.1, 0.5, 0.1)) +
  coord_cartesian(ylim = c(-0.06, 0.06)) +
  labs(x = "Threshold 5-year recurrence risk (after any stone)", y = NULL,
       title = "B  Does skipping follow-up in the low-risk group beat following up everyone?",
       subtitle = "Net benefit minus following up everyone (above 0 = better than following up everyone)") +
  TH + guides(colour = guide_legend(nrow = 1))
p <- pA / pB + plot_layout(heights = c(1.35, 1)) +
  plot_annotation(caption = paste(strwrap(paste0(
    "A: each population has its own 'everyone' and 'EAU low risk' rows; the populations differ, so compare groups within a population. ",
    "Green zone: below 20%. ML low-risk group: logistic regression (all features, any-event model) below the rule-out cut frozen in UK Biobank ",
    "(ICD-pair definition). UK Biobank: Kaplan–Meier (as the Fig 2 low tier; after any stone: 1st–4th stone estimates combined by size). All of Us ML cohort: everyone and EAU low IPCW; ",
    "ML low-risk group Kaplan–Meier (after any stone: 1st–4th stone curves combined by size). PRS: chapter 4 (Kaplan–Meier; ",
    "PRS bottom 5% + EAU low after the 1st stone suppressed, <20 people). ",
    "B: net benefit of following up everyone except the low-risk group, minus that of following up everyone; above 0 = better than ",
    "following up everyone. ML and EAU curves from each group's share and risk (shaded: 95% CI from the group's risk, share held fixed); ",
    "PRS curves from chapter 4's IPCW decision curves (EAU: shaded the same way, using chapter 4's Kaplan–Meier CI for EAU low; ",
    "PRS bottom 5% + EAU low: participant-clustered bootstrap 95% CI, 1,000 resamples, ", PB_TXT, "). Dotted line: 20% threshold."), width = 150), collapse = "\n"),
    theme = theme(plot.caption = element_text(hjust = 0, colour = "grey30", size = 8)))
ggsave(file.path(OUT, "fig_ch6_lowrisk_summary.pdf"), p, width = 12, height = 11, device = pdf_dev)
ggsave(file.path(OUT, "fig_ch6_lowrisk_summary.png"), p, width = 12, height = 11, dpi = 300, bg = "white", device = ragg::agg_png)
print(A %>% select(pop, panel, grp, n, p, r, lo, hi), n = 50)
print(at20)
