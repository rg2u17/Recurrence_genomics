# Stone-free bias analysis figure: 5-year recurrence risk and de-escalation net benefit if stone-free (09_prs_case_control
# section 10i). Trans-ancestry, primary scenario.
#   A. 5-year recurrence risk by group, observed (KM, 95% CI; sections 10d/10f) against the estimate in stone-free episodes
#      (median, 95% uncertainty interval over 1,000 replicates), from the first stone and from any stone; dashed = 20%.
#      Right-hand label: share of replicates below 20%.
#   B. Net benefit of the two de-escalation rules minus following up everyone, 10-30% thresholds: observed (95% CI,
#      1,000 participant bootstrap replicates; section 10h) against stone-free episodes (section 10i).
# Inputs: DIR_AOU_RES/prs_splits_stonefree_qba_recurrence_aou.csv (10i), prs_splits_lowrisk5y_recurrence_aou.csv (10d),
# prs_splits_highrisk5y_recurrence_aou.csv (10f), prs_splits_dca_rule_boot_recurrence_aou.csv (10h).
# Outputs: DIR_FIGURES/stone_free/ch6_stonefree_bias_analysis.{png,pdf}, ch6_stonefree_bias_analysis_values.csv.
# Run from summary_stats/reporting/: Rscript fig_stone_free_bias_analysis.R
source("../config.R")
suppressMessages({ library(dplyr); library(readr); library(ggplot2); library(patchwork) })
RES <- DIR_AOU_RES
FIG <- file.path(DIR_FIGURES, "stone_free"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
q  <- read_csv(file.path(RES, "prs_splits_stonefree_qba_recurrence_aou.csv"), show_col_types = FALSE) %>% filter(panel == "All ancestries", scenario == "primary") %>%
  { if ("state" %in% names(.)) filter(., is.na(state) | state == "Stone-free") else . }   # stone-free rows of the 2/3-state file
lr <- read_csv(file.path(RES, "prs_splits_lowrisk5y_recurrence_aou.csv"), show_col_types = FALSE) %>% filter(panel == "All ancestries")
hr <- read_csv(file.path(RES, "prs_splits_highrisk5y_recurrence_aou.csv"), show_col_types = FALSE) %>% filter(panel == "All ancestries")
bt <- read_csv(file.path(RES, "prs_splits_dca_rule_boot_recurrence_aou.csv"), show_col_types = FALSE) %>% filter(panel == "All ancestries") %>%
  filter(round(threshold, 2) %in% c(0.10, 0.15, 0.20, 0.25, 0.30))   # 10h runs the full 5-50% grid; panel B shows five thresholds

# ---- A: observed KM risks with CIs, matched to the bias-analysis groups ----------------------------------------
pick <- function(d, eau, grp, cut = NULL) {
  d <- d %>% filter(eau == !!eau, group == !!grp); if (!is.null(cut)) d <- d %>% filter(abs(cut - !!cut) < 1e-9); d
}
obs <- bind_rows(
  pick(hr, "EAU any",  "Above 0%", 0)            %>% mutate(g = "Everyone"),
  pick(lr, "EAU low",  "Below 100%", 1)          %>% mutate(g = "EAU low"),
  pick(hr, "EAU high", "Above 0%", 0)            %>% mutate(g = "EAU high"),
  pick(lr, "EAU any",  "Q1 (bottom 20%)")        %>% mutate(g = "Bottom 20%"),
  pick(lr, "EAU any",  "Below 5%", 0.05)         %>% mutate(g = "Bottom 5%"),
  pick(lr, "EAU low",  "Q1 (bottom 20%)")        %>% mutate(g = "Bottom 20% + EAU low"),
  pick(lr, "EAU low",  "Below 5%", 0.05)         %>% mutate(g = "Bottom 5% + EAU low"),
  pick(hr, "EAU high", "Q5 (top 20%)")           %>% mutate(g = "Top 20% + EAU high")) %>%
  distinct(outcome, g, .keep_all = TRUE) %>%
  transmute(outcome, g, est = risk5, lo = risk5_lo, hi = risk5_hi, kind = "Observed")
sf <- q %>% filter(measure == "risk") %>%
  transmute(outcome, g = group_or_rule, est, lo, hi, kind = "If stone-free (bias analysis)", p20 = share_below_20, observed)
# the observed points must be the ones the bias analysis started from
chk <- inner_join(obs, sf, by = c("outcome", "g")); stopifnot(nrow(chk) >= 10, max(abs(chk$est.x - chk$observed)) < 1e-6)
G <- c("Everyone", "EAU low", "EAU high", "Bottom 20%", "Bottom 5%", "Bottom 20% + EAU low", "Bottom 5% + EAU low", "Top 20% + EAU high")
OC <- c("First recurrence" = "From the first stone", "Any event" = "From any stone")
a <- bind_rows(obs, sf %>% select(-observed)) %>% filter(g %in% G) %>%
  semi_join(sf %>% filter(g %in% G), by = c("outcome", "g")) %>%                 # groups too small in one outcome stay out
  mutate(g = factor(g, rev(G)), outcome = factor(OC[outcome], OC),
         kind = factor(kind, c("Observed", "If stone-free (bias analysis)")))
lab <- sf %>% filter(g %in% G) %>% mutate(g = factor(g, rev(G)), outcome = factor(OC[outcome], OC),
                                          txt = sprintf("%.0f%%", 100 * p20))
COL <- c(Observed = "grey55", `If stone-free (bias analysis)` = "#0072B2")
pA <- ggplot(a, aes(est, g, colour = kind)) +
  geom_vline(xintercept = 0.20, linetype = "dashed", colour = "grey30") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6, position = position_dodge(width = 0.6)) +
  geom_point(aes(shape = kind), size = 2.2, position = position_dodge(width = 0.6), fill = "white") +
  geom_text(data = lab, aes(x = 0.585, y = g, label = txt), inherit.aes = FALSE, size = 3, colour = "#0072B2", hjust = 1) +
  facet_wrap(~outcome, nrow = 1) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 0.59), breaks = seq(0, 0.5, 0.1)) +
  scale_colour_manual(values = COL, name = NULL) + scale_shape_manual(values = c(21, 16), name = NULL) +
  labs(x = "5-year recurrence risk (95% CI / uncertainty interval)", y = NULL,
       title = "A. 5-year recurrence risk by group", subtitle = "Right: share of bias-analysis replicates below the EAU 20% threshold") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9, colour = "grey30"))

# ---- B: de-escalation net benefit minus following up everyone ------------------------------------------------
RL <- c("bottom 5%" = "Follow up all except bottom 5% PRS + EAU low", "bottom 20%" = "Follow up all except bottom 20% PRS + EAU low")
b <- bind_rows(
  bt %>% transmute(rule = ifelse(grepl("bottom 20%", rule), RL[["bottom 20%"]], RL[["bottom 5%"]]), threshold,
                   est = delta, lo = delta_lo, hi = delta_hi, kind = "Observed"),
  q %>% filter(measure == "delta", group_or_rule %in% RL) %>%
    transmute(rule = group_or_rule, threshold, est, lo, hi, kind = "If stone-free (bias analysis)")) %>%
  mutate(rule = factor(rule, RL), kind = factor(kind, levels(a$kind)))
pB <- ggplot(b, aes(threshold, est, colour = kind)) +
  geom_hline(yintercept = 0, colour = "grey30") + geom_vline(xintercept = 0.20, linetype = "dotted", colour = "grey30") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.6, position = position_dodge(width = 0.02)) +
  geom_point(aes(shape = kind), size = 2.2, position = position_dodge(width = 0.02), fill = "white") +
  facet_wrap(~rule, nrow = 1, scales = "free_y") +
  scale_x_continuous(labels = scales::percent, breaks = seq(0.10, 0.30, 0.05)) +
  scale_colour_manual(values = COL, name = NULL) + scale_shape_manual(values = c(21, 16), name = NULL) +
  labs(x = "Threshold 5-year recurrence risk (any event)", y = "Net benefit minus\nfollowing up everyone",
       title = "B. De-escalation rules: net benefit against following up everyone") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold", size = 9), plot.title = element_text(face = "bold"))

p <- pA / pB + plot_layout(heights = c(1.35, 1), guides = "collect") & theme(legend.position = "bottom")
for (ext in c("png", "pdf")) {
  f <- file.path(FIG, paste0("ch6_stonefree_bias_analysis.", ext))
  if (ext == "png") ragg::agg_png(f, width = 10, height = 9, units = "in", res = 300) else grDevices::pdf(f, width = 10, height = 9)
  print(p); invisible(dev.off())
}
write_csv(bind_rows(a %>% mutate(panel = "A"), b %>% mutate(panel = "B")), file.path(FIG, "ch6_stonefree_bias_analysis_values.csv"))
cat("wrote", file.path(FIG, "ch6_stonefree_bias_analysis.{png,pdf}"), "\n")
