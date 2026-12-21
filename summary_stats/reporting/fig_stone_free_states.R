# Forest plots of the stone-free bias analysis (09_prs_case_control section 10i) by stone-free state, for the PRS and
# EAU groups; all ancestries, primary scenario.
#   2-state: original statistic (observed) | if stone-free | if not stone-free (residual fragments)
#   3-state: original statistic | if stone-free | fragments < 4 mm | fragments >= 4 mm
# Bias-analysis estimates: median and 95% uncertainty interval over 1,000 replicates. Original statistic with its own
# 95% CI: the KM CI of sections 10d/10f, falling back to the participant bootstrap CI of 10i ("Original statistic" rows).
# Dashed line: the EAU 20% threshold.
# Inputs: DIR_AOU_RES/prs_splits_stonefree_qba_recurrence_aou.csv (10i), prs_splits_lowrisk5y_recurrence_aou.csv (10d),
# prs_splits_highrisk5y_recurrence_aou.csv (10f). Outputs: DIR_FIGURES/stone_free/ch6_stonefree_forest_{2,3}state_prs.{png,pdf},
# prs_splits_stonefree_qba_recurrence_aou_states_plotted.csv.
# Run from summary_stats/reporting/: Rscript fig_stone_free_states.R [prs_csv] [out_dir]
source("../config.R")
suppressMessages({ library(dplyr); library(readr); library(ggplot2); library(patchwork) })
a <- commandArgs(TRUE)
PRS_F <- if (length(a) >= 1) a[1] else file.path(DIR_AOU_RES, "prs_splits_stonefree_qba_recurrence_aou.csv")
FIG   <- if (length(a) >= 2) a[2] else file.path(DIR_FIGURES, "stone_free")
RES   <- DIR_AOU_RES
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
ST2 <- c("Original statistic", "If stone-free", "If not stone-free")
ST3 <- c("Original statistic", "If stone-free", "Fragments < 4 mm", "Fragments >= 4 mm")
COL <- c(`Original statistic` = "grey45", `If stone-free` = "#0072B2", `If not stone-free` = "#D55E00",
         `Fragments < 4 mm` = "#E69F00", `Fragments >= 4 mm` = "#CC3311")
SHP <- c(`Original statistic` = 21, `If stone-free` = 16, `If not stone-free` = 17, `Fragments < 4 mm` = 15, `Fragments >= 4 mm` = 18)
LAB <- c(`Stone-free` = "If stone-free", `Not stone-free` = "If not stone-free",
         `Fragments < 4 mm` = "Fragments < 4 mm", `Fragments >= 4 mm` = "Fragments >= 4 mm")

.forest <- function(d, facet, states, title, xmax = 1) {
  d <- d %>% filter(kind %in% states) %>% mutate(kind = factor(kind, states), dodge = factor(kind, rev(states)),
                                                few = !is.na(dv) & dv < DV_MIN)
  ggplot(d, aes(est, g, colour = kind, shape = kind, group = dodge, alpha = few)) +     # dodge reversed: original statistic on top
    geom_vline(xintercept = 0.20, linetype = "dashed", colour = "grey30") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.55, orientation = "y",
                  position = position_dodge(width = 0.75), na.rm = TRUE) +
    geom_point(size = 2, position = position_dodge(width = 0.75), fill = "white", na.rm = TRUE) +
    facet_wrap(facet, nrow = 1) +
    scale_x_continuous(labels = scales::percent, limits = c(0, xmax), breaks = seq(0, xmax, 0.2)) +
    scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.3), guide = "none") +
    labs(caption = if (any(d$few)) sprintf("Faded: fewer than %.0f%% of replicates valid (too few rows in the state within a replicate)", 100 * DV_MIN) else NULL) +
    scale_colour_manual(values = COL[states], name = NULL) + scale_shape_manual(values = SHP[states], name = NULL) +
    labs(x = "5-year recurrence risk (95% CI / uncertainty interval)", y = NULL, title = title) +
    guides(colour = guide_legend(reverse = FALSE), shape = guide_legend(reverse = FALSE)) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
          strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = 12))
}
DV_MIN <- 0.8   # share of valid replicates below which a point is faded
.save <- function(p, stem, w, h) for (ext in c("png", "pdf")) {
  f <- file.path(FIG, paste0(stem, ".", ext))
  if (ext == "png") ragg::agg_png(f, width = w, height = h, units = "in", res = 300) else grDevices::pdf(f, width = w, height = h)
  print(p); invisible(dev.off()) }
# with dodged estimates, the first level is drawn at the top of each group: put "Original" first, reverse the y order of groups
.rev_g <- function(x, lv) factor(x, rev(lv))

# ---- PRS (section 10i) ----------------------------------------------------------------------------------------
if (file.exists(PRS_F)) {
  q <- read_csv(PRS_F, show_col_types = FALSE) %>% filter(panel == "All ancestries", scenario == "primary", measure == "risk")
  stopifnot("state" %in% names(q))
  G <- c("Everyone", "EAU low", "EAU high", "Bottom 20%", "Bottom 5%", "Bottom 20% + EAU low", "Bottom 5% + EAU low", "Top 20% + EAU high")
  OC <- c("First recurrence" = "From the first stone", "Any event" = "From any stone")
  # observed KM risks with their CIs (10d / 10f), where the files are here
  obs_ci <- NULL
  if (file.exists(file.path(RES, "prs_splits_lowrisk5y_recurrence_aou.csv"))) {
    lr <- read_csv(file.path(RES, "prs_splits_lowrisk5y_recurrence_aou.csv"), show_col_types = FALSE) %>% filter(panel == "All ancestries")
    hr <- read_csv(file.path(RES, "prs_splits_highrisk5y_recurrence_aou.csv"), show_col_types = FALSE) %>% filter(panel == "All ancestries")
    pk <- function(d, e, gr, ct = NULL) { d <- d %>% filter(eau == e, group == gr); if (!is.null(ct)) d <- d %>% filter(abs(cut - ct) < 1e-9); d }
    obs_ci <- bind_rows(pk(hr, "EAU any", "Above 0%", 0) %>% mutate(g = "Everyone"), pk(lr, "EAU low", "Below 100%", 1) %>% mutate(g = "EAU low"),
                        pk(hr, "EAU high", "Above 0%", 0) %>% mutate(g = "EAU high"), pk(lr, "EAU any", "Q1 (bottom 20%)") %>% mutate(g = "Bottom 20%"),
                        pk(lr, "EAU any", "Below 5%", 0.05) %>% mutate(g = "Bottom 5%"), pk(lr, "EAU low", "Q1 (bottom 20%)") %>% mutate(g = "Bottom 20% + EAU low"),
                        pk(lr, "EAU low", "Below 5%", 0.05) %>% mutate(g = "Bottom 5% + EAU low"), pk(hr, "EAU high", "Q5 (top 20%)") %>% mutate(g = "Top 20% + EAU high")) %>%
      distinct(outcome, g, .keep_all = TRUE) %>% transmute(outcome, g, o_lo = risk5_lo, o_hi = risk5_hi, o_est = risk5)
  }
  qq <- q %>% filter(group_or_rule %in% G) %>% rename(g = group_or_rule)
  bo <- qq %>% filter(state == "Original statistic") %>% select(outcome, g, b_lo = lo, b_hi = hi)       # bootstrap CI (10i)
  ob <- qq %>% filter(state != "Original statistic") %>% distinct(outcome, g, observed) %>%
    transmute(outcome, g, est = observed, kind = "Original statistic", dv = NA_real_) %>% left_join(bo, by = c("outcome", "g"))
  if (!is.null(obs_ci)) ob <- ob %>% left_join(obs_ci, by = c("outcome", "g")) else ob <- ob %>% mutate(o_est = NA_real_, o_lo = NA_real_, o_hi = NA_real_)
  ob <- ob %>% mutate(km = is.finite(o_est) & abs(o_est - est) < 1e-6,                    # KM CI where it is the same estimate
                      lo = ifelse(km, o_lo, b_lo), hi = ifelse(km, o_hi, b_hi)) %>% select(outcome, g, est, lo, hi, kind, dv)
  stopifnot(all(is.finite(ob$lo)))                                                       # every original statistic has a CI
  d <- bind_rows(ob, qq %>% filter(state != "Original statistic") %>% transmute(outcome, g, est, lo, hi, kind = unname(LAB[state]), dv = draws_valid)) %>%
    mutate(g = .rev_g(g, G), outcome = factor(OC[outcome], OC))
  p2 <- .forest(d, ~outcome, ST2, "PRS and EAU groups: original statistic and adjusted for stone-free status")
  p3 <- .forest(d, ~outcome, ST3, "PRS and EAU groups: stone-free and residual fragment size")
  .save(p2, "ch6_stonefree_forest_2state_prs", 10, 6.5); .save(p3, "ch6_stonefree_forest_3state_prs", 10, 7)
  write_csv(d, file.path(FIG, sub("\\.csv$", "_states_plotted.csv", basename(PRS_F))))
  cat("PRS forest plots written\n")
}
