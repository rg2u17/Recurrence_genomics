# Figure 9: Nelson-Aalen mean cumulative recurrences from the index stone by PRS group (bottom 20%, middle 60%,
# top 20%; Updated MA, LDpred2-auto), all stone formers and within EAU low / high risk at the index stone.
# Inputs: DIR_AOU_RES/prs_splits_eauprs_nacurve_recurrence_aou.csv (09_prs_case_control section 10k2: participant-bootstrap
# CIs, every ancestry panel), used where present; otherwise prs_splits_recurrence_mcf_aou.csv (section 10b) and
# prs_splits_recurrence_mcf_eaucross_aou.csv (section 10g). Outputs: DIR_FIGURES/prs/fig_recurrence_na_prs_eau.*, recurrence_na_prs_eau_values.csv,
# supp_recurrence_na_prs_eau_by_ancestry*. Run from summary_stats/reporting/: Rscript fig09_na_prs_eau.R
source("R/prs_helpers.R")

NA_COL <- c(`Bottom 20%` = "#009E73", `Middle 60%` = "grey45", `Top 20%` = "#D55E00")
NAX_F <- file.path(RES_DIR, "prs_splits_recurrence_mcf_eaucross_aou.csv")
NAX <- if (!SYNTHETIC && file.exists(NAX_F)) read_csv(NAX_F, show_col_types = FALSE) else NULL
NA_RAW <- setNames(names(PANEL_LAB), PANEL_LAB)   # "Trans-ancestry" -> "All ancestries" (the notebook's panel name)
# section 10k2 exports every curve (PRS group, PRS group x EAU, EAU) for all four ancestry panels on a 0.05-year grid
# with participant-bootstrap CIs; where present it is used in place of 10b / 10g
NAB_F <- file.path(RES_DIR, "prs_splits_eauprs_nacurve_recurrence_aou.csv")
NAB <- if (!SYNTHETIC && file.exists(NAB_F)) read_csv(NAB_F, show_col_types = FALSE) %>% filter(is.finite(mcf)) %>%
  transmute(panel, split, group, time = years, est = mcf, lo = mcf_lo, hi = mcf_hi) else NULL
# one ancestry panel (label as in PANEL_LAB); the EAU-stratified panels need section 10k2 or 10g for that ancestry,
# otherwise the EAU groups are drawn as reference curves on the single "All stone formers" panel
.na9_data <- function(pan) {
  if (!is.null(NAB) && any(NAB$panel == NA_RAW[[pan]])) {
    nb <- NAB %>% filter(panel == NA_RAW[[pan]])
    na_all <- nb %>% filter(split == "PRS group") %>% transmute(strat = "All stone formers", group, time, est, lo, hi)
    nax <- nb %>% filter(split == "PRS group x EAU (index stone)") %>% tidyr::separate(group, c("group", "eau"), sep = " \\| ") %>%
      transmute(strat = paste0(eau, " risk (first stone)"), group, time, est, lo, hi)
    lv <- c("All stone formers", "EAU low risk (first stone)", "EAU high risk (first stone)")
    if (!nrow(nax)) lv <- lv[1]
    eau <- nb %>% filter(split == "EAU", group %in% c("EAU low risk", "EAU high risk")) %>% mutate(group = sub(" risk$", "", group))
    return(list(d = bind_rows(na_all, nax) %>% mutate(strat = factor(strat, lv), group = factor(group, names(NA_COL))),
                strat = lv, eau = eau))
  }
  na_all <- X$sp_mcf %>% filter(as.character(panel) == pan, dataset == "Updated MA", method == "LDpred2-auto", split == "Per SD") %>%
    transmute(strat = "All stone formers", group, time, est, lo, hi)
  nax <- if (!is.null(NAX)) NAX %>% filter(panel == NA_RAW[[pan]], split == "PRS group x EAU (index stone)")
  if (!is.null(nax) && nrow(nax)) {
    nax <- nax %>% tidyr::separate(group, c("group", "eau"), sep = " \\| ") %>%
      transmute(strat = paste0(eau, " risk (first stone)"), group, time, est, lo, hi)
    lv <- c("All stone formers", "EAU low risk (first stone)", "EAU high risk (first stone)")
    d <- bind_rows(na_all, nax)
  } else { d <- na_all; lv <- "All stone formers" }
  list(d = d %>% mutate(strat = factor(strat, lv), group = factor(group, names(NA_COL))), strat = lv,
       eau = X$sp_mcf %>% filter(as.character(panel) == pan, dataset == "Updated MA", method == "LDpred2-auto", split == "EAU (index stone)"))
}
.na9_plot <- function(pan, title = NULL) {
  z <- .na9_data(pan); if (!nrow(z$d)) return(NULL)
  na9 <- z$d; NA_STRAT <- z$strat
  lab9 <- na9 %>% group_by(strat, group) %>% slice_max(time, n = 1) %>% ungroup() %>% mutate(txt = sprintf("%.2f", est))
  ggplot(na9, aes(time, est, colour = group, fill = group)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) + geom_step(linewidth = 0.7) +
    { if (length(NA_STRAT) == 1) geom_step(data = z$eau %>% mutate(strat = factor("All stone formers", NA_STRAT)),
                                          aes(time, est, linetype = group), inherit.aes = FALSE, colour = "grey20", linewidth = 0.5) } +
    { if (length(NA_STRAT) == 1) scale_linetype_manual(values = c(`EAU low` = "dotted", `EAU high` = "dashed"), name = NULL) } +
    # end labels in one column just right of 10 years (curves stopping early get a leader line), repelled vertically,
    # so labels of curves ending at different times cannot overlap
    ggrepel::geom_text_repel(data = lab9, aes(label = txt), size = 3, direction = "y", nudge_x = 10.3 - lab9$time, hjust = 0,
                             box.padding = 0.15, force = 2, xlim = c(10.2, NA),
                             segment.size = 0.2, segment.colour = "grey60", min.segment.length = 0, seed = 1, show.legend = FALSE) +
    facet_wrap(~strat, nrow = 1) +
    scale_colour_manual(values = NA_COL, aesthetics = c("colour", "fill"), name = "PRS group") +
    scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 11.2)) +
    labs(x = "Years since the first stone", y = "Mean cumulative recurrences (95% CI)", title = title) + theme_bw(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
          strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
}
p_na9 <- .na9_plot(.TRANS); NA_W <- if (length(.na9_data(.TRANS)$strat) == 1) 6.5 else 12
ggsave(file.path(OUT, "fig_recurrence_na_prs_eau.pdf"), p_na9, width = NA_W, height = 5)
ggsave(file.path(OUT, "fig_recurrence_na_prs_eau.png"), p_na9, width = NA_W, height = 5, dpi = 300)
.na9_vals <- function(pan) .na9_data(pan)$d %>% filter(abs(time - 5) < 1e-9 | abs(time - 10) < 1e-9) %>% arrange(strat, group, time)
write_csv(.na9_vals(.TRANS), file.path(OUT, "recurrence_na_prs_eau_values.csv"))
# supplementary: each ancestry (EAU panels where section 10k2 or 10g has that ancestry, otherwise EAU as reference curves)
NA_PANELS <- intersect(SUPP_ANC, as.character(unique(X$sp_mcf$panel)))
.save_by_anc(setNames(lapply(NA_PANELS, function(pan) .na9_plot(pan, pan)), NA_PANELS), "supp_recurrence_na_prs_eau_by_ancestry", 12, 5)
write_csv(bind_rows(lapply(NA_PANELS, function(pan) .na9_vals(pan) %>% mutate(panel = pan, .before = 1))),
          file.path(OUT, "supp_recurrence_na_prs_eau_by_ancestry_values.csv"))
