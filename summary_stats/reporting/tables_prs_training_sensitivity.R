# What the training set chose, and the sensitivity analysis of how the ancestry-specific scores are combined.
# Training choices: the C+T clump window and p threshold (best training AUC for occurrence, best training PWP C for
# recurrence) and the learned weights that combine the ancestry-specific LDpred2-auto and PRS-CSx scores, per target
# ancestry and outcome. Sensitivity: the learned combination (primary) against ancestry-matched scoring (each person
# scored with the weights of their own ancestry's GWAS; SAS and MID with the EUR weights), the Updated MA's EUR-only
# LDpred2-auto weights and its PRS-CSx cross-population posterior (--meta), on the same test-set people, folds and models.
# Inputs: see R/prs_helpers.R (GRID_SENS rows of four_model_*_aou.csv), plus DIR_AOU_RES/prs_train_selection_aou.csv
# and prs_train_weights_aou.csv (09_prs_case_control section 8b). Outputs: DIR_FIGURES/prs/
# sensitivity_combination_vs_ancestry_matched.csv, supp_sensitivity_combination.pdf/.png, supp_train_ct_selection.csv,
# supp_train_combination_weights.csv. Run from summary_stats/reporting/: Rscript tables_prs_training_sensitivity.R
source("R/prs_helpers.R")

.e <- function(e, l, h, k = 2) ifelse(is.na(e), "–", sprintf(paste0("%.", k, "f (%.", k, "f–%.", k, "f)"), e, l, h))
.d <- function(e, l, h, k = 3) ifelse(is.na(e), "–", sprintf(paste0("%+.", k, "f (%+.", k, "f to %+.", k, "f)"), e, l, h))

# ---- Sensitivity: combining the ancestry-specific scores. Occurrence: OR per SD and ΔAUC against the null model;
# recurrence: PWP HR per SD and ΔC against the null model + EAU. Paired tests of the learned combination against each
# alternative are in updated_ma_pair_comparison.csv (tables_prs.R) ----
.sj <- function(d) d %>% inner_join(GRID_SENS, by = "source") %>% mutate(panel = factor(PANEL_LAB[panel], PANEL_LAB))
s_occ <- .sj(X_RAW$occ) %>% filter(model == "Null + PRS")
s_rec <- .sj(X_RAW$rec) %>% filter(model == "Null + EAU + PRS")
s_rc  <- .sj(X_RAW$rec_rc) %>% filter(comparison == "Null + EAU + PRS vs Null + EAU")
.k <- c("dataset", "method", "variant", "panel")
sens_t <- s_occ %>% transmute(dataset, method, variant, panel, `Occurrence OR per SD` = .e(OR_PRS, OR_PRS_lo, OR_PRS_hi),
                              `Occurrence ΔAUC` = .d(dAUC, dAUC_lo, dAUC_hi)) %>%
  full_join(s_rec %>% transmute(dataset, method, variant, panel,
                                `Recurrence HR per SD (null + EAU)` = .e(HR_PRS_pwp, HR_PRS_pwp_lo, HR_PRS_pwp_hi)), by = .k) %>%
  full_join(s_rc %>% transmute(dataset, method, variant, panel, `Recurrence ΔC (vs null + EAU)` = .d(dC_pwp, dC_pwp_lo, dC_pwp_hi)), by = .k) %>%
  arrange(dataset, method, panel, variant) %>%
  transmute(Score = paste(dataset, method, sep = " | "), Panel = panel, Scoring = variant,
            across(starts_with(c("Occurrence", "Recurrence")), ~ replace_na(.x, "–")))
write_csv(sens_t, file.path(OUT, "sensitivity_combination_vs_ancestry_matched.csv"))

VAR_COL <- c(`Learned combination (primary)` = "#0072B2", `Ancestry-matched` = "#D55E00", `EUR weights only` = "#009E73",
             `Cross-population posterior (--meta)` = "#CC79A7")
sens_d <- bind_rows(
  s_occ %>% transmute(dataset, method, variant, panel, cmp = "Occurrence: ΔAUC (vs null)", est = dAUC, lo = dAUC_lo, hi = dAUC_hi),
  s_rc %>% transmute(dataset, method, variant, panel, cmp = "Recurrence: ΔC (vs null + EAU)", est = dC_pwp, lo = dC_pwp_lo, hi = dC_pwp_hi)) %>%
  filter(is.finite(est), as.character(panel) %in% c("Trans-ancestry", "EUR", "AMR", "AFR", "EAS")) %>%
  mutate(score = factor(paste(dataset, method, sep = " | "), unique(paste(GRID_SENS$dataset, GRID_SENS$method, sep = " | "))),
         panel = fct_rev(droplevels(panel)), variant = factor(as.character(variant), names(VAR_COL)))
p_sens <- ggplot(sens_d, aes(est, panel, colour = variant)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", position = position_dodge(width = 0.7), linewidth = 0.45) +
  geom_point(position = position_dodge(width = 0.7), size = 1.8) +
  facet_grid(score ~ cmp, scales = "free_x") +
  scale_colour_manual(values = VAR_COL, name = NULL, drop = TRUE) + guides(colour = guide_legend(nrow = 2)) +
  labs(x = "Change in discrimination (95% CI)", y = NULL) + theme_bw(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"), strip.text.y = element_text(angle = 0))
ggsave(file.path(OUT, "supp_sensitivity_combination.pdf"), p_sens, width = 11, height = 7)
ggsave(file.path(OUT, "supp_sensitivity_combination.png"), p_sens, width = 11, height = 7, dpi = 300)

# ---- What the training set chose ----
TR_F <- setNames(file.path(RES_DIR, c("prs_train_selection_aou.csv", "prs_train_weights_aou.csv")), c("sel", "w"))
HAVE_TR <- !SYNTHETIC && all(file.exists(TR_F))
if (!HAVE_TR) message("prs_train_selection_aou.csv / prs_train_weights_aou.csv not found (09_prs_case_control section 8b): no training tables")
if (HAVE_TR) {
  # C+T: Updated MA, 250 and 500 kb x 8 thresholds; Cao et al. 2025, their three published thresholds (their clumping).
  # Occurrence by training AUC (null + score), recurrence by training Harrell's C (PWP gap time, null + score)
  .cell_lab <- function(x) ifelse(grepl("__ct", x), sub("^.*__ct(\\d+)_p(.*)$", "\\1 kb, p < \\2", x),
                                  sub("^ext_cao_ct_p(\\d)e(\\d)__extct$", "p < \\1e-\\2", x))
  sel <- read_csv(TR_F[["sel"]], show_col_types = FALSE) %>%
    transmute(Score = recode(score, newma_ct_tuned = "Updated MA | C+T", cao_ct_tuned = "Cao et al. 2025 | C+T"),
              Cell = .cell_lab(cell), `Training AUC (occurrence)` = sprintf("%.4f", train_AUC_occurrence),
              `Training C (recurrence, PWP)` = sprintf("%.4f", train_C_recurrence),
              `Chosen for occurrence` = ifelse(selected_occurrence, "✓", ""), `Chosen for recurrence` = ifelse(selected_recurrence, "✓", ""))
  write_csv(sel, file.path(OUT, "supp_train_ct_selection.csv"))
  # learned weights: coefficients of the ancestry-specific scores (each standardised within ancestry, training mean and
  # SD) in a joint model with the null covariates, per target ancestry and outcome. Fewer than 200 training cases or
  # recurrences: the all-ancestry weights are used; SAS and MID are always scored with the all-ancestry weights
  w <- read_csv(TR_F[["w"]], show_col_types = FALSE) %>%
    mutate(Score = recode(score, prscsx_newma_comb = "Updated MA | PRS-CSx", ldp_newma_comb = "Updated MA | LDpred2-auto",
                          prscsx_cao_comb = "Cao et al. 2025 | PRS-CSx"),
           Outcome = ifelse(outcome == "occurrence", "Occurrence", "Recurrence"),
           Target = ifelse(target == "ALL", "All ancestries", target),
           `Training cases / recurrences` = ifelse(train_events < 20, "<20", format(train_events, big.mark = ",")),
           Weights = ifelse(weights_used == "own", "Own", "All-ancestry weights"),
           weight = ifelse(is.na(weight), "–", sprintf("%.3f", weight)))
  w_t <- w %>% select(Score, Outcome, Target, `Training cases / recurrences`, Weights, component, weight) %>%
    pivot_wider(names_from = component, values_from = weight, names_prefix = "Weight on ") %>%
    mutate(Target = factor(Target, c("All ancestries", "EUR", "AFR", "AMR", "EAS"))) %>% arrange(Score, Outcome, Target)
  write_csv(w_t, file.path(OUT, "supp_train_combination_weights.csv"))
}
