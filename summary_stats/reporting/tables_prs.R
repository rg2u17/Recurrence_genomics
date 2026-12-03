# PRS comparison tables: the four-model tables (AUC / dAUC, per-SD OR and HR against the null, C-index), the PRS
# splits tables (OR / HR by coding, against the null, sensitivity / specificity), the paired Updated MA comparison and
# the Updated MA against previously published scores. Inputs: see R/prs_helpers.R, plus four_model_pair_compare_aou.csv
# (section 9c), prs_splits_ratio_compare_aou.csv (10e) and prs_splits_recurrence_diag_aou.csv where present.
# Outputs: CSVs in DIR_FIGURES/prs/. Run from summary_stats/reporting/: Rscript tables_prs.R
source("R/prs_helpers.R")

.e <- function(e, l, h, k = 2) ifelse(is.na(e), "–", sprintf(paste0("%.", k, "f (%.", k, "f–%.", k, "f)"), e, l, h))
.d <- function(e, l, h, k = 3) ifelse(is.na(e), "–", sprintf(paste0("%+.", k, "f (%+.", k, "f to %+.", k, "f)"), e, l, h))
.p <- function(p) ifelse(is.na(p), "–", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p)))
.n <- function(n) ifelse(is.na(n), "<20", trimws(format(n, big.mark = ",")))
.pc <- function(e, l, h) ifelse(is.na(e), "–", sprintf("%.0f%% (%.0f–%.0f)", 100 * e, 100 * l, 100 * h))

# ---- Paired AUC / C differences, same method and people (9c): the Updated MA against Cao et al. 2025, and the Updated
# MA's learned combination against ancestry-matched scoring and the EUR-only / cross-population posterior score ----
PC_F <- file.path(RES_DIR, "four_model_pair_compare_aou.csv")
HAVE_PC <- !SYNTHETIC && file.exists(PC_F)
if (!HAVE_PC) message("four_model_pair_compare_aou.csv not found (09_prs_case_control section 9c): no pair-comparison table")
if (HAVE_PC) {
pc <- read_csv(PC_F, show_col_types = FALSE) %>%
  mutate(panel = factor(PANEL_LAB[panel], PANEL_LAB), method = factor(method, c("C+T", "PRS-CSx", "LDpred2-auto")),
         col = case_when(outcome == "occurrence" ~ "Occurrence: ΔAUC",
                         metric == "5-year td-AUC" ~ paste("Recurrence: Δ 5-year td-AUC", comparison),
                         TRUE ~ paste("Recurrence: ΔC", comparison)),
         val = ifelse(is.na(diff), "–", paste0(.d(diff, diff_lo, diff_hi), "; p ", .p(p))))
pc_t <- pc %>% arrange(pair, method, panel) %>% select(pair, Method = method, Panel = panel, col, val) %>%
  pivot_wider(names_from = col, values_from = val) %>%
  select(pair, Method, Panel, any_of(c("Occurrence: ΔAUC", "Recurrence: Δ 5-year td-AUC vs null", "Recurrence: Δ 5-year td-AUC vs null + EAU",
                                       "Recurrence: ΔC vs null", "Recurrence: ΔC vs null + EAU"))) %>%
  mutate(across(starts_with(c("Occ", "Rec")), ~ replace_na(.x, "–")))
write_csv(pc_t, file.path(OUT, "updated_ma_pair_comparison.csv"))
}

# ---- Is the Updated MA better than previously published? ----
# 1. Against Cao et al. 2025's published ORs (UK Biobank white British test half): independent samples, z-test on the
#    log OR difference, SE from each 95% CI; q: Benjamini-Hochberg within each score row group
.se_ci <- function(l, h) (log(h) - log(l)) / (2 * qnorm(0.975))
RC_SPL <- c("Per SD", PS_QUINT, PS_TOP5)
vp <- X$sp_occ %>% filter(dataset == "Updated MA", method %in% c("LDpred2-auto", "C+T"), split %in% RC_SPL,
                          as.character(panel) %in% c("Trans-ancestry", "EUR")) %>%
  transmute(panel = as.character(panel), method = as.character(method), split = as.character(split),
            e = OR, l = OR_lo, h = OR_hi, s = .se_ci(OR_lo, OR_hi)) %>%
  inner_join(CAO_REF %>% transmute(split, ce = est, cl = lo, ch = hi, cs = .se_ci(lo, hi)), by = "split") %>%
  mutate(d = log(e) - log(ce), sd = sqrt(s^2 + cs^2), ratio = exp(d), rl = exp(d - 1.96 * sd), rh = exp(d + 1.96 * sd),
         p = 2 * pnorm(-abs(d / sd))) %>%
  group_by(panel, method) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(split = factor(split, RC_SPL), panel = factor(panel, c("Trans-ancestry", "EUR")),
         method = factor(method, c("LDpred2-auto", "C+T"))) %>% arrange(method, panel, split)
vp_t <- vp %>% transmute(Score = paste0("Updated MA, ", method, " | All of Us ", panel), Coding = as.character(split),
                         `Updated MA OR (All of Us)` = .e(e, l, h), `Cao et al. 2025 OR (UK Biobank, published)` = .e(ce, cl, ch),
                         `Ratio (95% CI)` = .e(ratio, rl, rh), p = .p(p), q = .p(q))
write_csv(vp_t, file.path(OUT, "updated_ma_vs_published_cao.csv"))

# 2. Against Cao et al. 2025's GWAS rebuilt in All of Us: same people, same method. Paired test from
#    section 10e (joint sandwich covariance of the two scores' coefficients); without it, the two estimates are
#    treated as independent (conservative)
RC_F <- file.path(RES_DIR, "prs_splits_ratio_compare_aou.csv"); HAVE_RC <- !SYNTHETIC && file.exists(RC_F)
if (HAVE_RC) {
  rc <- read_csv(RC_F, show_col_types = FALSE) %>%
    transmute(outcome = ifelse(outcome == "occurrence", "Occurrence (OR)", "Recurrence (HR, vs null + EAU)"),
              pair, method, panel = PANEL_LAB[panel], split, eA = est_A, lA = lo_A, hA = hi_A, eB = est_B, lB = lo_B, hB = hi_B,
              ratio, rl = ratio_lo, rh = ratio_hi, p, corr, test = "paired")
} else {
  .one_rc <- function(d, oc, est) {
    d <- d %>% filter(split %in% RC_SPL) %>%
      transmute(dataset = as.character(dataset), method = as.character(method), panel = as.character(panel), split = as.character(split),
                e = .data[[est]], l = .data[[paste0(est, "_lo")]], h = .data[[paste0(est, "_hi")]])
    b <- d %>% filter(dataset == "Updated MA")
    d %>% filter(dataset != "Updated MA") %>% inner_join(b, by = c("method", "panel", "split"), suffix = c("A", "B")) %>%
      mutate(sA = .se_ci(lA, hA), sB = .se_ci(lB, hB), dd = log(eB) - log(eA), ss = sqrt(sA^2 + sB^2)) %>%
      transmute(outcome = oc, pair = paste("Updated MA vs", datasetA), method, panel, split, eA, lA, hA, eB, lB, hB,
                ratio = exp(dd), rl = exp(dd - 1.96 * ss), rh = exp(dd + 1.96 * ss), p = 2 * pnorm(-abs(dd / ss)),
                corr = NA_real_, test = "unpaired (conservative)")
  }
  rc <- bind_rows(.one_rc(X$sp_occ, "Occurrence (OR)", "OR"), .one_rc(X$sp_rec, "Recurrence (HR, vs null + EAU)", "HR_pwp"))
}
rc <- rc %>% filter(split %in% c(RC_SPL, "Top 25%", "Top 5%"), is.finite(ratio)) %>%
  group_by(outcome, pair, method, panel) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(split = factor(split, c(RC_SPL, "Top 25%", "Top 5%")), method = factor(method, c("LDpred2-auto", "PRS-CSx", "C+T")),
         panel = factor(panel, PANEL_LAB)) %>% arrange(outcome, pair, method, panel, split)
rc_all <- rc %>% transmute(Outcome = outcome, Comparison = pair, Method = method, Panel = panel, Coding = split,
                           `Comparator` = .e(eA, lA, hA), `Updated MA` = .e(eB, lB, hB), `Ratio (95% CI)` = .e(ratio, rl, rh),
                           p = .p(p), q = .p(q), Test = test)
write_csv(rc_all, file.path(OUT, "updated_ma_ratio_comparison.csv"))

# ---- Each odds ratio and hazard ratio against the null (Wald test of the score term); q: Benjamini-Hochberg within
# each column. EAU high risk: its own term in the null + EAU model; Cao et al. 2025: p from the published 95% CI ----
.pz <- function(p) ifelse(is.na(p), "–", ifelse(p < 1e-300, "<1e-300", .p(p)))
.ci_p <- function(e, l, h) 2 * pnorm(-abs(log(e) / ((log(h) - log(l)) / (2 * qnorm(0.975)))))
.cell <- function(e, l, h, p) ifelse(is.na(e), "–", paste0(.e(e, l, h), "; p ", ifelse(grepl("^<", .pz(p)), "", "= "), .pz(p)))
.bh <- function(d) d %>% group_by(cmp) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup()
VN_CMP <- c(occ = "Occurrence OR per SD (vs null)", rec0 = "Recurrence HR per SD (vs null)",
            rec1 = "Recurrence HR per SD (vs null + EAU)")
vn_sd <- bind_rows(
  X$occ %>% filter(model == "Null + PRS") %>%
    transmute(score_lab, panel, cmp = "occ", e = OR_PRS, l = OR_PRS_lo, h = OR_PRS_hi, p = P_PRS),
  X$rec %>% filter(model == "Null + PRS") %>%
    transmute(score_lab, panel, cmp = "rec0", e = HR_PRS_pwp, l = HR_PRS_pwp_lo, h = HR_PRS_pwp_hi, p = P_PRS_pwp),
  X$rec %>% filter(model == "Null + EAU + PRS") %>%
    transmute(score_lab, panel, cmp = "rec1", e = HR_PRS_pwp, l = HR_PRS_pwp_lo, h = HR_PRS_pwp_hi, p = P_PRS_pwp)) %>%
  mutate(score_lab = as.character(score_lab), panel = as.character(panel)) %>%
  # SPARE scores on the held-out EUR test set
  bind_rows(if (!is.null(SP_FM0)) SP_FM0 %>% filter(model %in% c("Null + PRS", "Null + EAU + PRS")) %>%
              transmute(score_lab = paste0("SPARE | ", SP_METH[score]), panel = "EUR test set",
                        cmp = ifelse(model == "Null + PRS", "rec0", "rec1"),
                        e = HR_PRS_pwp, l = HR_PRS_pwp_lo, h = HR_PRS_pwp_hi, p = P_PRS_pwp)) %>%
  filter(is.finite(e)) %>% .bh()
EAU_P <- X$rec %>% filter(model == "Null + EAU", is.finite(HR_EAU_pwp)) %>%
  distinct(panel, e = HR_EAU_pwp, l = HR_EAU_pwp_lo, h = HR_EAU_pwp_hi, p = P_EAU_pwp) %>% distinct(panel, .keep_all = TRUE)
vn_ref <- bind_rows(
  CAO_REF %>% filter(split == "Per SD") %>% transmute(Score = ref, Panel = "UKB white British (published)", cmp = "occ",
                                                      e = est, l = lo, h = hi, p = .ci_p(est, lo, hi), q = NA_real_),
  EAU_P %>% transmute(Score = EAU_ROW, Panel = as.character(panel), cmp = "rec0", e, l, h, p, q = NA_real_))
vn_sd_t <- bind_rows(vn_ref, vn_sd %>% transmute(Score = as.character(score_lab), Panel = as.character(panel), cmp, e, l, h, p, q)) %>%
  mutate(cell = .cell(e, l, h, p), qq = .pz(q)) %>%
  select(Score, Panel, cmp, cell, qq) %>%
  pivot_wider(names_from = cmp, values_from = c(cell, qq), names_vary = "slowest") %>%
  mutate(Score = factor(Score, c(unname(CAO_PUB), EAU_ROW, levels(GRID$score_lab), "SPARE | LDpred2-auto", "SPARE | C+T")),
         Panel = factor(Panel, unique(c("UKB white British (published)", PANEL_LAB, "EUR test set")))) %>%
  arrange(Score, Panel) %>% mutate(across(-c(Score, Panel), ~ replace_na(.x, "–")))
names(vn_sd_t) <- c("Score", "Panel", unlist(lapply(VN_CMP, function(k) c(paste0(k, ": estimate (95% CI); p"), paste0(k, ": q")))))
write_csv(vn_sd_t, file.path(OUT, "prs_vs_null_per_sd.csv"))

# every split: estimate; p; q, one column per split
.vn_splits <- function(d, est, pcol, ref) {
  lo <- paste0(est, "_lo"); hi <- paste0(est, "_hi")
  s <- d %>% filter(split %in% PS_SPLITS, is.finite(.data[[est]])) %>%
    transmute(Score = as.character(score_lab), Panel = as.character(panel), split = as.character(split),
              e = .data[[est]], l = .data[[lo]], h = .data[[hi]], p = .data[[pcol]]) %>%
    group_by(split) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup()
  bind_rows(ref, s) %>%
    mutate(cell = paste0(.cell(e, l, h, p), ifelse(is.na(q), "", paste0("; q ", ifelse(grepl("^<", .pz(q)), "", "= "), .pz(q))))) %>%
    select(Score, Panel, split, cell) %>%
    pivot_wider(names_from = split, values_from = cell) %>%
    select(Score, Panel, any_of(PS_SPLITS)) %>%
    mutate(Score = factor(Score, c(unname(CAO_PUB), EAU_ROW, levels(GRID$score_lab), unname(SP_LAB_ALL))),
           Panel = factor(Panel, unique(c("UKB white British (published)", PANEL_LAB, "EUR test set")))) %>%
    arrange(Score, Panel) %>% mutate(Score = as.character(Score), across(-c(Score, Panel), ~ replace_na(.x, "–")))
}
SP_LAB_ALL <- c("SPARE | LDpred2-auto", "SPARE | C+T")
eau_split_ref <- function(e) bind_rows(lapply(PS_SPLITS, function(s) e %>% mutate(split = s)))
occ_vn_t <- .vn_splits(X$sp_occ, "OR", "P",
  CAO_REF %>% transmute(Score = ref, Panel = "UKB white British (published)", split, e = est, l = lo, h = hi,
                        p = .ci_p(est, lo, hi), q = NA_real_))
rec_vn_t <- .vn_splits(X$sp_rec, "HR_pwp", "P_pwp",
  eau_split_ref(EAU_P %>% transmute(Score = EAU_ROW, Panel = as.character(panel), e, l, h, p, q = NA_real_)))
write_csv(occ_vn_t, file.path(OUT, "occurrence_odds_ratios_vs_null.csv"))
write_csv(rec_vn_t, file.path(OUT, "recurrence_hazard_ratios_vs_null.csv"))

# ---- Occurrence: odds ratios by coding (logistic regression, null model of age, sex, PCs 1-10, + ancestry) ----
occ_sp <- X$sp_occ %>% filter(split %in% PS_PAPER) %>% mutate(split = factor(split, PS_PAPER), row = split)
occ_or_t <- occ_sp %>% arrange(score_lab, panel, split) %>%
  transmute(Score = score_lab, Panel = panel, split, OR = .e(OR, OR_lo, OR_hi)) %>%
  pivot_wider(names_from = split, values_from = OR)
write_csv(occ_or_t, file.path(OUT, "occurrence_odds_ratios.csv"))

# ---- Occurrence: discrimination (cross-validated AUC, DeLong CI and paired test) ----
occ <- X$occ
occ_auc <- occ %>% filter(model == "Null + PRS") %>%
  left_join(occ %>% filter(model == "Null") %>% select(score, panel, AUC0 = AUC, AUC0_lo = AUC_lo, AUC0_hi = AUC_hi), by = c("score", "panel"))
occ_auc_t <- occ_auc %>% arrange(score_lab, panel) %>%
  transmute(Score = score_lab, Panel = panel, `N (cases)` = paste0(.n(N), " (", .n(cases), ")"),
            `AUC null` = .e(AUC0, AUC0_lo, AUC0_hi, 3), `AUC + PRS` = .e(AUC, AUC_lo, AUC_hi, 3),
            `ΔAUC` = .d(dAUC, dAUC_lo, dAUC_hi), `p (DeLong)` = .p(p_delong))
write_csv(occ_auc_t, file.path(OUT, "occurrence_auc.csv"))

# ---- Occurrence: operating characteristics of the binary splits (cross-validated; bootstrap CIs) ----
.diag_t <- function(d, splits = PS_BINARY_MAIN) d %>% filter(split %in% splits) %>%
  arrange(score_lab, panel, factor(split, PS_SPLITS)) %>%
  transmute(Score = score_lab, Panel = panel, Split = split,
            `Percentile cut, median [range]` = ifelse(is.na(cut_pct_median), "–",
                                                     sprintf("%.0f [%.0f–%.0f]", 100 * cut_pct_median, 100 * cut_pct_min, 100 * cut_pct_max)),
            `n high` = .n(n_high), Sensitivity = .pc(sens, sens_lo, sens_hi), Specificity = .pc(spec, spec_lo, spec_hi),
            PPV = .pc(ppv, ppv_lo, ppv_hi), NPV = .pc(npv, npv_lo, npv_hi))
occ_diag_t <- .diag_t(X$sp_occ)
write_csv(occ_diag_t, file.path(OUT, "occurrence_sens_spec.csv"))
write_csv(.diag_t(X$sp_occ, PS_SUPP), file.path(OUT, "supp_occurrence_sens_spec_top10_cutpoints.csv"))

# ---- Recurrence: hazard ratios by coding (PWP gap time, null model + EAU, robust SE clustered on participant) ----
rec_sp <- X$sp_rec %>% filter(split %in% PS_PAPER) %>% mutate(split = factor(split, PS_PAPER), row = split)
rec_hr_t <- rec_sp %>% arrange(score_lab, panel, split) %>%
  transmute(Score = score_lab, Panel = panel, split, HR = .e(HR_pwp, HR_pwp_lo, HR_pwp_hi)) %>%
  pivot_wider(names_from = split, values_from = HR)
write_csv(rec_hr_t, file.path(OUT, "recurrence_hazard_ratios.csv"))

# ---- Recurrence: Harrell's C and its change (cross-validated linear predictors; bootstrap CIs) ----
rec <- X$rec; rc <- X$rec_rc
.cm <- function(m) rec %>% filter(model == m) %>% select(score, panel, C = C_pwp, C_lo = C_pwp_lo, C_hi = C_pwp_hi)
dC <- rc %>% filter(comparison %in% c("Null + PRS vs Null", "Null + EAU + PRS vs Null + EAU")) %>%
  mutate(vs = ifelse(comparison == "Null + PRS vs Null", "vs Null", "vs Null + EAU"))
rec_c_t <- rec %>% filter(model == "Null") %>% distinct(score, panel, score_lab, N, events_all) %>%
  left_join(.cm("Null") %>% rename_with(~ paste0(.x, "_0"), starts_with("C")), by = c("score", "panel")) %>%
  left_join(.cm("Null + PRS") %>% rename_with(~ paste0(.x, "_p"), starts_with("C")), by = c("score", "panel")) %>%
  left_join(.cm("Null + EAU") %>% rename_with(~ paste0(.x, "_e"), starts_with("C")), by = c("score", "panel")) %>%
  left_join(.cm("Null + EAU + PRS") %>% rename_with(~ paste0(.x, "_ep"), starts_with("C")), by = c("score", "panel")) %>%
  left_join(dC %>% filter(vs == "vs Null") %>% select(score, panel, d1 = dC_pwp, d1_lo = dC_pwp_lo, d1_hi = dC_pwp_hi), by = c("score", "panel")) %>%
  left_join(dC %>% filter(vs == "vs Null + EAU") %>% select(score, panel, d2 = dC_pwp, d2_lo = dC_pwp_lo, d2_hi = dC_pwp_hi), by = c("score", "panel")) %>%
  arrange(score_lab, panel) %>%
  transmute(Score = score_lab, Panel = panel, `N (recurrences)` = paste0(.n(N), " (", .n(events_all), ")"),
            `C null` = .e(C_0, C_lo_0, C_hi_0, 3), `C null + PRS` = .e(C_p, C_lo_p, C_hi_p, 3), `ΔC vs null` = .d(d1, d1_lo, d1_hi),
            `C null + EAU` = .e(C_e, C_lo_e, C_hi_e, 3), `C null + EAU + PRS` = .e(C_ep, C_lo_ep, C_hi_ep, 3),
            `ΔC vs null + EAU` = .d(d2, d2_lo, d2_hi))
write_csv(rec_c_t, file.path(OUT, "recurrence_c_index.csv"))

# ---- Recurrence: operating characteristics, any event (every transition: next stone within 5 years) ----
rec_diag_t <- .diag_t(X$sp_rec)
write_csv(rec_diag_t, file.path(OUT, "recurrence_sens_spec.csv"))
write_csv(.diag_t(X$sp_rec, PS_SUPP), file.path(OUT, "supp_recurrence_sens_spec_top10_cutpoints.csv"))

# per event (1st to 2nd ... 4th to 5th) and any event; trans-ancestry and EUR
PE_F <- file.path(RES_DIR, "prs_splits_recurrence_diag_aou.csv")
if (SYNTHETIC || !file.exists(PE_F)) {
  message("prs_splits_recurrence_diag_aou.csv not found (09_prs_case_control section 10b): no per-event table")
} else {
  pe <- read_csv(PE_F, show_col_types = FALSE) %>% inner_join(GRID, by = "source") %>%
    mutate(panel = factor(PANEL_LAB[panel], PANEL_LAB)) %>% filter(panel %in% c("Trans-ancestry", "EUR")) %>%
    filter(split %in% c(PS_BINARY_MAIN, PS_SUPP)) %>%
    arrange(score_lab, panel, factor(split, PS_SPLITS), factor(analysis, names(PS_EVENTS))) %>%
    transmute(Score = score_lab, Panel = panel, Split = split, Analysis = analysis,
              `Transitions (recurrences)` = paste0(.n(transitions), " (", .n(cases), ")"), `n high` = .n(n_high),
              Sensitivity = .pc(sens, sens_lo, sens_hi), Specificity = .pc(spec, spec_lo, spec_hi),
              PPV = .pc(ppv, ppv_lo, ppv_hi), NPV = .pc(npv, npv_lo, npv_hi))
  write_csv(pe, file.path(OUT, "recurrence_sens_spec_per_event.csv"))
}

# ---- Supplementary: top 25%, top 5% and top 10% against the rest ----
.top <- function(d, est, lab) d %>% filter(split %in% c("Top 25%", "Top 5%", "Top 10%")) %>% arrange(score_lab, panel, factor(split, PS_SPLITS)) %>%
  transmute(Score = score_lab, Panel = panel, Split = split, `n high` = .n(n_high),
            !!lab := .e(.data[[est]], .data[[paste0(est, "_lo")]], .data[[paste0(est, "_hi")]]),
            Sensitivity = .pc(sens, sens_lo, sens_hi), Specificity = .pc(spec, spec_lo, spec_hi))
supp_top <- bind_rows(.top(X$sp_occ, "OR", "OR / HR") %>% mutate(Outcome = "Occurrence (OR)"),
                      .top(X$sp_rec, "HR_pwp", "OR / HR") %>% mutate(Outcome = "Recurrence (HR, null + EAU)"))
write_csv(supp_top, file.path(OUT, "supp_top25_top5_top10.csv"))

# ---- Supplementary: recurrence at 5 years, td-AUC, NRI and IDI (any event) ----
supp_rec5 <- rc %>% arrange(score_lab, panel, comparison) %>%
  transmute(Score = score_lab, Panel = panel, Comparison = comparison, `Δ td-AUC 5 y` = .d(dtdAUC_5y, dtdAUC_5y_lo, dtdAUC_5y_hi),
            `NRI (tertiles)` = .d(NRI, NRI_lo, NRI_hi),
            `NRI (<20 / 20–50 / >50%)` = if ("NRIclin" %in% names(.)) .d(NRIclin, NRIclin_lo, NRIclin_hi) else "–",
            `Continuous NRI` = .d(cNRI, cNRI_lo, cNRI_hi), IDI = .d(IDI, IDI_lo, IDI_hi, 4))
write_csv(supp_rec5, file.path(OUT, "supp_recurrence_5y_reclassification.csv"))
