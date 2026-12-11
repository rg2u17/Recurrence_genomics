## 26_top_predictors.R: top 10 predictors of every model exported to All of Us, ICD-pair definition, primary
## outcome (>= 1 further stone; recurrent-event models). Aggregate only: model coefficients / importances from
## the slim bundles and the UK Biobank effect-size table; no participant data read.
## Importance measure per learner (not on a common scale; ranks are within model):
##   logistic regression : odds ratio (95% CI), ranked by Wald |z| (= by p-value)
##   PWP gap/total-time  : hazard ratio (95% CI), ranked by Wald |z|
##   XGBoost / XGBoost-Cox: share of total gain (%)
##   random forest       : mean decrease in Gini impurity (share of total, %)
##   DeepSurv            : no built-in importance (would need permutation importance on the UK Biobank test
##                         set), listed as not available
## Continuous predictors are per SD where the effect table says so.
## Reads outputs_icd_pair/models_slim/ (manifest_slim.csv, model_<key>.rds) and
## outputs_icd_pair/effect_sizes_pwp_logistic.csv. Writes tabS_top_predictors_long.csv,
## tabS_top_predictors_frequency.csv and tabS_top_predictors_not_estimable.csv to report/; then
## reporting/26_top_predictors_xlsx.py formats them into tabS_top_predictors.xlsx.
## Run from ukb/ml/: Rscript reporting/26_top_predictors.R
suppressPackageStartupMessages({ library(dplyr); library(xgboost) })
source("reporting/config_local.R")
OUT <- REPORT_DIR
SLIM <- file.path(UKB_SETS$icd_pair$out, "models_slim")
LAB <- c(age_at_first_stone = "Age at first stone", age_lt_25 = "Age < 25 at first stone", sex = "Sex (male)",
  waist_circumference = "Waist circumference", hip_circumference = "Hip circumference", bmi = "BMI", whr = "Waist-hip ratio",
  diastolic_bp = "Diastolic BP", systolic_bp = "Systolic BP", calcium = "Serum calcium", adjca = "Adjusted calcium",
  albumin = "Albumin", vitamin_d = "Vitamin D", phosphate = "Phosphate", urate = "Urate", creatinine = "Creatinine",
  cystatin_c = "Cystatin C", urea = "Urea", hdl = "HDL cholesterol", ldl = "LDL cholesterol", triglycerides = "Triglycerides",
  alp = "Alkaline phosphatase", hba1c = "HbA1c", alt = "ALT", ast = "AST", glucose = "Glucose", bilirubin = "Bilirubin",
  metabolic_disorder = "Metabolic stone disorder", metabolic_syndrome = "Metabolic syndrome", hyperpth = "Hyperparathyroidism",
  immunosuppression = "Immunosuppression", transplant_immunosuppression = "Transplant immunosuppression",
  pkd = "Polycystic kidney disease", msk = "Medullary sponge kidney", bowel_surgery = "Bowel surgery", ibd = "IBD",
  malabsorption = "Malabsorption", sarcoidosis = "Sarcoidosis", spinal_injury = "Spinal injury", pujo = "PUJ obstruction",
  ureteric_stricture = "Ureteric stricture", vur = "Vesicoureteric reflux", single_kidney = "Single kidney",
  ileal_conduit = "Ileal conduit", eating_disorder = "Eating disorder", diverticulum = "Calyceal diverticulum",
  horshoe_kidney = "Horseshoe kidney", prior_gap_months = "Time since previous stone",
  last_stone_eswl = "Last stone treated: ESWL", last_stone_pcnl_open = "Last stone treated: PCNL/open",
  last_stone_urs = "Last stone treated: ureteroscopy", uti = "Urinary tract infection", PRS_cont = "Polygenic risk score",
  n_eau_components = "Number of EAU risk factors", from_event_num = "Stone number",
  tstart = "Time since first stone (interval start)")
lab <- function(x) ifelse(x %in% names(LAB), LAB[x], x)
MOD <- c(glm = "Logistic regression", rf = "Random forest", xgb = "XGBoost", pwp_gt = "PWP gap-time",
         pwp_tt = "PWP total-time", xgb_ag = "XGBoost-Cox", deepsurv = "DeepSurv")
EVN <- c(event1 = "1st stone", event2 = "2nd stone", event3 = "3rd stone", event4 = "4th stone", eventAny = "Any stone (pooled)")
man <- read.csv(file.path(SLIM, "manifest_slim.csv")) %>% filter(grepl("rec_def1$|_ag$", key))
eff <- read.csv(file.path(UKB_SETS$icd_pair$out, "effect_sizes_pwp_logistic.csv"))

desc <- function(k) {
  m <- sub("_(all_portable_prs|all_portable|clinical)_.*$", "", k); fs <- sub("^[a-z_]+?_(all_portable_prs|all_portable|clinical)_.*$", "\\1", k)
  ev <- if (grepl("_ag$", k)) "Recurrent event" else EVN[sub(".*from_(event[0-9A-Za-z]+)_rec_def1$", "\\1", k)]
  tibble(key = k, group = ifelse(grepl("_ag$", k), "Recurrent-event", ifelse(grepl("eventAny", k), "Any-event", "Per-event")),
         endpoint = unname(ev), model = unname(MOD[m]),
         features = c(all_portable = "All features", all_portable_prs = "All features + PRS", clinical = "Clinical only")[[fs]])
}
fmt_ci <- function(e, l, h) sprintf("%.2f (%.2f–%.2f)", e, l, h)

sep_terms <- list()
rows <- lapply(man$key, function(k) {
  d <- desc(k); m <- sub("_(all_portable_prs|all_portable|clinical)_.*$", "", k)
  if (m %in% c("glm", "pwp_gt", "pwp_tt")) {
    ## separation artefacts (no events among the few carriers -> estimate ~0 or huge) are not
    ## rankable; they are listed in the notes sheet instead (sep_terms)
    sep <- eff %>% filter(tag == k, estimate < 0.01 | estimate > 100 | !is.finite(lo) | !is.finite(hi))
    if (nrow(sep)) sep_terms[[k]] <<- tibble(key = k, predictor = lab(sep$term), estimate = sep$estimate)
    x <- eff %>% filter(tag == k, is.finite(lo), is.finite(hi), hi > lo, estimate >= 0.01, estimate <= 100) %>%
      mutate(z = abs(log(estimate)) / ((log(hi) - log(lo)) / 3.92)) %>% arrange(desc(z)) %>% slice_head(n = 10)
    measure <- ifelse(m == "glm", "Odds ratio (95% CI)", "Hazard ratio (95% CI)")
    out <- x %>% transmute(rank = row_number(), term = term, predictor = lab(term), value = fmt_ci(estimate, lo, hi),
                           p = ifelse(p < 1e-3, formatC(p, format = "e", digits = 1), sprintf("%.3f", p)),
                           note = paste0(ifelse(per_sd %in% TRUE, "per SD", ""), ifelse(unstable %in% TRUE, ifelse(per_sd %in% TRUE, "; unstable", "unstable"), "")),
                           measure = measure)
  } else if (m %in% c("xgb", "xgb_ag")) {
    o <- readRDS(file.path(SLIM, paste0("model_", k, ".rds")))
    b <- xgb.load.raw(o$xgb_raw); imp <- xgb.importance(model = b)
    if (!all(imp$Feature %in% o$feat_cols)) imp$Feature <- o$feat_cols[as.integer(sub("^f", "", imp$Feature)) + 1]
    out <- imp %>% as_tibble() %>% arrange(desc(Gain)) %>% slice_head(n = 10) %>%
      transmute(rank = row_number(), term = Feature, predictor = lab(Feature), value = sprintf("%.1f%%", 100 * Gain), p = "", note = "",
                measure = "Share of total gain")
  } else if (m == "rf") {
    o <- readRDS(file.path(SLIM, paste0("model_", k, ".rds"))); im <- o$fit$model$importance
    v <- im[, "MeanDecreaseGini"]; v <- sort(v / sum(v), decreasing = TRUE)[1:10]
    out <- tibble(rank = 1:10, term = names(v), predictor = lab(names(v)), value = sprintf("%.1f%%", 100 * v), p = "", note = "",
                  measure = "Share of mean decrease in Gini")
  } else {
    out <- tibble(rank = NA_integer_, term = NA_character_, predictor = "Not available (no built-in importance; needs permutation importance)",
                  value = "", p = "", note = "", measure = "")
  }
  bind_cols(d[rep(1, nrow(out)), ], out)
})
T <- bind_rows(rows) %>% mutate(group = factor(group, c("Per-event", "Any-event", "Recurrent-event")),
                                endpoint = factor(endpoint, c(unname(EVN), "Recurrent event"))) %>%
  arrange(group, endpoint, model, features, rank)
write.csv(T, file.path(OUT, "tabS_top_predictors_long.csv"), row.names = FALSE)
## how often each predictor appears in a top 10 (models with an importance measure)
## aggregate top 10: overall and split by model group. Ordered by number of models
## with the predictor in their top 10, as a share of the models that could use it (eligible), then
## count, top 3 and median rank; ties at 10th place kept. Predictors usable in only one model of the
## group (e.g. number of EAU risk factors, clinical-only model) and the XGBoost-Cox time scale (tstart)
## are left out of the aggregate (they remain in the per-model table).
## eligible = ranked models whose feature set contains the predictor (PRS only in the + PRS models;
## the clinical-only model has 6 predictors); time-scale terms (tstart) count where they occur
FC <- lapply(setNames(man$key, man$key), function(k) { o <- readRDS(file.path(SLIM, paste0("model_", k, ".rds")))
  if (!is.null(o$feat_cols)) o$feat_cols else o$fit$feat_cols })
agg <- function(x, grp) {
  nm <- n_distinct(x$key); ks <- unique(x$key)
  elig <- function(t) { e <- sum(vapply(ks, function(k) t %in% FC[[k]], logical(1))); if (e == 0) sum(x$term == t) else e }
  x %>% group_by(term, predictor) %>%
    summarise(n_top10 = n(), n_top3 = sum(rank <= 3), median_rank = median(rank), .groups = "drop") %>%
    mutate(n_eligible = vapply(term, elig, numeric(1))) %>%
    mutate(pct_top10 = 100 * n_top10 / n_eligible) %>%
    filter(n_eligible >= 2, term != "tstart") %>%   # a share of 1 model is not an aggregate; tstart = time scale, not a predictor
    arrange(desc(pct_top10), desc(n_top10), desc(n_top3), median_rank) %>%
    mutate(pos = row_number(), tie_key = paste(pct_top10, n_top10, n_top3, median_rank)) %>%
    filter(pos <= 10 | tie_key == tie_key[10]) %>%
    transmute(group = grp, n_models = nm, position = pos, term, predictor, n_top10, n_eligible, pct_top10, n_top3, median_rank)
}
R <- T %>% filter(!is.na(rank))
## per-event split into each starting stone. Each stone has one all-features model
## (the discrimination-figure model: LR at 1st, 3rd, 4th; XGBoost at 2nd), so its "aggregate" is that model's own top 10;
## the clinical-only LR (1st stone) stays in the per-model sheet.
pfmt <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(signif(p, 2), digits = 2, format = "fg", flag = "#"))
STONE <- c("1st stone", "2nd stone", "3rd stone", "4th stone")
PS <- R %>% filter(group == "Per-event", features == "All features", endpoint %in% STONE) %>%
  transmute(group = paste0("Per-event: ", endpoint, " (", model, ")"), n_models = 1L, position = rank, term, predictor,
            value, p_model = ifelse(p == "", NA_character_, pfmt(suppressWarnings(as.numeric(p)))), measure, endpoint = factor(endpoint, STONE)) %>% arrange(endpoint, position) %>% select(-endpoint)
F <- bind_rows(agg(R, "All models"),
               PS %>% mutate(n_top10 = NA_integer_, n_eligible = NA_real_, pct_top10 = NA_real_, n_top3 = NA_integer_, median_rank = NA_real_),
               bind_rows(lapply(c("Any-event", "Recurrent-event"), function(g) agg(R %>% filter(group == g), paste(g, "models")))))
## odds / hazard ratios from the statistical models next to the aggregate ranks
## (they discriminate about as well as the ML models). One reference model per block, with PRS so
## that every predictor has an estimate:
##   any-event + all-models blocks : logistic regression + PRS, pooled any-event model (OR)
##   recurrent + all-models blocks : PWP gap-time + PRS, the primary model (HR)
##   2nd stone (XGBoost block)     : the 2nd-stone logistic regression, all features (fitted in UK
##                                   Biobank, not exported) (OR)
## "not in model" = predictor not available to that model; "not estimable" = separation.
ef1 <- function(tag, tt, what) {
  x <- eff %>% filter(.data$tag == !!tag, term == tt)
  if (!nrow(x)) return(if (what == "est") "not in model" else "")
  if (x$estimate < 0.01 || x$estimate > 100 || !is.finite(x$lo) || !is.finite(x$hi)) return(if (what == "est") "not estimable" else "")
  if (what == "est") paste0(fmt_ci(x$estimate, x$lo, x$hi), ifelse(x$per_sd %in% TRUE, " per SD", "")) else pfmt(x$p)
}
ef <- function(tag, t, what = "est") vapply(t, function(tt) ef1(tag, tt, what), character(1))
TAG_LR <- "glm_all_portable_prs_from_eventAny_rec_def1"; TAG_PWP <- "pwp_gt_all_portable_prs_ag"
TAG_LR2 <- "glm_all_portable_from_event2_rec_def1"
inA <- F$group %in% c("All models", "Any-event models"); inR <- F$group %in% c("All models", "Recurrent-event models")
in2 <- grepl("2nd stone", F$group)
F <- F %>% mutate(
  or_lr_any = ifelse(inA, ef(TAG_LR, term), NA_character_),  or_lr_any_p = ifelse(inA, ef(TAG_LR, term, "p"), NA_character_),
  hr_pwp    = ifelse(inR, ef(TAG_PWP, term), NA_character_), hr_pwp_p    = ifelse(inR, ef(TAG_PWP, term, "p"), NA_character_),
  or_lr_2nd = ifelse(in2, ef(TAG_LR2, term), NA_character_), or_lr_2nd_p = ifelse(in2, ef(TAG_LR2, term, "p"), NA_character_))
write.csv(F, file.path(OUT, "tabS_top_predictors_frequency.csv"), row.names = FALSE)
S <- bind_rows(sep_terms); write.csv(S, file.path(OUT, "tabS_top_predictors_not_estimable.csv"), row.names = FALSE)
print(S)
cat("models:", n_distinct(T$key), " rows:", nrow(T), "\n"); print(as.data.frame(F), right = FALSE)
