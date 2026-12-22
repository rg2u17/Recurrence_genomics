## 33_supp_model_coefficients.R: supplementary tables, odds ratios and hazard ratios with p-values for the two
## pre-specified UK Biobank models, one table per recurrence definition:
##   logistic regression, any-event (glm_all_portable_from_eventAny_rec_def1): odds ratio for >= 1 further stone
##     within 5 years of a stone;
##   PWP gap-time + PRS (pwp_gt_all_portable_prs_ag): hazard ratio for the next stone, cluster-robust variance.
## Estimates and p-values from outputs_<def>/effect_sizes_pwp_logistic.csv (ml_11, Wald / robust p; its estimates
## equal those of the exported models, which carry no variance matrix); training n from
## outputs_<def>/models_slim/model_<key>.rds. Continuous predictors per 1 SD (training data); binary present vs absent.
## Writes tabS_model_coefficients.{csv,docx} and tabS_model_coefficients_wide.rds to report/.
## Run from ukb/ml/: Rscript reporting/33_supp_model_coefficients.R
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
source("reporting/config_local.R")
OUT  <- REPORT_DIR
SETS <- c(icd_pair = "ICD-pair definition", original = "Original definition")
MOD  <- c(glm_all_portable_from_eventAny_rec_def1 = "LR",   # odds ratio
          pwp_gt_all_portable_prs_ag              = "PWP")  # hazard ratio

LAB <- c(
  age_at_first_stone = "Age at first stone (per SD)", age_lt_25 = "First stone before age 25", sex = "Male",
  prior_gap_months = "Time since previous stone (per SD)",
  last_stone_eswl = "Index stone treated with shockwave lithotripsy",
  last_stone_urs = "Index stone treated with ureteroscopy",
  last_stone_pcnl_open = "Index stone treated with PCNL or open surgery",
  metabolic_disorder = "Metabolic disorder", metabolic_syndrome = "Metabolic syndrome",
  hyperpth = "Hyperparathyroidism", immunosuppression = "Immunosuppression",
  transplant_immunosuppression = "Transplant immunosuppression", pkd = "Polycystic kidney disease",
  msk = "Medullary sponge kidney", bowel_surgery = "Bowel resection", ibd = "Inflammatory bowel disease",
  malabsorption = "Malabsorption", sarcoidosis = "Sarcoidosis", spinal_injury = "Spinal cord injury",
  cf = "Cystic fibrosis", pujo = "Pelviureteric junction obstruction", diverticulum = "Calyceal diverticulum",
  ureteric_stricture = "Ureteric stricture", vur = "Vesicoureteric reflux", single_kidney = "Single kidney",
  horshoe_kidney = "Horseshoe kidney", ileal_conduit = "Ileal conduit", eating_disorder = "Eating disorder",
  n_eau_components = "Number of EAU high-risk criteria", uti = "Recurrent urinary tract infection",
  PRS_cont = "Polygenic risk score (per SD)",
  bmi = "Body-mass index (per SD)", waist_circumference = "Waist circumference (per SD)",
  hip_circumference = "Hip circumference (per SD)", whr = "Waist-to-hip ratio (per SD)",
  systolic_bp = "Systolic blood pressure (per SD)", diastolic_bp = "Diastolic blood pressure (per SD)",
  calcium = "Calcium (per SD)", adjca = "Albumin-adjusted calcium (per SD)", albumin = "Albumin (per SD)",
  phosphate = "Phosphate (per SD)", vitamin_d = "25-hydroxyvitamin D (per SD)", creatinine = "Creatinine (per SD)",
  cystatin_c = "Cystatin C (per SD)", urea = "Urea (per SD)", urate = "Urate (per SD)", hba1c = "HbA1c (per SD)",
  glucose = "Glucose (per SD)", hdl = "HDL cholesterol (per SD)", ldl = "LDL cholesterol (per SD)",
  triglycerides = "Triglycerides (per SD)", alt = "ALT (per SD)", ast = "AST (per SD)",
  alp = "Alkaline phosphatase (per SD)", bilirubin = "Direct bilirubin (per SD)")
SEC <- list(
  "Demographics"               = c("age_at_first_stone", "age_lt_25", "sex"),
  "Index stone"                = c("prior_gap_months", "last_stone_eswl", "last_stone_urs", "last_stone_pcnl_open"),
  "EAU high-risk criteria"     = c("n_eau_components", "metabolic_disorder", "metabolic_syndrome", "hyperpth",
                                   "immunosuppression", "transplant_immunosuppression", "pkd", "msk", "bowel_surgery",
                                   "ibd", "malabsorption", "sarcoidosis", "spinal_injury", "cf", "pujo", "diverticulum",
                                   "ureteric_stricture", "vur", "single_kidney", "horshoe_kidney", "ileal_conduit",
                                   "eating_disorder"),
  "Other history"              = "uti",
  "Genetic"                    = "PRS_cont",
  "Anthropometry and blood pressure" = c("bmi", "waist_circumference", "hip_circumference", "whr", "systolic_bp", "diastolic_bp"),
  "Serum biochemistry"         = c("calcium", "adjca", "albumin", "phosphate", "vitamin_d", "creatinine", "cystatin_c",
                                   "urea", "urate", "hba1c", "glucose", "hdl", "ldl", "triglycerides", "alt", "ast", "alp",
                                   "bilirubin"))
ORD <- unlist(SEC, use.names = FALSE)
secof <- setNames(rep(names(SEC), lengths(SEC)), ORD)

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_e <- function(e, lo, hi) sprintf("%.2f (%.2f to %.2f)", e, lo, hi)
MARK <- c("few exposed participants" = "\u2020", "separated" = "\u2021", "collinear by construction" = "\u00a7")

rows <- list(); ns <- list()
for (s in names(SETS)) {
  e <- read.csv(file.path(UKB_SETS[[s]]$out, "effect_sizes_pwp_logistic.csv"), stringsAsFactors = FALSE)
  for (k in names(MOD)) {
    ns[[paste(s, k)]] <- readRDS(file.path(UKB_SETS[[s]]$out, "models_slim", sprintf("model_%s.rds", k)))$trained_n
    x <- e[e$tag == k, ]
    if (!nrow(x)) stop("no rows for ", k, " in ", s)
    unk <- setdiff(x$term, ORD); if (length(unk)) stop("unlabelled terms: ", paste(unk, collapse = ", "))
    x$est_txt <- ifelse(x$reason %in% "separated" | !is.finite(x$estimate) | !is.finite(x$lo) | !is.finite(x$hi),
                        "not estimable", fmt_e(x$estimate, x$lo, x$hi))
    x$est_txt <- paste0(x$est_txt, ifelse(is.na(x$reason), "", MARK[x$reason]))
    x$p_txt <- ifelse(x$est_txt %in% paste0("not estimable", MARK), "", fmt_p(x$p))
    rows[[length(rows) + 1L]] <- data.frame(set = s, model = MOD[[k]], term = x$term, estimate = x$estimate,
                                            lo = x$lo, hi = x$hi, p = x$p, per_sd = x$per_sd, support = x$support,
                                            reason = x$reason, est_txt = x$est_txt, p_txt = x$p_txt)
  }
}
long <- bind_rows(rows) %>% mutate(section = secof[term], label = LAB[term])
write.csv(long %>% select(set, model, section, term, label, estimate, lo, hi, p, per_sd, support, reason),
          file.path(OUT, "tabS_model_coefficients.csv"), row.names = FALSE)

wide_for <- function(s) {
  long %>% filter(set == s) %>% select(term, model, est_txt, p_txt) %>%
    pivot_wider(names_from = model, values_from = c(est_txt, p_txt)) %>%
    mutate(across(everything(), ~ ifelse(is.na(.x), "not in model", .x))) %>%
    mutate(section = secof[term], label = LAB[term], o = match(term, ORD)) %>%
    arrange(o) %>%
    transmute(section, label, LR_est = est_txt_LR, LR_p = ifelse(est_txt_LR == "not in model", "", p_txt_LR),
              PWP_est = est_txt_PWP, PWP_p = ifelse(est_txt_PWP == "not in model", "", p_txt_PWP))
}
saveRDS(list(icd_pair = wide_for("icd_pair"), original = wide_for("original"), n = ns),
        file.path(OUT, "tabS_model_coefficients_wide.rds"))

if (requireNamespace("flextable", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
  library(flextable)
  foot <- c(
    "LR, logistic regression (any-event model): odds ratio for at least one further stone within 5 years of a stone, every stone in the training split as a starting point. PWP, Prentice-Williams-Peterson gap-time model with the polygenic risk score: hazard ratio for the next stone, cluster-robust (participant) 95% CI and p-value.",
    "Continuous predictors per 1 SD of the training data; binary predictors present vs absent. All predictors are entered together, so each estimate is adjusted for all the others; correlated predictors (calcium and adjusted calcium, waist, hip and waist-to-hip ratio) inflate one another's variance. Estimates are from the fitted UK Biobank training-split models, the models exported to All of Us.",
    "\u2020 Fewer than 10 exposed participants. \u2021 Separated: no finite estimate. \u00a7 Collinear by construction (first stone before 25 with age; adjusted calcium with calcium).")
  doc <- officer::read_docx()
  for (s in names(SETS)) {
    w <- readRDS(file.path(OUT, "tabS_model_coefficients_wide.rds"))[[s]]
    ft <- w %>% as_grouped_data(groups = "section") %>% as_flextable(hide_grouplabel = TRUE) %>%
      set_header_labels(label = "", LR_est = "Odds ratio (95% CI)", LR_p = "p",
                        PWP_est = "Hazard ratio (95% CI)", PWP_p = "p") %>%
      add_header_row(values = c("", sprintf("Logistic regression, any-event (n = %s stones)", format(ns[[paste(s, names(MOD)[1])]], big.mark = ",")),
                                sprintf("PWP gap-time + PRS (n = %s stones)", format(ns[[paste(s, names(MOD)[2])]], big.mark = ","))),
                     colwidths = c(1, 2, 2)) %>%
      bold(i = ~ !is.na(section), part = "body") %>% fontsize(size = 8, part = "all") %>%
      width(j = 1, width = 2.6) %>% width(j = c(2, 4), width = 1.5) %>% width(j = c(3, 5), width = 0.6) %>%
      add_footer_lines(foot) %>% fontsize(size = 7, part = "footer")
    doc <- doc %>%
      officer::body_add_par(sprintf("Model coefficients, UK Biobank, %s", SETS[[s]]), style = "heading 2") %>%
      body_add_flextable(ft) %>% officer::body_add_break()
  }
  print(doc, target = file.path(OUT, "tabS_model_coefficients.docx"))
}
cat("model n:", paste(names(ns), unlist(ns), collapse = "; "), "\n")
