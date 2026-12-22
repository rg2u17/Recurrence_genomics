## 34_supp_definition_auc.R: supplementary table, discrimination of the models trained under the original vs the
## ICD-pair recurrence definition: UK Biobank internal test and All of Us external validation.
## UK Biobank internal test: outputs_<def>/models_slim/manifest_slim.csv for the exported models and
##   cache_<def>/10_holdout_metrics.csv for every per-event model (stones 1-4 x >= 1/2/3; glm, rf, xgb; all
##   predictors). Each definition is tested on its own outcome in its own test split, so the two internal columns
##   are not a like-for-like contrast. Any-event models trained on >= 2 / >= 3 further stones, if
##   outputs_<def>/anyevent_k123_auc.csv exists (R/run_anyevent_k123_ukb.R).
## All of Us: the paired comparison of the two model sets (07 section 16; same participants and outcome, paired
##   bootstrap difference ICD-pair minus original, Holm-adjusted p), population DEF_POP (default all ancestries).
## Writes tabS_definition_auc.{csv,docx} and tabS_definition_auc.rds to report/.
## Run from ukb/ml/: Rscript reporting/34_supp_definition_auc.R   (DEF_POP="EUR only" for European ancestry)
suppressPackageStartupMessages({ library(dplyr) })
source("reporting/config_local.R")
OUT <- REPORT_DIR
PAIR <- AOU_PAIRED_FILE
POP <- Sys.getenv("DEF_POP", "all ancestries")

MOD <- c(glm = "Logistic regression", rf = "Random forest", xgb = "XGBoost", xgb_ag = "XGBoost-Cox",
         pwp_gt = "PWP gap-time", deepsurv = "DeepSurv")
EVN <- c(eventAny = "any stone", event1 = "1st stone", event2 = "2nd stone", event3 = "3rd stone", event4 = "4th stone")
OUTC <- c(rec_def1 = ">= 1 further stone", rec_def2 = ">= 2 further stones", rec_def3 = ">= 3 further stones")
desc <- function(k) {
  m  <- sub("_(all_portable_prs|all_portable|clinical)_.*$", "", k)
  fs <- regmatches(k, regexpr("all_portable_prs|all_portable|clinical", k))
  feat <- c(all_portable = "all predictors", all_portable_prs = "all predictors + PRS", clinical = "clinical only")[fs]
  if (grepl("_ag$", k)) return(sprintf("%s, %s (recurrent events)", MOD[[m]], feat))
  ev <- sub("^.*from_(event[A-Za-z0-9]+)_.*$", "\\1", k); oc <- sub("^.*_(rec_def[0-9])$", "\\1", k)
  sprintf("%s, %s: %s, from %s%s", MOD[[m]], feat, OUTC[[oc]], if (ev == "eventAny") "" else "the ", EVN[[ev]])
}
grp_of <- function(k) ifelse(grepl("_ag$", k), "Recurrent-event models (C-index, 5 y)",
                      ifelse(grepl("eventAny", k), "Any-event models (AUC, 5 y)", "Per-event models (AUC, 5 y)"))

p <- read.csv(PAIR, stringsAsFactors = FALSE) %>% filter(population == POP)
man <- function(s) read.csv(file.path(UKB_SETS[[s]]$out, "models_slim", "manifest_slim.csv"), stringsAsFactors = FALSE) %>%
  select(key, ukb_test_value, ukb_test_lo, ukb_test_hi)
## internal test-split AUCs for EVERY per-event model (stones 1-4 x >= 1/2/3; glm, rf, xgb;
## all predictors), from the pipeline's holdout metrics -- equal to the manifest for exported keys
hold <- function(s) {
  h <- read.csv(file.path(UKB_SETS[[s]]$cache, "10_holdout_metrics.csv"), stringsAsFactors = FALSE)
  h <- h[h$split == "test" & h$test_cohort == "UKB (MA PRS)" & h$label == "all_portable" &
         h$model %in% c("glm", "rf", "xgb") & grepl("^from_event[1-4]_rec_def[123]$", h$outcome), ]
  a <- h[h$metric == "AUC", ]; pr <- h[h$metric == "Prevalence", ]
  a$prev <- pr$value[match(paste(a$model, a$outcome), paste(pr$model, pr$outcome))]
  data.frame(key = paste(a$model, "all_portable", a$outcome, sep = "_"), ukb_test_value = a$value,
             ukb_test_lo = a$ci_lo, ukb_test_hi = a$ci_hi, n_test = a$n_test_rows,
             events_test = round(a$prev * a$n_test_rows), stringsAsFactors = FALSE)
}
int <- function(s) {
  hh <- hold(s); mm <- man(s); mm <- mm[!mm$key %in% hh$key, ]
  dplyr::bind_rows(hh, mm)
}
io <- int("original"); ii <- int("icd_pair")
keys <- union(p$key, union(io$key[grepl("from_event[1-4]", io$key)], ii$key[grepl("from_event[1-4]", ii$key)]))
tab <- tibble::tibble(key = keys) %>%
  left_join(p, by = "key") %>%
  left_join(io %>% rename_with(~ paste0(.x, "_old"), -key), by = "key") %>%
  left_join(ii %>% rename_with(~ paste0(.x, "_icd"), -key), by = "key") %>%
  mutate(group = grp_of(key), model = vapply(key, desc, ""), primary = dplyr::coalesce(primary, FALSE),
         endpoint = ifelse(grepl("_ag$", key), "recurrent events", sub("^.*rec_def([0-9])$", ">= \\1", key)),
         exported = !is.na(value_a))

## any-event models at >= 1 / >= 2 / >= 3: the deployed >= 1 model applied, and models trained on >= k
## (run_anyevent_k123_ukb.R; test split, same participants in both definitions' rows)
ak <- function(s) { f <- file.path(UKB_SETS[[s]]$out, "anyevent_k123_auc.csv"); if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else NULL }
ao <- ak("original"); ai <- ak("icd_pair")
anyrows <- NULL
if (!is.null(ao) || !is.null(ai)) {
  mk <- function(d, which) {
    if (is.null(d)) return(NULL)
    d <- d[d$eval_set == "test" & d$k >= 2, ]
    rbind(data.frame(learner = d$learner, k = d$k, kind = "applied", v = d$auc_k1_model, lo = d$k1_lo, hi = d$k1_hi, ev = d$n_events, n = d$n_rows),
          data.frame(learner = d$learner, k = d$k, kind = "trained", v = d$auc_k_model, lo = d$k_lo, hi = d$k_hi, ev = d$n_events, n = d$n_rows)) |>
      dplyr::rename_with(~ paste0(.x, "_", which), c(v, lo, hi, ev, n))
  }
  anyrows <- dplyr::full_join(mk(ao, "old"), mk(ai, "icd"), by = c("learner", "k", "kind")) %>%
    mutate(key = sprintf("%s_all_portable_from_eventAny_%s_at_rec_def%d", learner, kind, k),
           group = "Any-event models (AUC, 5 y)",
           model = sprintf("%s, all predictors: %s, evaluated at >= %d further stones", MOD[learner],
                           ifelse(kind == "applied", "trained on >= 1 (deployed model)", sprintf("trained on >= %d", k)), k),
           endpoint = sprintf(">= %d", k), primary = FALSE, exported = FALSE)
}
ord_g <- c("Any-event models (AUC, 5 y)", "Recurrent-event models (C-index, 5 y)", "Per-event models (AUC, 5 y)")
ci <- function(v, lo, hi) ifelse(is.na(v), "", sprintf("%.3f (%.3f to %.3f)", v, lo, hi))
fp <- function(x) ifelse(is.na(x), "", ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
evs <- function(e, n) ifelse(is.na(e), "", sprintf("%s / %s", format(e, big.mark = ","), format(n, big.mark = ",")))
out <- tab %>% transmute(
  group, key, model, endpoint, primary, exported,
  ukb_original = ci(ukb_test_value_old, ukb_test_lo_old, ukb_test_hi_old),
  ukb_icdpair  = ci(ukb_test_value_icd, ukb_test_lo_icd, ukb_test_hi_icd),
  ukb_events_original = evs(events_test_old, n_test_old), ukb_events_icdpair = evs(events_test_icd, n_test_icd),
  aou_original = ifelse(exported, ci(value_a, a_lo, a_hi), "not exported"),
  aou_icdpair  = ifelse(exported, ci(value_b, b_lo, b_hi), "not exported"),
  aou_delta = ifelse(exported, sprintf("%+.3f (%+.3f to %+.3f)", delta, delta_lo, delta_hi), ""),
  p = fp(p), p_holm = fp(p_holm),
  delta_num = delta, delta_lo, delta_hi, p_num = p, p_holm_num = p_holm, n_participants, n_events,
  ukb_original_num = ukb_test_value_old, ukb_icdpair_num = ukb_test_value_icd)
if (!is.null(anyrows)) out <- dplyr::bind_rows(out, anyrows %>% transmute(
  group, key, model, endpoint, primary, exported,
  ukb_original = ci(v_old, lo_old, hi_old), ukb_icdpair = ci(v_icd, lo_icd, hi_icd),
  ukb_events_original = evs(ev_old, n_old), ukb_events_icdpair = evs(ev_icd, n_icd),
  aou_original = "not exported", aou_icdpair = "not exported", aou_delta = "", p = "", p_holm = "",
  ukb_original_num = v_old, ukb_icdpair_num = v_icd))
## order: group; within any-event, exported >= 1 rows first then >= 2 / >= 3; per-event by stone, endpoint, learner
out <- out %>% mutate(o = match(group, ord_g),
                      stone = suppressWarnings(as.integer(sub("^.*from_event([1-4]).*$", "\\1", key))),
                      lrn = match(sub("_.*$", "", key), c("glm", "rf", "xgb", "pwp", "xgb", "deepsurv"))) %>%
  arrange(o, endpoint, dplyr::desc(exported), stone, lrn, key) %>% select(-o, -stone, -lrn)
write.csv(out, file.path(OUT, "tabS_definition_auc.csv"), row.names = FALSE)

## summary line for the text
s <- out %>% filter(exported) %>% summarise(n = n(), higher = sum(delta_num > 0), sig_higher = sum(delta_lo > 0), sig_lower = sum(delta_hi < 0),
                       holm_higher = sum(p_holm_num < 0.05 & delta_num > 0), holm_lower = sum(p_holm_num < 0.05 & delta_num < 0))
by <- out %>% filter(exported) %>% group_by(group) %>% summarise(n = n(), higher = sum(delta_num > 0), .groups = "drop")
saveRDS(list(table = out, summary = s, by_group = by, pop = POP), file.path(OUT, "tabS_definition_auc.rds"))
print(s); print(by)

if (requireNamespace("flextable", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
  library(flextable)
  w <- out %>% select(group, model, ukb_original, ukb_events_original, ukb_icdpair, ukb_events_icdpair, aou_original, aou_icdpair, aou_delta, p_holm)
  ft <- as.data.frame(w) %>% as_grouped_data(groups = "group") %>% as_flextable(hide_grouplabel = TRUE) %>%
    set_header_labels(model = "Model", ukb_original = "Original", ukb_events_original = "events / n",
                      ukb_icdpair = "ICD-pair", ukb_events_icdpair = "events / n",
                      aou_original = "Original", aou_icdpair = "ICD-pair", aou_delta = "Difference, ICD-pair \u2212 original (95% CI)",
                      p_holm = "p (Holm)") %>%
    add_header_row(values = c("", "UK Biobank internal test", "All of Us external validation (same participants and outcome)"),
                   colwidths = c(1, 4, 4)) %>%
    bold(i = ~ !is.na(group), part = "body") %>% fontsize(size = 7, part = "all") %>%
    width(j = 1, width = 2.3) %>% width(j = c(2, 4, 6, 7), width = 1.0) %>% width(j = c(3, 5), width = 0.6) %>% width(j = 8, width = 1.2) %>% width(j = 9, width = 0.45) %>%
    add_footer_lines(c(
      sprintf("All of Us: %s. Both model sets scored on the same participants against the same All of Us outcome; difference and p from the paired bootstrap; Holm adjustment across the %d exported comparisons. Models not exported to All of Us have internal results only.", POP, sum(out$exported)),
      "UK Biobank internal test: each definition evaluated on its own outcome and test split, so these columns describe each model set but do not compare the definitions on common ground. events / n: test-split events (approximate for per-event models, from the IPCW prevalence) and rows. Any-event rows at >= 2 and >= 3: the deployed >= 1 model applied unchanged, and a model of the same learner trained on that endpoint with the same participant split (run_anyevent_k123_ukb.R).",
      "AUC: IPCW time-dependent AUC for the 5-year outcome. C-index: recurrent-event C-index, 5 years. PRS, polygenic risk score; PWP, Prentice-Williams-Peterson.")) %>%
    fontsize(size = 7, part = "footer")
  doc <- officer::read_docx() %>%
    officer::body_add_par("Discrimination by recurrence definition, internal and external validation", style = "heading 2") %>%
    body_add_flextable(ft)
  print(doc, target = file.path(OUT, "tabS_definition_auc.docx"))
}
