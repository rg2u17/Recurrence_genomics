## run_dca_ci_ukb.R: bootstrap CIs for the decision curves of reporting/22_decision_curves.R, UK Biobank test
## split, models as is (the counterpart of All of Us 07 cell 10i-ii). Three rows:
##   first : logistic regression, all features, 1st-stone model (per-event test rows)
##   any   : logistic regression, all features, any-event model (pooled test rows)
##   rec   : PWP gap-time + PRS, 5-y risk of the next stone (test intervals, as ml_28)
## At 5/10/15/20%: net benefit of the model, follow up all, EAU high risk (and, in the pooled and recurrent
## rows, EAU high risk or >= 2 stones), and the paired differences model - follow up all, model - better
## default (max(all, none)), model - EAU, model - EAU or >= 2 stones, EAU - follow up all.
## Participant-clustered bootstrap, B = 500, seed 42; every strategy is scored on the same resampled rows, so
## differences are paired. All strategies use the model's own rows (EAU attached per stone, as .eau_at_stone),
## so EAU values can differ in the 3rd decimal from the decision curves, which score the comparators on the
## full grid rows. Reads cache_<def>/ (11_predictions.rds, 07b_clean_dr.csv, 04_ag_intervals.csv,
## 09_registry.rds); writes cfg$OUT_DIR/dca_ci_ukb.csv (aggregate only).
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_dca_ci_ukb.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_15_pwp_reporting.R"); source("R/ml_28_recurrent_calibration.R")
load_ml_packages()
suppressPackageStartupMessages(library(dplyr))
cat("cache:", cfg$CACHE_DIR, "| outputs:", cfg$OUT_DIR, "\n")

B_DCA <- 500L; PT <- c(0.05, 0.10, 0.15, 0.20)
KEYS <- c(first = "glm_all_portable_from_event1_rec_def1",
          any   = "glm_all_portable_from_eventAny_rec_def1",
          rec   = "pwp_gt_all_portable_prs_ag")

rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")

## one frame per row: participant_id, from_event_num, pred, y, w, eau_high
frames <- list()
pr <- readRDS(file.path(cfg$CACHE_DIR, "11_predictions.rds")) |>
  dplyr::filter(kind == "binary", cohort == "UKB (MA PRS)", key %in% KEYS[c("first", "any")])
for (r in c("first", "any")) {
  d <- pr |> dplyr::filter(key == KEYS[[r]]) |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     from_event_num = as.integer(from_event), pred, y = as.integer(y), w = ipcw)
  frames[[r]] <- .eau_at_stone(d, clean_df)
}
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
fr  <- .rc_frames(registry[[KEYS[["rec"]]]], clean_df, ag_df)
lab <- .interval_labels(fr$test)
frames$rec <- .eau_at_stone(tibble::tibble(participant_id = as.character(fr$test$participant_id),
                                           from_event_num = as.integer(fr$test$from_event_num),
                                           pred = .rc_risk(fr, fr$test), y = as.integer(lab$y), w = lab$w),
                            clean_df)
rm(pr, ag_df, registry, fr, lab)

## statistics on rows r (paired)
stat <- function(d, r, eau2) {
  y <- d$y[r]; w <- d$w[r]
  prev <- sum(w * y) / sum(w)
  all  <- prev - (1 - prev) * PT / (1 - PT)
  m    <- .net_benefit(d$pred[r], y, PT, w)
  e    <- .net_benefit(as.numeric(d$eau_high[r]), y, PT, w)
  e2   <- if (eau2) .net_benefit(as.numeric(pmax(d$eau_high[r], as.integer(d$from_event_num[r] >= 2L),
                                                 na.rm = TRUE)), y, PT, w) else rep(NA_real_, length(PT))
  out <- rbind(model = m, follow_all = all, eau = e, eau_or_2 = e2,
               model_minus_all = m - all, model_minus_default = m - pmax(all, 0),
               model_minus_eau = m - e, model_minus_eau_or_2 = m - e2, eau_minus_all = e - all)
  stats::setNames(as.vector(out), paste(rep(rownames(out), times = length(PT)),
                                        rep(PT, each = nrow(out)), sep = "|"))
}

res <- list()
for (r in names(frames)) {
  d <- frames[[r]]
  d <- d[is.finite(d$pred) & !is.na(d$y) & is.finite(d$w) & d$w > 0, ]
  eau2 <- r != "first"
  est <- stat(d, seq_len(nrow(d)), eau2)
  idx <- split(seq_len(nrow(d)), d$participant_id); n <- length(idx)
  set.seed(42)
  bt <- vapply(seq_len(B_DCA), function(b)
    stat(d, unlist(idx[sample.int(n, n, replace = TRUE)], use.names = FALSE), eau2), numeric(length(est)))
  res[[r]] <- tibble::tibble(row = r, key = KEYS[[r]], cohort = "UK Biobank test", version = "as is",
    measure = sub("\\|.*$", "", names(est)), threshold = as.numeric(sub("^.*\\|", "", names(est))),
    est = unname(est),
    lo = apply(bt, 1, stats::quantile, 0.025, na.rm = TRUE),
    hi = apply(bt, 1, stats::quantile, 0.975, na.rm = TRUE),
    n_boot_ok = rowSums(is.finite(bt)),
    n_rows = nrow(d), n_participants = n, n_events = sum(d$y), prevalence_ipcw = sum(d$w * d$y) / sum(d$w),
    eau_attached = mean(!is.na(d$eau_high))) |>
    dplyr::filter(is.finite(est))
}
out <- dplyr::bind_rows(res)
utils::write.csv(out, file.path(cfg$OUT_DIR, "dca_ci_ukb.csv"), row.names = FALSE)
cat("\nwrote", file.path(cfg$OUT_DIR, "dca_ci_ukb.csv"), "\n\nAt 20%:\n")
print(as.data.frame(out |> dplyr::filter(threshold == 0.2) |>
  dplyr::transmute(row, measure, est = round(est, 4), lo = round(lo, 4), hi = round(hi, 4), n_rows, n_events)),
  right = FALSE)
