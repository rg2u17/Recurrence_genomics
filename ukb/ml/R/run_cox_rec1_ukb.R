## run_cox_rec1_ukb.R: Cox regression versions of the six exported logistic regression models for >= 1 further
## stone within 5 years, added alongside them (the logistic models remain the main set), UK Biobank, ICD-pair
## definition.
## Models (key glm_* -> cox_*): per-event stones 1, 3 and 4 (all_portable), stone 1 clinical, any-event
##   all_portable and all_portable_prs. Same predictors (the logistic model's fitted feature set), participant
##   split, imputation (the logistic cell's MICE state fitted on the training split), Platt step on the
##   calibration split, and validation-split operating points / tier cuts.
## Outcome: time from the starting stone to the next stone, censored at death, end of follow-up or 5 years
##   (cfg$FOLLOW_UP_YRS). The logistic frames hold only rows with a known 5-year status; the Cox fit also uses
##   rows censored before 5 years. Those rows join the training split only (no 5-year label, so never in a
##   calibration / validation / test evaluation; in the any-event frame a participant already in another split
##   keeps that split).
## 5-year risk: 1 - exp(-H0(5) * exp(lp)), Breslow baseline at the covariate means, then Platt. Ties: Breslow.
##   Any-event: one row per participant x stone, unstratified (as the logistic any-event model).
## Evaluation (internal test split, labelled rows): IPCW AUC of the Cox and logistic models on the same rows,
##   participant-clustered paired bootstrap (COX_B, default 500).
## Outputs (aggregate unless stated):
##   <OUT_DIR>/models_slim_cox/   models_slim plus the six cox_* bundles, with manifest_slim.csv,
##                                operating_points.csv and tier_cuts.csv extended (uploaded to All of Us
##                                in place of models_slim)
##   <OUT_DIR>/cox_rec1_vs_glm_ukb.csv       test AUC, Cox vs logistic
##   <OUT_DIR>/cox_rec1_coefficients_ukb.csv hazard ratios (per unit) of the six Cox models
##   <CACHE_DIR>/11_predictions_cox.rds     test-split predictions in the 11_predictions.rds format
##                                          (participant level, stays in the cache)
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_cox_rec1_ukb.R   (from ukb/ml/; ICD-pair definition only)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
suppressMessages(load_ml_packages())
source("R/slim_model_bundles.R")                       # scan_for_rows()
cat("cache:", cfg$CACHE_DIR, "| outputs:", cfg$OUT_DIR, "\n")
H  <- cfg$FOLLOW_UP_YRS; stopifnot(H == 5)
B  <- as.integer(Sys.getenv("COX_B", "500"))
SLIM_IN  <- file.path(cfg$OUT_DIR, "models_slim")
SLIM_OUT <- file.path(cfg$OUT_DIR, "models_slim_cox")
KEYS <- c("glm_all_portable_from_event1_rec_def1", "glm_clinical_from_event1_rec_def1",
          "glm_all_portable_from_event3_rec_def1", "glm_all_portable_from_event4_rec_def1",
          "glm_all_portable_from_eventAny_rec_def1", "glm_all_portable_prs_from_eventAny_rec_def1")

rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv" else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))

## ---- time to the next stone for EVERY grid row (labelled or censored before 5 y) ----
grid <- .grid_outcomes() |> dplyr::mutate(participant_id = as.character(participant_id),
                                          from_event = as.integer(from_event), start_date = as.Date(start_date))
kt <- .kth_event_times(grid) |> dplyr::transmute(participant_id, start_date = .start, t_k1)
tte <- grid |> dplyr::left_join(kt, by = c("participant_id", "start_date")) |>
  dplyr::mutate(t1 = dplyr::coalesce(t_k1, Inf), cens = pmin(follow_up_from_start_years, H),
                status = as.integer(t1 <= cens + 1e-6),       # a stone on the last day of follow-up counts (CSV rounding)
                time = ifelse(status == 1L, pmin(t1, cens + 1e-6), cens)) |>
  dplyr::select(participant_id, from_event, time, status, actual_k1, ipcw_k1)
## consistency with the section-6 labels: a labelled case had its stone by 5 y, a control none
chk <- tte |> dplyr::filter(!is.na(actual_k1))
stopifnot(all(chk$status[chk$actual_k1 == 1] == 1), all(chk$status[chk$actual_k1 == 0] == 0))
cat(sprintf("grid rows %d: labelled %d (cases %d), censored before %d y %d\n", nrow(tte), nrow(chk),
            sum(chk$actual_k1), H, sum(is.na(tte$actual_k1))))

## grid with the censored rows kept: prep_binary_grid() drops rows whose label is NA, so give
## them a placeholder label and restore NA afterwards (labels are re-joined from `tte`)
grid_keep <- .grid_outcomes(); grid_keep$actual_k1[is.na(grid_keep$actual_k1)] <- 0L

## ---- helpers ---------------------------------------------------------------
make_cox_predict <- function(fc, beta, mu, H5) {     # closure env holds coefficients only
  force(fc); force(beta); force(mu); force(H5)
  function(newdata, times = NULL) {
    X <- vapply(fc, function(cn) suppressWarnings(as.numeric(newdata[[cn]])), numeric(nrow(newdata)))
    if (!is.matrix(X)) X <- matrix(X, nrow = nrow(newdata), dimnames = list(NULL, fc))
    lp <- drop(sweep(X, 2, mu) %*% beta)
    1 - exp(-H5 * exp(lp))
  }
}
q  <- function(x) unname(stats::quantile(x, c(.025, .975), na.rm = TRUE))
s_of <- function(fe) if (identical(fe, "Any")) "Any" else as.integer(fe)

dir.create(SLIM_OUT, showWarnings = FALSE)
for (f in list.files(SLIM_IN)) file.copy(file.path(SLIM_IN, f), file.path(SLIM_OUT, f), overwrite = TRUE)
man <- read.csv(file.path(SLIM_IN, "manifest_slim.csv"))
ops <- read.csv(file.path(SLIM_IN, "operating_points.csv"))
tcs <- read.csv(file.path(SLIM_IN, "tier_cuts.csv"))

cmp <- list(); coefs <- list(); preds <- list()
for (k in KEYS) {
  cat("\n==", k, "\n")
  ent  <- registry[[k]]; cell <- load_cell(ent, clean_df, ag_df)
  lr_fit <- cell$res$final_fit; fc <- lr_fit$feat_cols
  fe <- s_of(sub(".*_from_event(Any|[0-9]+)_rec_def1$", "\\1", k))
  ## extended frame (labelled + censored rows), same feature construction as the logistic frame
  dfx <- prep_binary_grid(clean_df, grid_keep, fe, 1L, ent$feat_cols) |>
    dplyr::mutate(participant_id = as.character(participant_id), from_event = as.integer(from_event)) |>
    dplyr::select(-actual, -ipcw) |>
    dplyr::inner_join(tte, by = c("participant_id", "from_event")) |>
    dplyr::rename(actual = actual_k1, ipcw = ipcw_k1)
  nl <- sum(!is.na(dfx$actual)); stopifnot(nl == nrow(cell$df))      # labelled rows == the logistic frame
  sp <- cell$splits; pid <- dfx$participant_id
  split_of <- ifelse(pid %in% sp$test_pids, "test", ifelse(pid %in% sp$val_pids, "val",
              ifelse(pid %in% sp$cal_pids, "cal", "train")))
  ## a censored row of a cal/val/test participant stays in that split but is never evaluated
  tr <- which(split_of == "train")
  cat(sprintf("  rows %d (labelled %d) | train %d rows, %d events | extra censored rows in train %d\n",
              nrow(dfx), nl, length(tr), sum(dfx$status[tr]), sum(is.na(dfx$actual[tr]))))
  st <- cell$res$recipe_state
  pp_tr <- cell$recipe$transform(st, dfx[tr, , drop = FALSE], in_training = TRUE)
  X <- as.data.frame(lapply(fc, function(cn) suppressWarnings(as.numeric(pp_tr[[cn]])))); names(X) <- fc
  keep <- vapply(X, function(v) length(unique(v[is.finite(v)])) > 1L, logical(1)); fc2 <- fc[keep]
  fit <- survival::coxph(survival::Surv(pp_tr$time, pp_tr$status) ~ ., data = X[, fc2, drop = FALSE],
                         ties = "breslow", x = FALSE, y = FALSE, model = FALSE)
  beta <- stats::coef(fit); al <- is.na(beta); if (any(al)) cat("  aliased, dropped:", names(beta)[al], "\n")
  fc3 <- names(beta)[!al]; beta <- beta[!al]
  mu <- colMeans(X[, fc3, drop = FALSE], na.rm = TRUE)
  bh <- survival::basehaz(fit, centered = TRUE); H5 <- max(bh$hazard[bh$time <= H])
  pr_fun <- make_cox_predict(fc3, beta, mu, H5)
  ## Platt on the labelled calibration rows; tiers / operating points on the labelled validation rows
  sc <- function(idx) { d <- dfx[idx, , drop = FALSE]; pp <- cell$recipe$transform(st, d, in_training = FALSE)
    list(pp = pp, p = pr_fun(pp)) }
  lab <- !is.na(dfx$actual)
  ca <- sc(which(split_of == "cal" & lab)); platt <- fit_platt(ca$p, ca$pp$actual, ca$pp$ipcw)
  va <- sc(which(split_of == "val" & lab)); pv <- apply_platt(platt, va$p)
  op <- derive_operating_points(pv, va$pp$actual, va$pp$ipcw)
  tcut <- derive_tier_cuts(pv, va$pp$actual, va$pp$ipcw)
  ## UKB internal test: Cox vs logistic on the same labelled rows
  te_i <- which(split_of == "test" & lab); te <- sc(te_i); pc <- apply_platt(platt, te$p)
  pl <- apply_platt(cell$res$platt, lr_fit$predict_risk(te$pp))
  y <- as.integer(te$pp$actual); w <- as.numeric(te$pp$ipcw); id <- te$pp$participant_id
  f2 <- function(r) c(auc_weighted(y[r], pc[r], w[r]), auc_weighted(y[r], pl[r], w[r]))
  est <- f2(seq_along(y)); ix <- split(seq_along(y), id); n <- length(ix); set.seed(2026)
  bt <- t(vapply(seq_len(B), function(b) f2(unlist(ix[sample.int(n, n, replace = TRUE)], use.names = FALSE)), numeric(2)))
  dl <- bt[, 1] - bt[, 2]
  cat(sprintf("  test AUC: Cox %.3f (%.3f-%.3f) | logistic %.3f (%.3f-%.3f) | diff %+.3f (%+.3f to %+.3f) | Platt a=%.2f b=%.2f\n",
              est[1], q(bt[, 1])[1], q(bt[, 1])[2], est[2], q(bt[, 2])[1], q(bt[, 2])[2], est[1] - est[2], q(dl)[1], q(dl)[2],
              platt$a %||% NA, platt$b %||% NA))
  nk <- sub("^glm_", "cox_", k)
  preds[[k]] <- tibble::tibble(key = nk, model = "cox", label = ent$label, outcome = ent$outcome, kind = "binary",
    cohort = "UKB (MA PRS)", participant_id = as.character(id), pred = pc, y = y, ipcw = w,
    from_event = as.integer(te$pp$from_event))   # test split; participant-level, cache only
  cmp[[k]] <- data.frame(key_logistic = k, key_cox = nk, n_rows_test = length(y), n_participants_test = n, n_events_test = sum(y),
    n_train_rows_cox = length(tr), n_train_events_cox = sum(dfx$status[tr]), n_features = length(fc3),
    auc_cox = est[1], cox_lo = q(bt[, 1])[1], cox_hi = q(bt[, 1])[2],
    auc_logistic = est[2], logistic_lo = q(bt[, 2])[1], logistic_hi = q(bt[, 2])[2],
    delta = est[1] - est[2], delta_lo = q(dl)[1], delta_hi = q(dl)[2], H0_5 = H5,
    platt_a = platt$a %||% NA, platt_b = platt$b %||% NA)
  se <- sqrt(diag(stats::vcov(fit)))[fc3]
  coefs[[k]] <- data.frame(key = nk, term = fc3, log_hr = unname(beta), se = unname(se),
                           hr = exp(unname(beta)), hr_lo = exp(unname(beta) - 1.96 * se), hr_hi = exp(unname(beta) + 1.96 * se),
                           p = 2 * stats::pnorm(-abs(unname(beta) / se)))
  ## bundle: the logistic slim bundle (slim recipe + statistics-only imputer) with the Cox fit swapped in
  b <- readRDS(file.path(SLIM_IN, sprintf("model_%s.rds", k)))
  b$key <- nk; b$model <- "cox"; b$kind <- "cox_binary"
  b$fit <- list(kind = "cox_binary", feat_cols = fc3, coef = beta, means = mu, H0_5 = H5, horizon = H,
                predict_risk = pr_fun)
  b$platt <- platt; b$operating_points <- op
  b$tier_cuts <- if (is.null(tcut)) NULL else list(low = tcut$tier_low, high = tcut$tier_high)
  b$best_hp <- list(.dummy = 1L); b$best_cv_metric <- NA_real_
  b$trained_n <- length(tr); b$n_features <- length(fc3)
  b$note <- "Cox regression (time to next stone, censored at death / end of follow-up / 5 y), Breslow 5-y risk, Platt-calibrated; shipped alongside the logistic model"
  ## safety: nothing row-shaped may travel, and the slim bundle must score like the fitted model
  sr <- scan_for_rows(b); if (nrow(sr)) { print(sr); stop("row-shaped object in ", nk) }
  chk_pp <- b$recipe$transform(b$recipe_state, dfx[te_i[seq_len(min(200, length(te_i)))], , drop = FALSE], in_training = FALSE)
  ps <- b$fit$predict_risk(chk_pp); stopifnot(all(is.finite(ps)), all(ps > 0 & ps < 1))
  fn <- sprintf("model_%s.rds", nk); saveRDS(b, file.path(SLIM_OUT, fn))
  ## manifest / operating points / tier cuts
  r <- man[man$key == k, ]; stopifnot(nrow(r) == 1)
  r$key <- nk; r$model <- "cox"; r$kind <- "cox_binary"; r$n_features <- length(fc3)
  r$ukb_test_metric <- "AUC"; r$ukb_test_value <- est[1]; r$ukb_test_lo <- q(bt[, 1])[1]; r$ukb_test_hi <- q(bt[, 1])[2]
  r$file <- fn; r$mb <- round(file.size(file.path(SLIM_OUT, fn)) / 2^20, 2)
  man <- rbind(man, r)
  ops <- rbind(ops, data.frame(key = nk, outcome = r$outcome, rule_out = op$rule_out, balanced = op$balanced, rule_in = op$rule_in))
  if (!is.null(tcut)) tcs <- rbind(tcs, data.frame(key = nk, outcome = r$outcome, scheme = "rate", tier_low = tcut$tier_low, tier_high = tcut$tier_high))
  if (is.finite(op$rule_out) && is.finite(op$rule_in) && op$rule_out < op$rule_in)
    tcs <- rbind(tcs, data.frame(key = nk, outcome = r$outcome, scheme = "sens_spec", tier_low = op$rule_out, tier_high = op$rule_in))
  rm(cell, dfx, pp_tr, X, fit); gc(verbose = FALSE)
}
write.csv(man[order(man$key), ], file.path(SLIM_OUT, "manifest_slim.csv"), row.names = FALSE)
write.csv(ops, file.path(SLIM_OUT, "operating_points.csv"), row.names = FALSE)
write.csv(tcs, file.path(SLIM_OUT, "tier_cuts.csv"), row.names = FALSE)
res <- do.call(rbind, cmp); write.csv(res, file.path(cfg$OUT_DIR, "cox_rec1_vs_glm_ukb.csv"), row.names = FALSE)
write.csv(do.call(rbind, coefs), file.path(cfg$OUT_DIR, "cox_rec1_coefficients_ukb.csv"), row.names = FALSE)
## UKB test-split predictions in the 11_predictions.rds format, for the UKB-side figure scripts
## (participant-level: written to the CACHE only, never to outputs)
saveRDS(dplyr::bind_rows(preds), file.path(cfg$CACHE_DIR, "11_predictions_cox.rds"))
stopifnot(all(KEYS %in% man$key), sum(grepl("^cox_", man$key)) == length(KEYS), !anyDuplicated(man$key))
cat("\nwrote", SLIM_OUT, "(", nrow(man), "bundles ) and cox_rec1_*_ukb.csv\n")
print(res[, c("key_cox", "auc_cox", "cox_lo", "cox_hi", "auc_logistic", "delta", "delta_lo", "delta_hi")], digits = 3)
