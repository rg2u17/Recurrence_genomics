## run_anyevent_k123_ukb.R: any-event models trained on >= 1, >= 2 and >= 3 further stones within 5 years, against
## the deployed approach (the >= 1 model applied unchanged to the >= 2 / >= 3 endpoints), UK Biobank, one
## definition per run.
## Data: the pipeline's any-event frames (.get_prepared(..., "all_portable_from_eventAny_k<k>"): one row per
##   participant x stone reached, label and IPCW for that k), the predictors of the deployed any-event models.
## Split: the >= 1 model's participant split (train / calibration / validation / test) and inner CV folds are
##   imposed on the >= 2 and >= 3 frames, so every comparison is out of sample for both models.
## Fitting: run_cv() as the factorial loop (rf-MICE recipe per fold, CV over the learner's grid on the training
##   split, final fit, Platt on the calibration split). Learners: logistic regression and XGBoost. The >= 1
##   models are the cached, exported ones (not refitted).
## Evaluation: IPCW AUC (auc_weighted) on (a) validation + test and (b) test alone, for the k-trained model and
##   the >= 1 model on the same rows; paired participant-clustered bootstrap (K123_B, default 500) of the difference.
## Participant-level frames stay in memory; writes anyevent_k123_auc.csv to cfg$OUT_DIR (aggregate only).
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_anyevent_k123_ukb.R   (from ukb/ml/; and config_original.R)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
suppressMessages(load_ml_packages())
cat("cache:", cfg$CACHE_DIR, "| outputs:", cfg$OUT_DIR, "\n")
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv" else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
B <- as.integer(Sys.getenv("K123_B", "500"))
LEARN <- c(glm = "glm", xgb = "xgb")

## the deployed >= 1 cells and their split
k1 <- lapply(LEARN, function(m) {
  ent <- registry[[sprintf("%s_all_portable_from_eventAny_rec_def1", m)]]
  list(ent = ent, cell = load_cell(ent, clean_df, ag_df))
})
fc  <- k1$glm$ent$feat_cols
s1  <- k1$glm$cell$splits
stopifnot(identical(sort(s1$test_pids), sort(k1$xgb$cell$splits$test_pids)))
## >= 1 fold membership by participant
fold_of <- unlist(lapply(seq_along(s1$folds), function(j) setNames(rep(j, length(s1$folds[[j]]$val_pids)), s1$folds[[j]]$val_pids)))

impose_split <- function(df) {
  pid <- as.character(df$participant_id)
  ix  <- function(p) which(pid %in% p)
  tr  <- ix(s1$train_pids)
  folds <- lapply(seq_along(s1$folds), function(j) {
    v <- tr[fold_of[pid[tr]] %in% j]; t <- setdiff(tr, v)
    list(train_rows = t, val_rows = v, train_pids = unique(pid[t]), val_pids = unique(pid[v]))
  })
  list(train_pids = s1$train_pids, cal_pids = s1$cal_pids, val_pids = s1$val_pids, test_pids = s1$test_pids,
       train_idx = tr, cal_idx = ix(s1$cal_pids), val_idx = ix(s1$val_pids), test_idx = ix(s1$test_pids),
       folds = folds)
}
pred_with <- function(recipe, state, fit, rows) {
  pp <- recipe$transform(state, rows, in_training = FALSE)
  as.numeric(fit$predict_risk(pp))
}

out <- list()
for (k in 1:3) {
  prep <- .get_prepared("binary", clean_df, ag_df, fc, sprintf("all_portable_from_eventAny_k%d", k), "actual")
  df <- prep$df
  sp <- if (k == 1L) s1 else impose_split(df)
  if (k == 1L) stopifnot(nrow(df) == nrow(k1$glm$cell$df))
  cat(sprintf("\n== >= %d further stones: %d rows, %d events | train %d rows (%d events) | val+test %d rows (%d events)\n", k,
              nrow(df), sum(df$actual == 1), length(sp$train_idx), sum(df$actual[sp$train_idx] == 1),
              length(c(sp$val_idx, sp$test_idx)), sum(df$actual[c(sp$val_idx, sp$test_idx)] == 1)))
  for (m in names(LEARN)) {
    if (k == 1L) {
      res_k <- k1[[m]]$cell$res; rec_k <- k1[[m]]$cell$recipe
    } else {
      set.seed(cfg$SEED)
      res_k <- run_cv(df, sp, fitter = switch(m, glm = fit_glm_binary, xgb = fit_xgb_binary),
                      hp_grid = switch(m, glm = glm_grid, xgb = xgb_grid), recipe = prep$recipe,
                      feat_cols = prep$fc, metric_fn = function(d, p) auc_binary(d$actual, p),
                      outcome_type = "binary", outcome_col = "actual")
      rec_k <- prep$recipe
    }
    for (ev in c("val+test", "test")) {
      rows_i <- if (ev == "test") sp$test_idx else c(sp$val_idx, sp$test_idx)
      d <- df[rows_i, , drop = FALSE]
      p_k  <- pred_with(rec_k, res_k$recipe_state, res_k$final_fit, d)
      p_1  <- pred_with(k1[[m]]$cell$recipe, k1[[m]]$cell$res$recipe_state, k1[[m]]$cell$res$final_fit, d)
      y <- as.integer(d$actual); w <- as.numeric(d$ipcw); w[!is.finite(w)] <- 0
      ok <- !is.na(y) & w > 0 & is.finite(p_k) & is.finite(p_1)
      y <- y[ok]; w <- w[ok]; p_k <- p_k[ok]; p_1 <- p_1[ok]; pid <- as.character(d$participant_id[ok])
      f <- function(r) c(auc_weighted(y[r], p_1[r], w[r]), auc_weighted(y[r], p_k[r], w[r]))
      est <- f(seq_along(y))
      idx <- split(seq_along(y), pid); n <- length(idx)
      set.seed(2026)
      bt <- t(vapply(seq_len(B), function(b) f(unlist(idx[sample.int(n, n, replace = TRUE)], use.names = FALSE)), numeric(2)))
      q <- function(x) unname(stats::quantile(x, c(.025, .975), na.rm = TRUE))
      dl <- bt[, 2] - bt[, 1]
      out[[paste(k, m, ev)]] <- data.frame(
        k = k, learner = m, eval_set = ev, n_rows = length(y), n_participants = n, n_events = sum(y),
        auc_k1_model = est[1], k1_lo = q(bt[, 1])[1], k1_hi = q(bt[, 1])[2],
        auc_k_model = est[2], k_lo = q(bt[, 2])[1], k_hi = q(bt[, 2])[2],
        delta = est[2] - est[1], delta_lo = q(dl)[1], delta_hi = q(dl)[2],
        p = min(1, 2 * min(mean(dl <= 0, na.rm = TRUE), mean(dl >= 0, na.rm = TRUE))),
        best_hp = paste(names(res_k$best_hp), unlist(res_k$best_hp), sep = "=", collapse = ";"))
      cat(sprintf("  %-3s %-8s n=%5d ev=%4d | >=1 model %.3f (%.3f-%.3f) | >=%d model %.3f (%.3f-%.3f) | diff %+.3f (%+.3f to %+.3f)\n",
                  m, ev, length(y), sum(y), est[1], q(bt[, 1])[1], q(bt[, 1])[2], k, est[2], q(bt[, 2])[1], q(bt[, 2])[2],
                  est[2] - est[1], q(dl)[1], q(dl)[2]))
    }
  }
}
res <- do.call(rbind, out); res$set <- basename(cfg$OUT_DIR)
write.csv(res, file.path(cfg$OUT_DIR, "anyevent_k123_auc.csv"), row.names = FALSE)
cat("\nwrote", file.path(cfg$OUT_DIR, "anyevent_k123_auc.csv"), "\n")
