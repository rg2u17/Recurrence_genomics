## =============================================================================
## ml_09_modelling.R — model fitters, the CV + grid-search engine and the
## factorial driver (feature group x model x target). Binary targets (>=1/>=2/>=3
## @5y) and recurrent-event targets (PWP, frailty, RSF, XGBoost-Cox, CPIU, DeepHit/
## DeepSurv), all patient-blocked. Each cell is cached in cfg$ML_CACHE_DIR
## (resumable); the in-memory registry holds no fits or data.
## =============================================================================

## ---- metric helpers -------------------------------------------------------
auc_binary <- function(actual, pred_prob) {
  ok <- !is.na(actual) & !is.na(pred_prob)
  if (sum(ok) < 10L || length(unique(actual[ok])) < 2L) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(actual[ok], pred_prob[ok], quiet = TRUE)))
}

# Platt scaling: 1-D logistic recalibration of model probabilities, fit on the
# held-out calibration set (class balancing inflates raw probabilities). Returns
# (a,b) for p* = plogis(a + b * logit(p)); rank (hence AUC) is preserved.
# `w` = IPCW weights (ml_04b): recalibrates to the censoring-corrected risk.
fit_platt <- function(p, y, w = NULL) {
  if (is.null(w)) w <- rep(1, length(p))
  ok <- is.finite(p) & !is.na(y) & is.finite(w) & w > 0
  p <- p[ok]; y <- suppressWarnings(as.integer(y[ok])); w <- w[ok]
  if (length(p) < 20L || length(unique(y)) < 2L) return(NULL)
  z   <- stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
  fit <- tryCatch(stats::glm(y ~ z, weights = w / mean(w), family = stats::quasibinomial()),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  co <- stats::coef(fit); list(a = unname(co[1]), b = unname(co[2]))
}
apply_platt <- function(platt, p) {
  if (is.null(platt) || !all(c("a", "b") %in% names(platt))) return(p)
  stats::plogis(platt$a + platt$b * stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6)))
}
cindex_survival <- function(df, pred_risk) {
  ok <- is.finite(pred_risk)
  if (sum(ok) < 50L) return(NA_real_)
  fit <- tryCatch(survival::concordance(
    survival::Surv(df$tstart[ok], df$tstop[ok], df$event[ok]) ~ pred_risk[ok],
    reverse = TRUE), error = function(e) NULL)
  if (is.null(fit)) NA_real_ else as.numeric(fit$concordance)
}
# C-index reported for the recurrent-event models: gap time from each interval's
# start, truncated at the horizon (ymax = 5 y), stratified by event number (events
# beyond the 4th pooled). cindex_survival() (untruncated, total time) is the CV
# tuning metric and is also reported as Cindex_harrell_total.
cindex_5y <- function(df, pred_risk, horizon = cfg$FOLLOW_UP_YRS %||% 5,
                      max_stratum = 4L) {
  ok <- is.finite(pred_risk) & is.finite(df$tstart) & is.finite(df$tstop) &
        df$tstop > df$tstart & !is.na(df$event)
  if (sum(ok) < 50L) return(NA_real_)
  gap <- (df$tstop - df$tstart)[ok]; ev <- as.integer(df$event[ok]); pr <- pred_risk[ok]
  st  <- if ("from_event_num" %in% names(df))
           pmin(as.integer(df$from_event_num[ok]), max_stratum) else rep(1L, sum(ok))
  fit <- tryCatch(survival::concordance(survival::Surv(gap, ev) ~ pr + strata(st),
                                        reverse = TRUE, ymax = horizon),
                  error = function(e) NULL)
  if (is.null(fit)) NA_real_ else as.numeric(fit$concordance)
}
cluster_bootstrap <- function(metric_fn, df, pred, id_col = "participant_id",
                              B = cfg$B_BOOT, seed = cfg$SEED) {
  set.seed(seed)
  idx <- split(seq_len(nrow(df)), as.character(df[[id_col]]))   # rows per participant, once
  vals <- vapply(seq_len(B), function(b) {
    rows <- unlist(idx[sample.int(length(idx), length(idx), replace = TRUE)], use.names = FALSE)
    metric_fn(df[rows, , drop = FALSE], pred[rows])
  }, numeric(1))
  vals <- vals[is.finite(vals)]
  if (length(vals) < 5L) return(c(lo = NA_real_, hi = NA_real_))
  c(lo = unname(stats::quantile(vals, 0.025)), hi = unname(stats::quantile(vals, 0.975)))
}

## ---- fitters --------------------------------------------------------------
# rfsrc has no counting-process response, so RSF is fitted on gap time with
# `tstart` as a covariate (the same design as fit_xgb_ag / DeepHit / DeepSurv).
# Within-participant correlation is not modelled.
fit_rsf <- function(train_df, hp, feat_cols, seed = cfg$SEED, ...) {
  set.seed(seed)
  fc  <- union(intersect(feat_cols, names(train_df)), "tstart")
  des <- .rf_na_design(train_df, fc)
  d   <- des$x
  d$.gap   <- pmax(train_df$tstop - train_df$tstart, 1e-6)
  d$.event <- as.integer(train_df$event)
  # Each tree is grown on a subsample of rows to bound the fit cost.
  ss <- min(hp$sampsize %||% 8000L, nrow(d))
  # mtry cannot exceed the predictor count (small UMAP blocks).
  mt <- min(hp$mtry, ncol(des$x))
  fit <- randomForestSRC::rfsrc(
    stats::as.formula(paste0("Surv(.gap, .event) ~ ",
                             paste(names(des$x), collapse = " + "))),
    data = d, ntree = hp$ntree, mtry = mt, nodesize = hp$nodesize,
    splitrule = "logrank", samptype = "swor", sampsize = ss, importance = "none")
  fill <- des$fill
  list(kind = "rsf", model = fit, feat_cols = fc,
       # $predicted is rfsrc's mortality (expected events) — higher = worse,
       # which is the orientation cindex_survival() expects.
       predict_risk = function(newdata, times = NULL)
         as.numeric(predict(fit, newdata = .rf_na_design(newdata, fc, fill)$x)$predicted))
}
fit_rf_binary <- function(train_df, hp, feat_cols, outcome_col = "actual",
                          seed = cfg$SEED, ...) {
  set.seed(seed)
  fc <- intersect(feat_cols, names(train_df))
  y  <- factor(train_df[[outcome_col]], levels = c(0L, 1L), labels = c("neg", "pos"))
  # class imbalance: draw a class-balanced bootstrap per tree (the RF analogue of
  # scale_pos_weight) so the minority class is not swamped, while keeping the
  # full training set (no synthetic rows -> calibration preserved).
  nmin <- min(table(y))
  ss   <- if (nmin >= 1L) c(neg = nmin, pos = nmin) else NULL
  fit <- randomForest::randomForest(x = train_df[, fc, drop = FALSE], y = y,
                                    ntree = hp$ntree, mtry = hp$mtry,
                                    nodesize = hp$nodesize, importance = FALSE,
                                    strata = y, sampsize = ss)
  list(kind = "rf_binary", model = fit, feat_cols = fc,
       predict_risk = function(newdata, times = NULL)
         as.numeric(predict(fit, newdata[, fc, drop = FALSE], type = "prob")[, "pos"]))
}
# Multivariable logistic regression: the statistical comparator for the ML arm.
# Untuned (empty grid); same splits, MICE recipe and Platt calibration as every
# other binary cell.
fit_glm_binary <- function(train_df, hp, feat_cols, outcome_col = "actual",
                           seed = cfg$SEED, ...) {
  set.seed(seed)
  fc <- intersect(feat_cols, names(train_df))
  X  <- as.data.frame(lapply(fc, function(cn) suppressWarnings(as.numeric(train_df[[cn]]))))
  names(X) <- fc
  # drop constant columns (aliased coefficients)
  keep <- vapply(X, function(v) length(unique(v[is.finite(v)])) > 1L, logical(1))
  fc <- fc[keep]; X <- X[, fc, drop = FALSE]
  X$.y <- as.integer(train_df[[outcome_col]] == 1L)
  fit <- suppressWarnings(
    stats::glm(.y ~ ., data = X, family = stats::binomial()))
  list(kind = "glm_binary", model = fit, feat_cols = fc,
       predict_risk = function(newdata, times = NULL) {
         nd <- as.data.frame(lapply(fc, function(cn)
           suppressWarnings(as.numeric(newdata[[cn]]))))
         names(nd) <- fc
         as.numeric(suppressWarnings(
           stats::predict(fit, newdata = nd, type = "response")))
       })
}

fit_xgb_binary <- function(train_df, hp, feat_cols, outcome_col = "actual",
                           inner_folds = NULL, seed = cfg$SEED, ...) {
  set.seed(seed); fc <- intersect(feat_cols, names(train_df))
  X <- as.matrix(train_df[, fc, drop = FALSE]); y <- as.integer(train_df[[outcome_col]] == 1L)
  dtrain <- xgboost::xgb.DMatrix(X, label = y)
  # class imbalance via scale_pos_weight = #neg / #pos (preferred over resampling:
  # keeps the predicted probabilities calibrated for the decision-curve/calibration plots).
  npos <- sum(y == 1L, na.rm = TRUE); nneg <- sum(y == 0L, na.rm = TRUE)
  spw  <- if (npos > 0L) nneg / npos else 1
  params <- list(objective = "binary:logistic", eval_metric = "auc",
                 nthread = cfg$NTHREAD, eta = hp$eta, max_depth = hp$max_depth,
                 min_child_weight = hp$min_child_weight, subsample = hp$subsample,
                 colsample_bytree = hp$colsample_bytree, gamma = hp$gamma,
                 scale_pos_weight = spw)
  nr <- 200L
  if (!is.null(inner_folds) && length(inner_folds) >= 2L) {
    cv <- tryCatch(xgboost::xgb.cv(params, dtrain, nrounds = 2000L, folds = inner_folds,
                                   early_stopping_rounds = 50L, verbose = 0L, maximize = TRUE),
                   error = function(e) NULL)
    if (!is.null(cv) && !is.null(cv$best_iteration)) nr <- as.integer(cv$best_iteration)
  }
  fit <- xgboost::xgb.train(params, dtrain, nrounds = nr, verbose = 0L)
  list(kind = "xgb_binary", model = fit, feat_cols = fc, best_nrounds = nr,
       predict_risk = function(newdata, times = NULL)
         as.numeric(predict(fit, xgboost::xgb.DMatrix(as.matrix(newdata[, fc, drop = FALSE])))))
}
fit_xgb_ag <- function(train_df, hp, feat_cols, inner_folds = NULL, seed = cfg$SEED, ...) {
  set.seed(seed)
  fc <- union(intersect(feat_cols, names(train_df)), "tstart")
  X <- as.matrix(train_df[, fc, drop = FALSE])
  gap <- pmax(train_df$tstop - train_df$tstart, 1e-6)
  y <- ifelse(train_df$event == 1L, gap, -gap)
  dtrain <- xgboost::xgb.DMatrix(X, label = y)
  params <- list(objective = "survival:cox", eval_metric = "cox-nloglik",
                 nthread = cfg$NTHREAD, eta = hp$eta, max_depth = hp$max_depth,
                 min_child_weight = hp$min_child_weight, subsample = hp$subsample,
                 colsample_bytree = hp$colsample_bytree, gamma = hp$gamma)
  nr <- 200L
  if (!is.null(inner_folds) && length(inner_folds) >= 2L) {
    cv <- tryCatch(xgboost::xgb.cv(params, dtrain, nrounds = 2000L, folds = inner_folds,
                                   early_stopping_rounds = 50L, verbose = 0L, maximize = FALSE),
                   error = function(e) NULL)
    if (!is.null(cv) && !is.null(cv$best_iteration)) nr <- as.integer(cv$best_iteration)
  }
  fit <- xgboost::xgb.train(params, dtrain, nrounds = nr, verbose = 0L)
  list(kind = "xgb_ag", model = fit, feat_cols = fc, best_nrounds = nr,
       predict_risk = function(newdata, times = NULL)
         as.numeric(predict(fit, xgboost::xgb.DMatrix(as.matrix(newdata[, fc, drop = FALSE])))))
}

# ---- PWP (Prentice-Williams-Peterson) event-stratified recurrent-event model -
# Baseline hazard stratified by event number, robust cluster variance on
# participant. Gap time (primary): Surv(tstop - tstart, event); total time
# (sensitivity): Surv(tstart, tstop, event). Risk = linear predictor.
.fit_pwp <- function(scale = c("gap", "total")) {
  scale <- match.arg(scale)
  function(train_df, hp, feat_cols, seed = cfg$SEED, ...) {
    fc <- intersect(feat_cols, names(train_df))
    fc <- fc[vapply(fc, function(cn) {            # drop singular predictors
      v <- train_df[[cn]]; is.numeric(v) && sum(is.finite(v)) > 0 &&
        length(unique(v[is.finite(v)])) > 1
    }, logical(1))]
    kk <- paste0("pwp_", if (scale == "gap") "gt" else "tt")
    if (!length(fc))
      return(list(kind = paste0(kk, "_skip"), model = NULL, feat_cols = character(0),
                  predict_risk = function(newdata, times = NULL) rep(0, nrow(newdata))))
    d <- train_df
    lhs <- if (scale == "gap") {
      d$.gap <- pmax(d$tstop - d$tstart, 1e-6); "survival::Surv(.gap, event)"
    } else "survival::Surv(tstart, tstop, event)"
    form <- stats::as.formula(paste0(
      lhs, " ~ ", paste(fc, collapse = " + "),
      " + strata(from_event_num) + cluster(participant_id)"))
    fit <- tryCatch(
      survival::coxph(form, data = d, ties = "breslow", robust = TRUE),
      error = function(e) { vlog("PWP (", scale, ") coxph failed: ",
                                 conditionMessage(e), level = "warn"); NULL })
    if (is.null(fit))
      return(list(kind = paste0(kk, "_fail"), model = NULL, feat_cols = fc,
                  predict_risk = function(newdata, times = NULL) rep(NA_real_, nrow(newdata))))
    list(kind = kk, model = fit, feat_cols = fc, scale = scale,
         predict_risk = function(newdata, times = NULL) {
           # Manual linear predictor (= coxph type="lp" up to a constant): tolerates
           # unseen strata levels, drops NA coefficients, mean-fills NA covariates.
           cf   <- stats::coef(fit)
           keep <- intersect(names(cf)[is.finite(cf)], names(newdata))
           if (!length(keep)) return(rep(0, nrow(newdata)))
           mu <- fit$means[keep]
           X  <- data.matrix(newdata[, keep, drop = FALSE])
           if (anyNA(X)) { ix <- which(is.na(X), arr.ind = TRUE); X[ix] <- mu[ix[, 2]] }
           as.numeric(sweep(X, 2, mu, "-") %*% cf[keep])
         })
  }
}
# ---- Shared-frailty recurrent-event model (the GWAS null model) -------------
# Participant random intercept (log-normal frailty) on counting-process time with
# no event-number strata: the same specification as the SPARE recurrent-event
# GWAS null model, coxme(Surv(tstart, tstop, status) ~ covars + (1|subject)).
# The frailty variance is reported.
fit_frailty <- function(train_df, hp, feat_cols, seed = cfg$SEED, ...) {
  if (!requireNamespace("coxme", quietly = TRUE)) {
    vlog("frailty: coxme not installed - cell skipped", level = "warn")
    return(list(kind = "frailty_skip", model = NULL, feat_cols = character(0),
                predict_risk = function(newdata, times = NULL) rep(NA_real_, nrow(newdata))))
  }
  set.seed(seed)
  # Same singular-predictor filter as PWP; also removes structurally all-NA columns
  # (prior_gap_months), which coxme's na.omit would otherwise use to drop every row.
  fc <- intersect(feat_cols, names(train_df))
  fc <- fc[vapply(fc, function(cn) {
    v <- train_df[[cn]]; is.numeric(v) && sum(is.finite(v)) > 0 &&
      length(unique(v[is.finite(v)])) > 1
  }, logical(1))]
  if (!length(fc))
    return(list(kind = "frailty_skip", model = NULL, feat_cols = character(0),
                predict_risk = function(newdata, times = NULL) rep(0, nrow(newdata))))
  form <- stats::as.formula(paste0(
    "survival::Surv(tstart, tstop, event) ~ ", paste(fc, collapse = " + "),
    " + (1|participant_id)"))
  fit <- tryCatch(coxme::coxme(form, data = train_df, ties = "breslow"),
                  error = function(e) { vlog("frailty coxme failed: ",
                                             conditionMessage(e), level = "warn"); NULL })
  if (is.null(fit))
    return(list(kind = "frailty_fail", model = NULL, feat_cols = fc,
                predict_risk = function(newdata, times = NULL) rep(NA_real_, nrow(newdata))))
  cf <- coxme::fixef(fit)
  mu <- vapply(fc, function(cn) mean(suppressWarnings(as.numeric(train_df[[cn]])),
                                     na.rm = TRUE), numeric(1))
  vc <- tryCatch(unname(unlist(coxme::VarCorr(fit))[1]), error = function(e) NA_real_)
  vlog("frailty: ", length(cf), " fixed effects; frailty variance = ",
       if (is.finite(vc)) sprintf("%.4f", vc) else "NA", level = "ok")
  list(kind = "frailty", model = fit, feat_cols = fc, frailty_var = vc,
       predict_risk = function(newdata, times = NULL) {
         # Fixed-effect linear predictor only: the random intercept is undefined
         # for participants not seen in training.
         keep <- intersect(names(cf)[is.finite(cf)], names(newdata))
         if (!length(keep)) return(rep(0, nrow(newdata)))
         X <- data.matrix(newdata[, keep, drop = FALSE])
         if (anyNA(X)) { ix <- which(is.na(X), arr.ind = TRUE); X[ix] <- mu[keep][ix[, 2]] }
         as.numeric(sweep(X, 2, mu[keep], "-") %*% cf[keep])
       })
}

fit_pwp_gt <- .fit_pwp("gap")     # PRIMARY: gap-time, event-stratified
fit_pwp_tt <- .fit_pwp("total")   # sensitivity: total-time, event-stratified
# Semiparametric — no tuning grid; 1-row placeholder for run_cv.
pwp_grid <- data.frame(.dummy = 1L)
# Shared-frailty model: no tuning axis either.
frailty_grid <- data.frame(.dummy = 1L)
# Logistic regression has no tuning axis; the empty grid keeps it on the same
# run_cv code path as everything else.
glm_grid <- data.frame(.dummy = 1L)

## ---- CPIU (counting-process information unit) models -----------------------
## Person-time is cut into fixed-width units (one row per participant per slice,
## with that slice's event indicator and exposure), so left truncation and
## recurrent events need no special handling. The RF-SLAM method (Wongvibulsin
## et al.) on maintained packages (randomForest, xgboost).
make_cpiu <- function(df, feat_cols, width_years = cfg$CPIU_WIDTH_YEARS %||% 0.5) {
  df <- as.data.frame(df); df$.row_id <- seq_len(nrow(df))
  keep <- intersect(unique(c(feat_cols, "from_event_num")), names(df))
  a <- df$tstart; b <- df$tstop
  n_units <- pmax(1L, as.integer(ceiling((b - a) / width_years)))
  idx  <- rep(seq_len(nrow(df)), n_units)
  unit <- sequence(n_units)
  st   <- a[idx] + (unit - 1L) * width_years
  sp   <- pmin(st + width_years, b[idx])
  out <- data.frame(.row_id = df$.row_id[idx], .cpiu_start = st,
                    risk_time = pmax(sp - st, 1e-6),
                    event = as.integer(unit == n_units[idx] & df$event[idx] == 1L))
  cbind(out, df[idx, keep, drop = FALSE])
}
.cpiu_features <- function(feat_cols)
  unique(c(setdiff(feat_cols, "tstart"), ".cpiu_start", "risk_time"))

# Poisson hazard with log(exposure) as an offset -> the model learns a RATE.
fit_cpiu_xgb <- function(train_df, hp, feat_cols, seed = cfg$SEED, ...) {
  set.seed(seed)
  cp <- make_cpiu(train_df, feat_cols)
  fc <- intersect(.cpiu_features(feat_cols), names(cp))
  dtrain <- xgboost::xgb.DMatrix(as.matrix(cp[, fc, drop = FALSE]),
                                 label = as.numeric(cp$event))
  xgboost::setinfo(dtrain, "base_margin", log(cp$risk_time))
  params <- list(objective = "count:poisson", eval_metric = "poisson-nloglik",
                 nthread = cfg$NTHREAD %||% 4L, eta = hp$eta, max_depth = hp$max_depth,
                 min_child_weight = hp$min_child_weight, subsample = hp$subsample,
                 colsample_bytree = hp$colsample_bytree, gamma = hp$gamma)
  fit <- xgboost::xgb.train(params, dtrain,
                            nrounds = if (!is.null(hp$nrounds)) hp$nrounds else 300L,
                            verbose = 0L)
  list(kind = "cpiu_xgb", model = fit, feat_cols = fc,
       predict_risk = function(newdata, times = cfg$FOLLOW_UP_YRS) {
         # Score every row over a COMMON horizon from its own tstart. Integrating
         # over each row's observed length instead would let follow-up duration
         # drive the score rather than risk.
         nd <- as.data.frame(newdata); nd$tstop <- nd$tstart + times
         cpn <- make_cpiu(nd, feat_cols)
         dn <- xgboost::xgb.DMatrix(as.matrix(cpn[, fc, drop = FALSE]))
         xgboost::setinfo(dn, "base_margin", log(cpn$risk_time))
         agg <- tapply(as.numeric(predict(fit, dn)), cpn$.row_id, sum)
         out <- rep(NA_real_, nrow(newdata))
         out[as.integer(names(agg))] <- as.numeric(agg); out
       })
}

# Shared NA policy for the two forest arms (randomForest, rfsrc), which cannot
# take missing values: each column missing in training gets a training-median
# fill plus an _isNA indicator (prior_gap_months is structurally missing on the
# first interval). The fill is computed on training rows and reused at prediction.
.rf_na_design <- function(cp, fc, fill = NULL) {
  x <- as.data.frame(lapply(fc, function(cn) {
    v <- suppressWarnings(as.numeric(cp[[cn]])); v[!is.finite(v)] <- NA_real_; v }))
  names(x) <- fc
  if (is.null(fill))
    fill <- list(na_cols = fc[vapply(x, anyNA, logical(1))],
                 med = vapply(x, function(v) { m <- stats::median(v, na.rm = TRUE)
                                               if (is.finite(m)) m else 0 }, numeric(1)))
  # guard the empty case: paste0(character(0), "_isNA") returns "_isNA"
  ind <- if (length(fill$na_cols)) paste0(fill$na_cols, "_isNA") else character(0)
  for (cn in fill$na_cols) x[[paste0(cn, "_isNA")]] <- as.numeric(is.na(x[[cn]]))
  for (cn in fc) if (anyNA(x[[cn]])) x[[cn]][is.na(x[[cn]])] <- fill$med[[cn]]
  list(x = x[, c(fc, ind), drop = FALSE], fill = fill)
}

# randomForest has no offset mechanism, so exposure enters as a covariate.
# With fixed-width units it is near-constant apart from each interval's final
# partial slice, so this is a mild approximation of the xgboost version.
fit_cpiu_rf <- function(train_df, hp, feat_cols, seed = cfg$SEED, ...) {
  set.seed(seed)
  cp <- make_cpiu(train_df, feat_cols)
  fc <- intersect(.cpiu_features(feat_cols), names(cp))
  des <- .rf_na_design(cp, fc)
  y   <- factor(cp$event, levels = c(0L, 1L), labels = c("neg", "pos"))
  # Each tree is grown on a class-balanced subsample to bound the cost; this
  # inflates the absolute probability, so the CPIU score is used as a ranking only.
  ss <- min(hp$sampsize %||% 8000L, sum(y == "pos"), sum(y == "neg"))
  fit <- randomForest::randomForest(x = des$x, y = y,
                                    ntree = hp$ntree, mtry = hp$mtry,
                                    nodesize = hp$nodesize, importance = FALSE,
                                    strata = y, sampsize = c(neg = ss, pos = ss))
  fill <- des$fill
  list(kind = "cpiu_rf", model = fit, feat_cols = fc,
       predict_risk = function(newdata, times = cfg$FOLLOW_UP_YRS) {
         nd <- as.data.frame(newdata); nd$tstop <- nd$tstart + times
         cpn <- make_cpiu(nd, feat_cols)
         pr  <- as.numeric(predict(fit, newdata = .rf_na_design(cpn, fc, fill)$x,
                                   type = "prob")[, "pos"])
         agg <- tapply(log1p(-pmin(pr, 1 - 1e-9)), cpn$.row_id, sum)
         out <- rep(NA_real_, nrow(newdata))
         out[as.integer(names(agg))] <- 1 - exp(as.numeric(agg)); out
       })
}

cpiu_xgb_grid <- expand.grid(eta = c(0.05, 0.1), max_depth = c(3L, 5L),
                             min_child_weight = c(1L, 10L), subsample = 0.8,
                             colsample_bytree = 0.8, gamma = 0, nrounds = 300L,
                             stringsAsFactors = FALSE)
# Small grid: each fit is a forest over the large CPIU frame.
cpiu_rf_grid  <- expand.grid(ntree = 200L, mtry = c(3L, 5L), nodesize = 60L,
                             sampsize = 8000L, stringsAsFactors = FALSE)

## DeepHit/DeepSurv are reticulate objects that do not survive saveRDS, so the
## network is pickled to raw bytes and carried inside the cached object (as
## ml_12_export does for xgb.Booster via xgb.save.raw).
.py_to_raw <- function(obj) {
  f <- tempfile(fileext = ".pkl"); on.exit(unlink(f), add = TRUE)
  # Detach torchtuples' callbacks (unpicklable lambdas, unused in prediction)
  # for the dump and restore them afterwards.
  cb <- tryCatch(obj$callbacks, error = function(e) NULL)
  if (!is.null(cb)) {
    try(obj$callbacks <- reticulate::py_none(), silent = TRUE)
    on.exit(try(obj$callbacks <- cb, silent = TRUE), add = TRUE)
  }
  ok <- tryCatch({ reticulate::py_save_object(obj, f); TRUE },
                 error = function(e) { vlog("pickle failed: ", conditionMessage(e),
                                            level = "warn"); FALSE })
  if (!ok || !file.exists(f)) return(NULL)
  readBin(f, "raw", n = file.size(f))
}
## Direct pycox scoring of the unpickled network on the raw (unstandardised)
## design in the exact training column order, bypassing survivalmodels::predict.*,
## which fails after an RDS round-trip. Depends on reticulate only.
.dl_direct_predict <- function(py_raw, xnames, newdata, cache = NULL) {
  na_out <- rep(NA_real_, nrow(newdata))
  if (is.null(py_raw) || !length(py_raw) || !length(xnames)) return(na_out)
  if (!requireNamespace("reticulate", quietly = TRUE)) return(na_out)
  nd <- as.data.frame(newdata, stringsAsFactors = FALSE)
  for (cn in setdiff(xnames, names(nd))) nd[[cn]] <- NA_real_
  X <- suppressWarnings(as.matrix(nd[, xnames, drop = FALSE]))  # exact width + order
  storage.mode(X) <- "double"
  X[!is.finite(X)] <- 0                       # the network cannot accept NA
  m <- if (!is.null(cache) && !is.null(cache$m)) cache$m else {
    f <- tempfile(fileext = ".pkl"); on.exit(unlink(f), add = TRUE)
    writeBin(py_raw, f)
    mm <- tryCatch(reticulate::py_load_object(f), error = function(e) NULL)
    if (!is.null(cache) && !is.null(mm)) cache$m <- mm
    mm
  }
  if (is.null(m)) return(na_out)
  out <- tryCatch({
    np <- reticulate::import("numpy", convert = FALSE)
    raw_out <- reticulate::py_to_r(m$predict(np$array(X, dtype = "float32")))
    # DeepSurv returns one risk per row; DeepHit returns an n x J matrix of
    # interval logits, reduced as in the numpy scorer: softmax -> PMF ->
    # cumulative incidence -> sum over intervals (the final interval is always 1).
    if (is.matrix(raw_out) && ncol(raw_out) > 1L) {
      z   <- raw_out - apply(raw_out, 1, max)
      pmf <- exp(z) / rowSums(exp(z))
      rowSums(t(apply(pmf, 1, cumsum)))
    } else as.numeric(raw_out)
  }, error = function(e) NULL)
  if (is.null(out) || length(out) != nrow(nd)) na_out else out
}

.py_from_raw <- function(bytes) {
  if (is.null(bytes) || !length(bytes)) return(NULL)
  f <- tempfile(fileext = ".pkl"); on.exit(unlink(f), add = TRUE)
  writeBin(bytes, f)
  tryCatch(reticulate::py_load_object(f), error = function(e) NULL)
}

.fit_dl <- function(kind = c("deephit", "deepsurv")) {
  kind <- match.arg(kind)
  function(train_df, hp, feat_cols, val_idx = NULL, seed = cfg$SEED, ...) {
    if (!isTRUE(cfg$RUN_DL) || !requireNamespace("survivalmodels", quietly = TRUE))
      return(list(kind = paste0(kind, "_skipped"), model = NULL, feat_cols = feat_cols,
                  predict_risk = function(newdata, times = NULL) rep(NA_real_, nrow(newdata))))
    set.seed(seed)
    # Predictors = requested features (+ tstart as a gap-time covariate), with
    # zero-variance columns dropped — constant inputs segfault torch's batch-norm.
    fc <- union(intersect(feat_cols, names(train_df)), "tstart")
    train_df$.gap <- pmax(train_df$tstop - train_df$tstart, 1e-6)
    fc <- fc[vapply(fc, function(cc) {
      v <- suppressWarnings(as.numeric(train_df[[cc]])); length(unique(v[is.finite(v)])) > 1L },
      logical(1))]
    failed_stub <- list(kind = paste0(kind, "_failed"), model = NULL, feat_cols = fc,
                        predict_risk = function(newdata, times = NULL) rep(NA_real_, nrow(newdata)))
    if (!length(fc)) { vlog("DL fit (", kind, "): no usable predictors", level = "warn"); return(failed_stub) }
    # torch single-threaded to avoid a BLAS/OpenMP conflict under reticulate.
    try(reticulate::import("torch")$set_num_threads(1L), silent = TRUE)
    surv_fn <- if (kind == "deephit") survivalmodels::deephit else survivalmodels::deepsurv
    # Dot-RHS formula on a frame restricted to predictors + response (survivalmodels'
    # parser fails on a long explicit RHS).
    dat <- train_df[, c(fc, ".gap", "event"), drop = FALSE]
    # num_nodes is a list-column in the grid; unwrap to an integer vector.
    nn <- hp$num_nodes; if (is.list(nn)) nn <- nn[[1]]; nn <- as.integer(nn)
    args <- list(time_variable = ".gap", status_variable = "event", frac = 0.2,
                 num_nodes = nn, dropout = hp$dropout, batch_norm = hp$batch_norm,
                 learning_rate = hp$learning_rate, batch_size = hp$batch_size,
                 epochs = hp$epochs, early_stopping = TRUE, patience = 10L, verbose = FALSE,
                 data = dat,
                 form = stats::as.formula("survival::Surv(.gap, event) ~ ."))
    if (kind == "deephit") { args$alpha <- hp$alpha; args$sigma <- hp$sigma }
    # torchtuples writes early-stopping checkpoints to the working directory, so
    # the fit runs inside cfg$DL_CKPT_DIR.
    ckpt_dir <- cfg$DL_CKPT_DIR %||% file.path(cfg$OUT_DIR, "dl_checkpoints")
    if (!dir.exists(ckpt_dir)) dir.create(ckpt_dir, recursive = TRUE)
    old_wd <- getwd(); setwd(ckpt_dir)
    fit <- tryCatch(do.call(surv_fn, args),
                    error = function(e) { vlog("DL fit failed (", kind, "): ",
                                               conditionMessage(e), level = "warn"); NULL })
    setwd(old_wd)
    # move any checkpoint written to the original working directory
    stray <- Sys.glob(file.path(old_wd, "weight_checkpoint_*.pt"))
    if (length(stray)) suppressWarnings(file.rename(stray, file.path(ckpt_dir, basename(stray))))
    if (is.null(fit)) return(failed_stub)
    py_raw <- .py_to_raw(fit$model)
    if (is.null(py_raw))
      vlog("DL fit (", kind, "): model could not be pickled - it will NOT survive ",
           "the RDS cache and will score as NA", level = "warn")
    # Captured as a local so the reviver travels inside the serialised closure.
    py_from_raw <- .py_from_raw
    # The exact training columns and order, so fit$x can be discarded on export.
    xnames <- if (!is.null(fit$xnames)) as.character(fit$xnames) else fc
    dl_direct <- .dl_direct_predict
    dl_cache  <- new.env(parent = emptyenv())
    list(kind = kind, model = fit, feat_cols = fc, py_raw = py_raw, xnames = xnames,
         predict_risk = function(newdata, times = NULL) {
           # direct call on the raw design in training order
           dl_direct(py_raw, xnames, newdata, cache = dl_cache)
         })
  }
}
# --- subprocess scorer for cached DL fits ------------------------------------
# Python runs out of process: torch in the same process as data.table's OpenMP
# runtime crashes R. python/dl_weights.py extracts the network's tensors to an
# .npz once and scores with numpy alone.
.DL_PY <- local({
  c0 <- c(Sys.getenv("RETICULATE_PYTHON"),
          path.expand("~/.virtualenvs/r-reticulate/bin/python"), Sys.which("python3"))
  c0 <- c0[nzchar(c0) & file.exists(c0)]
  if (length(c0)) c0[1] else NA_character_
})

.dl_subprocess_score <- function(py_raw, xnames, newdata, cache = NULL) {
  na_out <- rep(NA_real_, nrow(newdata))
  if (is.na(.DL_PY) || !file.exists("python/dl_weights.py")) return(na_out)
  npz <- if (!is.null(cache) && !is.null(cache$npz) && file.exists(cache$npz)) cache$npz else {
    pk <- tempfile(fileext = ".pkl"); on.exit(unlink(pk), add = TRUE)
    writeBin(py_raw, pk)
    f <- tempfile(fileext = ".npz")
    ok <- tryCatch({ system2(.DL_PY, c(shQuote("python/dl_weights.py"), "extract",
                                       shQuote(pk), shQuote(f)),
                             stdout = TRUE, stderr = FALSE); file.exists(f) },
                   error = function(e) FALSE)
    if (!isTRUE(ok)) return(na_out)
    if (!is.null(cache)) cache$npz <- f
    f
  }
  nd <- as.data.frame(newdata, stringsAsFactors = FALSE)
  for (cn in setdiff(xnames, names(nd))) nd[[cn]] <- NA_real_
  X <- suppressWarnings(as.matrix(nd[, xnames, drop = FALSE]))
  storage.mode(X) <- "double"; X[!is.finite(X)] <- 0
  fi <- tempfile(fileext = ".csv"); fo <- tempfile(fileext = ".csv")
  on.exit(unlink(c(fi, fo)), add = TRUE)
  utils::write.csv(as.data.frame(X), fi, row.names = FALSE)
  tryCatch({
    system2(.DL_PY, c(shQuote("python/dl_weights.py"), "score", shQuote(npz),
                      shQuote(fi), shQuote(fo)), stdout = TRUE, stderr = FALSE)
    if (!file.exists(fo)) return(na_out)
    v <- as.numeric(utils::read.csv(fo)$score)
    if (length(v) != nrow(nd)) na_out else v
  }, error = function(e) na_out)
}

# Rebuilds predict_risk of a cached DeepHit/DeepSurv fit so it scores from the
# pickled network (py_raw) through the subprocess scorer, and drops the reticulate
# handle, which is invalid after readRDS.
repair_dl_fit <- function(fit) {
  if (is.null(fit) || !is.list(fit)) return(fit)
  if (!identical(fit$kind, "deephit") && !identical(fit$kind, "deepsurv")) return(fit)
  if (is.null(fit$py_raw) || !length(fit$py_raw)) return(fit)   # nothing to score from
  xn <- as.character(fit$xnames %||% fit$feat_cols)
  scorer <- .dl_subprocess_score        # out of process (see above)
  py_raw <- fit$py_raw
  dl_cache <- new.env(parent = emptyenv())
  fit$xnames <- xn
  fit$model  <- NULL     # drop the dead pointer so nothing can reach it
  fit$predict_risk <- function(newdata, times = NULL)
    scorer(py_raw, xn, newdata, cache = dl_cache)
  vlog("repaired cached DL fit (", fit$kind, "): scoring re-routed through py_raw",
       level = "ok")
  fit
}

fit_deephit  <- .fit_dl("deephit")
fit_deepsurv <- .fit_dl("deepsurv")

## ---- hyperparameter grids -------------------------------------------------
# RSF grid kept small for fit cost: ntree fixed at 250, search over mtry, with
# per-tree subsampling (see fit_rsf).
rsf_grid <- expand.grid(ntree = 250L, mtry = c(3L, 7L), nodesize = 30L,
                        sampsize = 8000L, stringsAsFactors = FALSE)
rf_bin_grid <- expand.grid(ntree = c(500L, 1000L), mtry = c(3L, 5L, 7L),
                           nodesize = c(5L, 10L, 20L), stringsAsFactors = FALSE)
# Early stopping chooses `nrounds`, so the grid spans regularisation/structure only.
xgb_grid <- expand.grid(eta = c(0.03, 0.1), max_depth = c(3L, 5L, 7L),
                        min_child_weight = c(1L, 5L), subsample = 0.8,
                        colsample_bytree = 0.8, gamma = c(0, 1),
                        stringsAsFactors = FALSE)                       # 24 combos
deephit_grid <- expand.grid(num_nodes = I(list(c(32L, 32L), c(64L, 64L))),
                            dropout = c(0.1, 0.3), batch_norm = TRUE,
                            alpha = c(0.2, 0.5), sigma = 0.1,
                            learning_rate = 1e-3, batch_size = 256L,
                            epochs = 100L, stringsAsFactors = FALSE)    # 8 combos
deepsurv_grid <- expand.grid(num_nodes = I(list(c(32L, 32L), c(64L, 64L))),
                             dropout = c(0.1, 0.3), batch_norm = TRUE,
                             learning_rate = 1e-3, batch_size = 256L,
                             epochs = 100L, stringsAsFactors = FALSE)   # 4 combos
if (isTRUE(cfg$SMOKE_TEST)) {
  rsf_grid <- rsf_grid[1:2, , drop = FALSE]; rf_bin_grid <- rf_bin_grid[1:2, , drop = FALSE]
  xgb_grid <- xgb_grid[1:4, , drop = FALSE]
  deephit_grid <- deephit_grid[1:2, , drop = FALSE]; deepsurv_grid <- deepsurv_grid[1:2, , drop = FALSE]
}

## ---- the CV + grid-search engine -----------------------------------------
run_cv <- function(data, splits, fitter, hp_grid, recipe, feat_cols, metric_fn,
                   outcome_type = c("binary", "ag"),
                   outcome_col = if (outcome_type == "binary") "actual" else "event",
                   inner_k = cfg$INNER_K) {
  outcome_type <- match.arg(outcome_type)
  res <- vector("list", nrow(hp_grid))
  # Fit the recipe (MICE imputation) once per fold and reuse the imputed
  # train/val frames across every hyperparameter configuration.
  fold_prep <- lapply(seq_along(splits$folds), function(k) {
    f <- splits$folds[[k]]
    train_df <- data[f$train_rows, , drop = FALSE]
    val_df   <- data[f$val_rows, , drop = FALSE]
    state    <- recipe$fit(train_df)
    train_pp <- recipe$transform(state, train_df, in_training = TRUE)
    val_pp   <- recipe$transform(state, val_df,   in_training = FALSE)
    list(train_pp = train_pp, val_pp = val_pp,
         inner = build_inner_folds(train_pp, seq_len(nrow(train_pp)), k = inner_k))
  })
  # Log each distinct fold error once and tally repeats at the end.
  .errs <- new.env(parent = emptyenv())
  .log_err <- function(what, k, msg) {
    n <- (.errs[[msg]] %||% 0L) + 1L; .errs[[msg]] <- n
    if (n == 1L) vlog("  fold ", k, " ", what, " error: ", msg, level = "warn")
  }
  cli::cli_progress_bar(total = nrow(hp_grid), name = "grid")
  for (i in seq_len(nrow(hp_grid))) {
    hp <- as.list(hp_grid[i, , drop = FALSE]); fm <- numeric(length(splits$folds))
    for (k in seq_along(splits$folds)) {
      fp <- fold_prep[[k]]; inner <- fp$inner
      fit <- tryCatch(fitter(fp$train_pp, hp = hp, feat_cols = feat_cols,
                             inner_folds = if ("inner_folds" %in% names(formals(fitter))) inner else NULL,
                             val_idx = if ("val_idx" %in% names(formals(fitter))) inner[[1]] else NULL),
                      error = function(e) { .log_err("fit", k, conditionMessage(e)); NULL })
      if (is.null(fit) || is.null(fit$predict_risk)) { fm[k] <- NA_real_; next }
      # log prediction errors rather than returning silent NAs
      pred <- tryCatch(fit$predict_risk(fp$val_pp),
                       error = function(e) { .log_err("predict", k, conditionMessage(e))
                                             rep(NA_real_, nrow(fp$val_pp)) })
      fm[k] <- metric_fn(fp$val_pp, pred)
      rm(fit)
    }
    res[[i]] <- list(hp = hp, mean_metric = mean(fm, na.rm = TRUE),
                     sd_metric = stats::sd(fm, na.rm = TRUE))
    cli::cli_progress_update()
  }
  cli::cli_progress_done()
  n_dead <- sum(!is.finite(vapply(res, function(r) r$mean_metric, numeric(1))))
  if (n_dead)
    vlog("  ", n_dead, "/", nrow(hp_grid), " config(s) scored NA on every fold",
         level = "warn")
  for (m in ls(.errs)) if (.errs[[m]] > 1L)
    vlog("  (that error recurred ", .errs[[m]], "x across the grid)", level = "warn")
  rm(fold_prep); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  cv_metrics_df <- purrr::map_dfr(res, ~ tibble::as_tibble(c(.x$hp,
                     mean_metric = .x$mean_metric, sd_metric = .x$sd_metric)))
  best_i  <- which.max(cv_metrics_df$mean_metric)
  # stop if every configuration scored NA (which.max() would return integer(0))
  if (!length(best_i))
    stop("every hyperparameter config returned NA on every fold — ",
         "see the per-fold 'fit err' / 'predict err' lines above for the cause",
         call. = FALSE)
  best_hp <- as.list(cv_metrics_df[best_i, setdiff(names(cv_metrics_df),
                                                   c("mean_metric", "sd_metric"))])
  vlog("  grid done (", nrow(hp_grid), " configs x ", length(splits$folds),
       " folds): best mean metric = ",
       sprintf("%.4f", cv_metrics_df$mean_metric[best_i]),
       " (sd ", sprintf("%.4f", cv_metrics_df$sd_metric[best_i]),
       "); refitting on full training set ...")
  full_train <- data[splits$train_idx, , drop = FALSE]
  state_full <- recipe$fit(full_train)
  full_pp    <- recipe$transform(state_full, full_train, in_training = TRUE)
  inner_full <- build_inner_folds(full_pp, seq_len(nrow(full_pp)), k = cfg$INNER_K)
  final_fit  <- fitter(full_pp, hp = best_hp, feat_cols = feat_cols,
                       inner_folds = if ("inner_folds" %in% names(formals(fitter))) inner_full else NULL,
                       val_idx = if ("val_idx" %in% names(formals(fitter))) inner_full[[1]] else NULL)
  # Platt scaling for BINARY models: fit a 1-D logistic recalibration on the
  # held-out CALIBRATION set (probabilities only; survival risk scores skipped).
  platt <- NULL
  if (outcome_type == "binary" && isTRUE(cfg$PLATT_CALIBRATE) && length(splits$cal_idx)) {
    cal_pp <- recipe$transform(state_full, data[splits$cal_idx, , drop = FALSE], in_training = FALSE)
    pcal   <- tryCatch(final_fit$predict_risk(cal_pp), error = function(e) NULL)
    if (!is.null(pcal)) {
      platt <- fit_platt(pcal, cal_pp$actual, cal_pp$ipcw)
      vlog("  Platt scaling fit on ", nrow(cal_pp), " calibration rows: ",
           if (is.null(platt)) "FAILED (uncalibrated)" else
             sprintf("a=%.3f b=%.3f", platt$a, platt$b), level = "ok")
    }
  }
  list(cv_metrics_df = cv_metrics_df, best_hp = best_hp,
       final_fit = final_fit, recipe_state = state_full, feat_cols = feat_cols, platt = platt)
}

## ---- data preparation per (target, feature group) ------------------------
# ---- PRS test cohorts: TWO held-out evaluations -----------------------------
# Canonical PRS columns hold the UKB/MA-discovered score (ml_06) on every row
# (Test 1: MA PRS). The `_aou` columns (AoU-discovered score) are carried in the
# prepared frame, never as features; ml_10 runs a second test (Test 2: AoU PRS)
# by swapping them onto the same held-out participants via swap_to_aou().
.PRS_CANON <- c("PRS_cont", "Optimal_cutpoint_ge", "Optimal_cutpoint_le",
                "Top_decile", "Bottom_decile", "Top_quartile", "Bottom_quartile")
.PRS_AOU   <- paste0(.PRS_CANON, "_aou")
# Build the AoU-PRS view of a (test) frame: overwrite each canonical PRS column
# with its `_aou` counterpart, in place, on every row passed in. Used ONLY for
# the secondary (portability) test in ml_10 — never on training rows.
swap_to_aou <- function(df) {
  for (cn in intersect(.PRS_CANON, names(df))) {
    acn <- paste0(cn, "_aou")
    if (acn %in% names(df)) df[[cn]] <- df[[acn]]
  }
  df
}

prep_binary_data <- function(clean_df, k, feat_cols) {
  ycol <- paste0("actual_k", k)
  fc <- intersect(feat_cols, names(clean_df))
  clean_df |>
    dplyr::filter(!is.na(.data[[ycol]])) |>
    dplyr::transmute(participant_id, actual = as.integer(.data[[ycol]]),
                     dplyr::across(dplyr::all_of(fc)),
                     dplyr::across(dplyr::any_of(.PRS_AOU)))   # carriers for the swap
}
# Time-zero rule (ml_04b) applied per interval: each interval starts at
# index_date + tstart years.
prep_ag_data <- function(clean_df, ag_df, feat_cols) {
  out <- .prep_ag_data_raw(clean_df, ag_df, feat_cols)
  idx <- .index_dates_cached()
  t0  <- as.Date(idx$index_date[match(as.character(out$participant_id), idx$participant_id)]) +
         round(as.numeric(out$tstart) * 365.25)
  apply_predictor_timing(out, t0)
}
.prep_ag_data_raw <- function(clean_df, ag_df, feat_cols) {
  fc    <- intersect(feat_cols, names(clean_df))
  # Same time-varying treatment as the binary frame, so the two arms cannot
  # disagree about when a comorbidity was present.
  tvcov <- intersect(fc, c(eau_cond_cols, uti_col))
  # last_stone_* comes from ag_df: the intervention at the stone that OPENS each
  # interval (ml_04), not the index stone held in clean_df
  lscov <- intersect(fc, last_stone_cols)
  if (length(miss <- setdiff(lscov, names(ag_df))))
    stop("04_ag_intervals.csv has no ", paste(miss, collapse = ", "),
         " -- it predates the intervention covariate; rebuild it (fresh cfg$CACHE_DIR)")
  out <- ag_df |>
    dplyr::mutate(participant_id = as.character(participant_id)) |>
    dplyr::inner_join(
      clean_df |>
        dplyr::mutate(participant_id = as.character(participant_id)) |>
        dplyr::select(participant_id, dplyr::all_of(setdiff(fc, c(tvcov, lscov))),
                      dplyr::any_of(.PRS_AOU)),
      by = "participant_id")
  # prior_gap_months and age belong to the stone that opens the interval, so both
  # are derived from the intervals in the grid's units: gap = days / 30.44 from the
  # previous stone (NA at the index stone); age = age at first stone + tstart.
  # Row order is restored afterwards so the participant split is unchanged.
  out$.row <- seq_len(nrow(out))
  out <- out |>
    dplyr::arrange(participant_id, from_event_num) |>
    dplyr::group_by(participant_id) |>
    dplyr::mutate(.gap = ifelse(dplyr::lag(as.integer(from_event_num)) == as.integer(from_event_num) - 1L,
                                (tstart - dplyr::lag(tstart)) * 365.25 / 30.44, NA_real_)) |>
    dplyr::ungroup() |>
    dplyr::arrange(.row)
  if ("prior_gap_months" %in% fc) out$prior_gap_months <- out$.gap
  if ("age_at_first_stone" %in% names(out))
    out$age_at_first_stone <- out$age_at_first_stone + as.numeric(out$tstart)
  out <- dplyr::select(out, -.row, -.gap)
  if (!length(tvcov)) return(out)

  tv <- .pmhx_tv_cached()
  if (is.null(tv) || !all(c("participant_id", "from_event") %in% names(tv))) {
    vlog("prep_ag_data: no time-varying pmhx frame -- falling back to BASELINE ",
         "comorbidity flags, which will disagree with the binary arm", level = "warn")
    return(dplyr::left_join(
      out, clean_df |> dplyr::mutate(participant_id = as.character(participant_id)) |>
             dplyr::select(participant_id, dplyr::any_of(tvcov)),
      by = "participant_id"))
  }
  # Comorbidity is ascertained as of stones 1-4 only; intervals starting from a
  # later stone carry the event-4 state forward.
  n_beyond <- sum(as.integer(out$from_event_num) > 4L, na.rm = TRUE)
  if (n_beyond)
    vlog("prep_ag_data: ", n_beyond, " interval(s) start beyond the 4th stone; ",
         "event-4 comorbidity carried forward for those", level = "warn")
  out |>
    dplyr::mutate(.k = pmin(pmax(as.integer(from_event_num), 1L), 4L)) |>
    dplyr::left_join(
      tv |> dplyr::select(participant_id, from_event, dplyr::any_of(tvcov)) |>
            dplyr::rename(.k = from_event),
      by = c("participant_id", ".k")) |>
    dplyr::select(-.k)
}

# Per-event grid outcomes (cfg$CACHE_DIR/04_outcomes_grid.csv), read once + memoised so
# both run_model_factorial and ml_10::load_cell can rebuild grid cells without
# threading the table through every call.
.grid_cache <- new.env(parent = emptyenv())
.grid_outcomes <- function() {
  if (is.null(.grid_cache$g)) {
    p <- file.path(cfg$CACHE_DIR, "04_outcomes_grid.csv")
    .grid_cache$g <- if (file.exists(p)) data.table::fread(p, data.table = FALSE) else NULL
  }
  .grid_cache$g
}

# Per-event grid: per-participant frame for starting event `from_event` and target k.
# sp-specific covariates (eau_high, prior_gap_months, age-at-start) come from the
# grid; all other (baseline) features come from clean_df. age_at_first_stone is
# advanced to age-at-start via years_since_index.
# Time-varying comorbidity, loaded once per session.
.pmhx_tv_env <- new.env(parent = emptyenv())
.pmhx_tv_cached <- function() {
  if (!is.null(.pmhx_tv_env$tv)) return(.pmhx_tv_env$tv)
  f <- file.path(cfg$CACHE_DIR, "05_pmhx_timevarying.csv")
  tv <- if (file.exists(f)) tibble::as_tibble(data.table::fread(f))
        else tryCatch(build_pmhx_tv(), error = function(e) NULL)
  if (!is.null(tv))
    tv <- dplyr::mutate(tv, participant_id = as.character(participant_id),
                        from_event = as.integer(from_event))
  .pmhx_tv_env$tv <- tv
  tv
}

prep_binary_grid <- function(clean_df, grid_df, from_event, k, feat_cols) {
  stopifnot(!is.null(grid_df))
  ycol <- paste0("actual_k", k)
  gd <- if (identical(from_event, "Any")) grid_df else dplyr::filter(grid_df, from_event == !!from_event)  # "Any" pools all transitions
  g <- gd |>
    dplyr::filter(!is.na(.data[[ycol]])) |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     # Carried as a LABEL, not a feature: feat_cols is built from
                     # clean_df, so from_event can never enter the model. It exists
                     # so the pooled any-event cell can be broken back down by the
                     # transition each row came from.
                     from_event = .data$from_event,
                     actual = as.integer(.data[[ycol]]),
                     # IPCW weight for this k (ml_04b): a LABEL-side column like
                     # from_event, never a feature (feat_cols come from clean_df)
                     ipcw = if (paste0("ipcw_k", k) %in% names(gd)) as.numeric(.data[[paste0("ipcw_k", k)]]) else 1,
                     start_date = if ("start_date" %in% names(gd)) as.Date(.data$start_date) else as.Date(NA),
                     eau_high = as.integer(eau_high),
                     prior_gap_months = as.numeric(prior_gap_months),
                     dplyr::across(dplyr::any_of(last_stone_cols), as.integer),
                     years_since_index = as.numeric(years_since_index))
  fc    <- intersect(feat_cols, names(clean_df))
  # supplied by the grid (from_event-specific): last_stone_* is the intervention
  # at THIS starting stone, not the index stone held in clean_df
  spcov <- c("eau_high", "prior_gap_months", last_stone_cols)
  if (length(miss <- setdiff(intersect(fc, last_stone_cols), names(g))))
    stop("04_outcomes_grid.csv has no ", paste(miss, collapse = ", "),
         " -- it predates the intervention covariate; rebuild it (fresh cfg$CACHE_DIR)")
  # Comorbidity flags are time-varying: pmhx_cleaned_k is the state as of the
  # k-th stone, so they are joined on (participant_id, from_event).
  tvcov <- intersect(fc, c(eau_cond_cols, uti_col))
  base  <- clean_df |>
    dplyr::mutate(participant_id = as.character(participant_id)) |>
    dplyr::select(participant_id,
                  dplyr::any_of(setdiff(union(fc, "age_at_first_stone"),
                                        c(spcov, tvcov))),
                  dplyr::any_of(.PRS_AOU))
  out <- dplyr::inner_join(g, base, by = "participant_id")
  if (length(tvcov)) {
    tv <- .pmhx_tv_cached()
    if (!is.null(tv) && all(c("participant_id", "from_event") %in% names(tv))) {
      out <- dplyr::left_join(
        out, dplyr::select(tv, participant_id, from_event, dplyr::any_of(tvcov)),
        by = c("participant_id", "from_event"))
    } else {
      vlog("prep_binary_grid: no time-varying pmhx frame -- falling back to ",
           "BASELINE comorbidity flags (they will not track eau_high)", level = "warn")
      out <- dplyr::left_join(
        out, clean_df |> dplyr::mutate(participant_id = as.character(participant_id)) |>
               dplyr::select(participant_id, dplyr::any_of(tvcov)),
        by = "participant_id")
    }
  }
  if ("age_at_first_stone" %in% names(out))
    out$age_at_first_stone <- out$age_at_first_stone + out$years_since_index  # age at start
  out$years_since_index <- NULL
  # bloods/anthropometrics count only if measured on or before THIS start (ml_04b)
  if (all(is.na(out$start_date)) && !identical(cfg$PREDICTOR_TIMING %||% "pre_t0", "all"))
    stop("04_outcomes_grid.csv has no start_date -- it predates the time-zero rule; ",
         "rebuild it (fresh cfg$CACHE_DIR) before running the factorial")
  out <- apply_predictor_timing(out, out$start_date)
  out$start_date <- NULL
  out
}

## ---- the factorial driver -------------------------------------------------
# Builds + caches each cell; returns a lightweight registry (no fits/data).
.prep_env <- new.env(parent = emptyenv())
.get_prepared <- function(kind, clean_df, ag_df, feat_cols, key, outcome_col) {
  if (!is.null(.prep_env[[key]])) return(.prep_env[[key]])
  if (kind == "binary") {
    # binary keys encode the starting event + target: "<group>_from_event<n>_k<k>".
    m  <- regmatches(key, regexec("_from_event(Any|[0-9]+)_k([0-9]+)$", key))[[1]]
    from_event <- if (identical(m[2], "Any")) "Any" else as.integer(m[2]); k <- as.integer(m[3])
    df <- prep_binary_grid(clean_df, .grid_outcomes(), from_event, k, feat_cols)
  } else {
    df <- prep_ag_data(clean_df, ag_df, feat_cols)
  }
  outcome_kind <- if (kind == "binary") "binary" else "ag"
  splits <- make_patient_blocked_split(df, outcome_col = outcome_col, outcome_kind = outcome_kind)
  verify_no_pid_overlap(splits)
  # No swap here: MA PRS stays on every row (train + test) for the primary test.
  # The `_aou` carriers remain in `df` so ml_10 can build the AoU portability
  # test. feat_cols never include the carriers, so they pass through unused.
  recipe <- if (kind == "binary") make_binary_recipe(intersect(feat_cols, names(df)), oversample = TRUE)
            else make_survival_recipe(intersect(feat_cols, names(df)))
  out <- list(df = df, splits = splits, recipe = recipe, fc = intersect(feat_cols, names(df)))
  .prep_env[[key]] <- out; out
}

# Log a failed cell and append it to cfg$CACHE_DIR/09_failed_cells.csv.
.record_cell_failure <- function(tag, e) {
  msg <- conditionMessage(e)
  vlog("FAILED ", tag, ": ", msg, level = "warn")
  f <- file.path(cfg$CACHE_DIR, "09_failed_cells.csv")
  row <- data.frame(time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    tag = tag, error = gsub("[\r\n,]+", " ", msg),
                    stringsAsFactors = FALSE)
  utils::write.table(row, f, sep = ",", row.names = FALSE,
                     col.names = !file.exists(f), append = file.exists(f))
  invisible(NULL)
}

run_model_factorial <- function(clean_df, ag_df, groups) {
  registry <- list()
  add_cell <- function(tag, model, label, outcome, kind, fitter, grid,
                       metric_fn, feat_cols, prep_key, outcome_col) {
    prep <- .get_prepared(kind, clean_df, ag_df, feat_cols, prep_key, outcome_col)
    vlog("CELL ", tag, "  (", kind, ", grid ", nrow(grid), ", ", nrow(prep$df),
         " rows, ", dplyr::n_distinct(prep$df$participant_id), " pts)", level = "step")
    res <- run_or_load(tag, function() tryCatch(
      run_cv(prep$df, prep$splits, fitter, grid, prep$recipe, feat_cols = prep$fc,
             metric_fn = metric_fn, outcome_type = if (kind == "binary") "binary" else "ag",
             outcome_col = outcome_col),
      error = function(e) { .record_cell_failure(tag, e); NULL }))
    if (is.null(res)) return(invisible())
    data.table::fwrite(res$cv_metrics_df, file.path(cfg$CACHE_DIR,
                       paste0("09_cv_metrics_", tag, ".csv")))
    registry[[tag]] <<- list(model = model, label = label, outcome = outcome, kind = kind,
                             feat_cols = prep$fc, best_hp = res$best_hp,
                             best_cv_metric = suppressWarnings(max(res$cv_metrics_df$mean_metric, na.rm = TRUE)),
                             prep_key = prep_key, outcome_col = outcome_col,
                             cache_path = file.path(cfg$ML_CACHE_DIR, paste0("cvres_", tag, ".rds")))
    vlog("done ", tag, "  best CV = ",
         sprintf("%.4f", registry[[tag]]$best_cv_metric), level = "ok")
    rm(res); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }

  ## (A) xgboost feature-group ablation on the primary binary target.
  kprim <- cfg$PRIMARY_BIN_K
  for (from_event in cfg$STARTING_POINTS) for (grp in names(groups)) {
    add_cell(tag = sprintf("xgb_%s_from_event%d_rec_def%d", grp, from_event, kprim), model = "xgb", label = grp,
             outcome = sprintf("from_event%d_rec_def%d", from_event, kprim), kind = "binary",
             fitter = fit_xgb_binary, grid = xgb_grid, metric_fn = function(d, p) auc_binary(d$actual, p),
             feat_cols = groups[[grp]], prep_key = sprintf("%s_from_event%d_k%d", grp, from_event, kprim),
             outcome_col = "actual")
  }

  ## (B) All models on the comprehensive feature sets.
  # all_portable(_prs) = the externally validatable sets (see .NO_AOU_EQUIVALENT in
  # ml_08); all_no_prs/all_with_prs are aliases and are not fitted separately.
  comp <- intersect(c("all_portable", "all_portable_prs"), names(groups))
  for (featset in comp) {
    fc <- groups[[featset]]
    for (from_event in cfg$STARTING_POINTS) for (k in c(1L, 2L, 3L)) for (m in c("rf", "xgb", "glm")) {
      add_cell(tag = sprintf("%s_%s_from_event%d_rec_def%d", m, featset, from_event, k), model = m, label = featset,
               outcome = sprintf("from_event%d_rec_def%d", from_event, k), kind = "binary",
               fitter = switch(m, rf = fit_rf_binary, glm = fit_glm_binary, fit_xgb_binary),
               grid   = switch(m, rf = rf_bin_grid,  glm = glm_grid,       xgb_grid),
               metric_fn = function(d, p) auc_binary(d$actual, p),
               feat_cols = fc, prep_key = sprintf("%s_from_event%d_k%d", featset, from_event, k),
               outcome_col = "actual")
    }
    # PWP (event-stratified) = the classical semiparametric recurrent-event
    # model; gap-time is primary, total-time a sensitivity. RSF / XGB-cox /
    # DeepSurv are the ML comparators.
    surv <- list(pwp_gt   = list(fit_pwp_gt,   pwp_grid),
                 pwp_tt   = list(fit_pwp_tt,   pwp_grid),
                 frailty  = list(fit_frailty,  frailty_grid),
                 rsf      = list(fit_rsf,      rsf_grid),
                 xgb_ag   = list(fit_xgb_ag,   xgb_grid),
                 cpiu_xgb = list(fit_cpiu_xgb, cpiu_xgb_grid),
                 cpiu_rf  = list(fit_cpiu_rf,  cpiu_rf_grid))
    if (isTRUE(cfg$RUN_DL)) {
      surv$deephit  <- list(fit_deephit,  deephit_grid)
      surv$deepsurv <- list(fit_deepsurv, deepsurv_grid)
    }
    for (mn in names(surv))
      add_cell(tag = sprintf("%s_%s_ag", mn, featset), model = mn, label = featset,
               outcome = "ag", kind = "ag", fitter = surv[[mn]][[1]], grid = surv[[mn]][[2]],
               metric_fn = function(d, p) cindex_survival(d, p),
               feat_cols = fc, prep_key = sprintf("%s_ag", featset), outcome_col = "event")
  }

  ## (B1a) EAU component count alone, in PWP + frailty only (per-component hazard
  ## ratio; a single ordinal predictor gives the ML learners nothing to learn).
  if ("eau_components" %in% names(groups) && length(groups[["eau_components"]])) {
    fce <- groups[["eau_components"]]
    ec <- list(pwp_gt = list(fit_pwp_gt, pwp_grid), pwp_tt = list(fit_pwp_tt, pwp_grid))
    if (requireNamespace("coxme", quietly = TRUE))
      ec$frailty <- list(fit_frailty, frailty_grid)
    for (mn in names(ec))
      add_cell(tag = sprintf("%s_eau_components_ag", mn), model = mn, label = "eau_components",
               outcome = "ag", kind = "ag", fitter = ec[[mn]][[1]], grid = ec[[mn]][[2]],
               metric_fn = function(d, p) cindex_survival(d, p),
               feat_cols = fce, prep_key = "eau_components_ag", outcome_col = "event")
  }

  ## (B1b) Parsimonious logistic regression on the `clinical` block, whose odds
  ## ratios are interpretable (the comprehensive set is collinear).
  if ("clinical" %in% names(groups)) {
    fcc <- groups[["clinical"]]
    for (from_event in cfg$STARTING_POINTS) for (k in c(1L, 2L, 3L))
      add_cell(tag = sprintf("glm_clinical_from_event%d_rec_def%d", from_event, k),
               model = "glm", label = "clinical",
               outcome = sprintf("from_event%d_rec_def%d", from_event, k), kind = "binary",
               fitter = fit_glm_binary, grid = glm_grid,
               metric_fn = function(d, p) auc_binary(d$actual, p),
               feat_cols = fcc, prep_key = sprintf("clinical_from_event%d_k%d", from_event, k),
               outcome_col = "actual")
  }

  ## (B2) ANY-EVENT pooled binary target: one row per (participant x transition
  ##      reached), outcome = >=1 subsequent event @5y (actual_k1). Mirrors the
  ##      description-paper Figure 2 any-event analysis; patient-blocked CV groups
  ##      on participant_id so the repeated-transition clustering is handled.
  if (isTRUE(cfg$RUN_ANY_EVENT)) for (featset in comp) {
    fc <- groups[[featset]]
    # Trained at k = 1 only; ml_16 (any_event_transported()) applies it to the
    # >=2 / >=3 targets.
    for (k in 1L) for (m in c("rf", "xgb", "glm"))
      add_cell(tag = sprintf("%s_%s_from_eventAny_rec_def%d", m, featset, k), model = m, label = featset,
               outcome = sprintf("from_eventAny_rec_def%d", k), kind = "binary",
               fitter = switch(m, rf = fit_rf_binary, glm = fit_glm_binary, fit_xgb_binary),
               grid   = switch(m, rf = rf_bin_grid,  glm = glm_grid,       xgb_grid),
               metric_fn = function(d, p) auc_binary(d$actual, p),
               feat_cols = fc, prep_key = sprintf("%s_from_eventAny_k%d", featset, k),
               outcome_col = "actual")
  }

  ## (C) DIMENSIONALITY-REDUCTION feature groups (UMAP + decorrelated), if the
  ##     columns were attached upstream by ml_dr.R. xgboost binary on the primary
  ##     target for each; plus recurrent-event (rsf + xgb_cox) on the genetics/global UMAP.
  if (isTRUE(cfg$DR_ENABLE)) {
    dr_bin_groups <- intersect(c("umap_global", "umap_serum",
                                 "umap_genetics", "decorrelated_all"), names(groups))
    for (from_event in cfg$STARTING_POINTS) for (grp in dr_bin_groups)
      add_cell(tag = sprintf("xgb_%s_from_event%d_rec_def%d", grp, from_event, kprim), model = "xgb", label = grp,
               outcome = sprintf("from_event%d_rec_def%d", from_event, kprim), kind = "binary",
               fitter = fit_xgb_binary, grid = xgb_grid,
               metric_fn = function(d, p) auc_binary(d$actual, p),
               feat_cols = groups[[grp]], prep_key = sprintf("%s_from_event%d_k%d", grp, from_event, kprim),
               outcome_col = "actual")
    for (grp in intersect(c("umap_global", "umap_genetics"), names(groups)))
      for (mn in c("rsf", "xgb_ag"))
        add_cell(tag = sprintf("%s_%s_ag", mn, grp), model = mn, label = grp,
                 outcome = "ag", kind = "ag",
                 fitter = if (mn == "rsf") fit_rsf else fit_xgb_ag,
                 grid = if (mn == "rsf") rsf_grid else xgb_grid,
                 metric_fn = function(d, p) cindex_survival(d, p),
                 feat_cols = groups[[grp]], prep_key = sprintf("%s_ag", grp),
                 outcome_col = "event")
  }

  ## (D) SUPERVISED SELECTION (LASSO / Boruta) — fit on the TRAINING split only,
  ##     per target; the hold-out is never seen by selection. Selected cols then
  ##     feed the normal xgboost CV.
  add_selection_cell <- function(target, method) {
    kind <- if (target == "ag") "ag" else "binary"
    oc   <- if (kind == "binary") "actual" else "event"
    pk   <- if (kind == "binary") sprintf("all_portable_prs_%s", sub("rec_def", "k", target))
            else "all_portable_prs_ag"
    prep <- .get_prepared(kind, clean_df, ag_df, groups$all_portable_prs, pk, oc)
    tr <- prep$df[prep$splits$train_idx, , drop = FALSE]
    stopifnot(length(intersect(unique(tr$participant_id), prep$splits$test_pids)) == 0L)
    imp <- fit_mice_train(tr, prep$fc)
    tr_imp <- cbind(imp$apply_new(tr), tr[, setdiff(names(tr), imp$cols), drop = FALSE])
    sel <- if (method == "lasso")
      select_lasso(tr_imp, prep$fc, outcome_col = oc,
                   family = if (kind == "binary") "binomial" else "cox")
    else select_boruta(tr_imp, prep$fc, outcome_col = oc)
    data.table::fwrite(tibble::tibble(feature = sel),
                       file.path(cfg$CACHE_DIR, sprintf("dr_selected_%s_%s.csv", method, target)))
    tag <- sprintf("%s_%s", method, target)
    recipe <- if (kind == "binary") make_binary_recipe(sel, oversample = TRUE)
              else make_survival_recipe(sel)
    fitter <- if (kind == "binary") fit_xgb_binary else fit_xgb_ag
    metric <- if (kind == "binary") function(d, p) auc_binary(d$actual, p)
              else function(d, p) cindex_survival(d, p)
    vlog("CELL ", tag, " (selection: ", length(sel), " feats)", level = "step")
    res <- run_or_load(tag, function() tryCatch(
      run_cv(prep$df, prep$splits, fitter, xgb_grid, recipe, feat_cols = sel,
             metric_fn = metric, outcome_type = if (kind == "binary") "binary" else "ag",
             outcome_col = oc),
      error = function(e) { .record_cell_failure(tag, e); NULL }))
    if (is.null(res)) return(invisible())
    data.table::fwrite(res$cv_metrics_df,
                       file.path(cfg$CACHE_DIR, paste0("09_cv_metrics_", tag, ".csv")))
    registry[[tag]] <<- list(model = method, label = paste0("selected_", method),
                             outcome = target, kind = kind, feat_cols = sel,
                             best_hp = res$best_hp,
                             best_cv_metric = suppressWarnings(max(res$cv_metrics_df$mean_metric, na.rm = TRUE)),
                             prep_key = pk, outcome_col = oc,
                             cache_path = file.path(cfg$ML_CACHE_DIR, paste0("cvres_", tag, ".rds")))
    vlog("done ", tag, "  best CV = ", sprintf("%.4f", registry[[tag]]$best_cv_metric), level = "ok")
    rm(res); if (isTRUE(cfg$GC_EACH_CELL)) gc(verbose = FALSE)
  }
  if (isTRUE(cfg$DR_ENABLE)) {
    for (meth in cfg$DR_SELECTION)
      for (from_event in cfg$STARTING_POINTS) for (k in c(1L, 2L, 3L))
        add_selection_cell(sprintf("from_event%d_rec_def%d", from_event, k), meth)
    if ("lasso" %in% cfg$DR_SELECTION) add_selection_cell("ag", "lasso")  # cox-LASSO for the recurrent-event target
  }

  saveRDS(registry, file.path(cfg$CACHE_DIR, "09_registry.rds"))
  vlog("factorial complete: ", length(registry), " cells", level = "step")
  registry
}

# Re-load a finished cell's fit + re-derive its data (used by ml_10).
load_cell <- function(entry, clean_df, ag_df) {
  res  <- readRDS(entry$cache_path)
  # Re-graft the current ml_08 apply_new() onto the stored imputation state.
  res$recipe_state <- repair_mice_state(res$recipe_state)
  # Rebuild deep-learning scoring from the pickled network (repair_dl_fit()).
  res$final_fit <- repair_dl_fit(res$final_fit)
  prep <- .get_prepared(if (entry$kind == "binary") "binary" else "ag",
                        clean_df, ag_df, entry$feat_cols, entry$prep_key, entry$outcome_col)
  list(res = res, df = prep$df, splits = prep$splits, recipe = prep$recipe, fc = prep$fc)
}
