## ml_dr.R: dimensionality reduction and feature selection: UMAP embeddings (global
## and per block), a correlation/near-zero-variance filter, LASSO and Boruta selection.
## UMAP and the filter are unsupervised (full cohort, or training rows only if
## cfg$DR_TRAIN_ONLY); LASSO and Boruta are fitted on the training split only.

## ---- UMAP -----------------------------------------------------------------
# Fit a UMAP model on a numeric matrix (rows = participants). MICE-imputes the
# block first (via the supplied recipe state OR a quick median fill), then fits
# uwot with ret_model = TRUE so new data can be projected later.
fit_umap <- function(X, k = 2L, n_neighbors = 15L, min_dist = 0.1,
                     seed = cfg$SEED) {
  X <- as.matrix(X)
  # median-impute any residual NA (UMAP cannot take NA); store medians.
  med <- apply(X, 2L, stats::median, na.rm = TRUE)
  med[!is.finite(med)] <- 0
  for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- med[j]
  set.seed(seed)
  m <- uwot::umap(X, n_components = k, n_neighbors = min(n_neighbors, nrow(X) - 1L),
                  min_dist = min_dist, ret_model = TRUE, verbose = FALSE)
  list(model = m, cols = colnames(X), med = med,
       transform = function(newX) {
         newX <- as.matrix(newX)[, colnames(X), drop = FALSE]
         for (j in seq_len(ncol(newX))) newX[is.na(newX[, j]), j] <- med[j]
         set.seed(seed)
         uwot::umap_transform(newX, m)
       })
}

# Attach global + per-block UMAP embedding columns to the cleaned table.
# `groups` is the feature-group manifest from build_feature_groups().
# Returns list(df = augmented clean_df, models = named uwot models).
build_umap_features <- function(clean_df, groups,
                                k_global = cfg$DR_UMAP_K_GLOBAL,
                                k_block  = cfg$DR_UMAP_K_BLOCK,
                                train_idx = NULL) {
  fit_rows <- if (isTRUE(cfg$DR_TRAIN_ONLY) && !is.null(train_idx)) train_idx
              else seq_len(nrow(clean_df))
  models <- list(); df <- clean_df
  num_cols <- function(cols) {
    cols <- intersect(cols, names(df))
    cols[vapply(cols, function(cn) is.numeric(df[[cn]]), logical(1))]
  }
  embed_block <- function(block_name, cols, k, prefix) {
    cols <- num_cols(cols)
    if (length(cols) < 3L) { vlog("UMAP skip ", block_name, " (<3 numeric cols)", level = "warn"); return(invisible()) }
    fit <- tryCatch(fit_umap(df[fit_rows, cols, drop = FALSE], k = k),
                    error = function(e) { vlog("UMAP failed ", block_name, ": ",
                                               conditionMessage(e), level = "warn"); NULL })
    if (is.null(fit)) return(invisible())
    emb <- fit$transform(df[, cols, drop = FALSE])
    cn  <- paste0(prefix, seq_len(ncol(emb)))
    df[cn] <<- as.data.frame(emb)
    models[[block_name]] <<- fit
    vlog("UMAP ", block_name, " -> ", length(cn), " dims", level = "ok")
  }
  # global (all numeric continuous features in all_with_prs)
  embed_block("global", groups$all_portable_prs, k_global, "umapG_")
  # per block (no diet block: dietary factors are not modelled)
  if (!is.null(groups$serum))    embed_block("serum",    groups$serum,    k_block, "umapSerum_")
  if (!is.null(groups$genetics)) embed_block("genetics", groups$genetics, k_block, "umapGen_")
  saveRDS(models, file.path(cfg$CACHE_DIR, "dr_umap_models.rds"))
  list(df = df, models = models)
}

## ---- correlation + near-zero-variance filter (unsupervised) ---------------
corr_nzv_filter <- function(df, feat_cols, cutoff = cfg$DR_CORR_CUTOFF) {
  fc <- intersect(feat_cols, names(df))
  num <- fc[vapply(fc, function(cn) is.numeric(df[[cn]]), logical(1))]
  keep_non_num <- setdiff(fc, num)
  X <- df[, num, drop = FALSE]
  # drop near-zero-variance
  nzv <- tryCatch(caret::nearZeroVar(X), error = function(e) integer(0))
  if (length(nzv)) num <- num[-nzv]
  X <- df[, num, drop = FALSE]
  # drop one of each highly-correlated pair (complete-obs correlation)
  if (length(num) >= 2L) {
    cm <- suppressWarnings(stats::cor(X, use = "pairwise.complete.obs"))
    cm[!is.finite(cm)] <- 0
    drop <- tryCatch(caret::findCorrelation(cm, cutoff = cutoff, names = TRUE),
                     error = function(e) character(0))
    num <- setdiff(num, drop)
  }
  retained <- c(keep_non_num, num)
  vlog("corr/NZV filter: kept ", length(retained), " / ", length(fc), " features")
  retained
}

## ---- supervised selection -------------------------------------------------
# LASSO via glmnet; lambda.1se non-zero coefficients. family = "binomial"
# (binary outcome) or "cox" (recurrent-event Surv(tstart,tstop,event)).
select_lasso <- function(train_df, feat_cols, outcome_col = "actual",
                         family = c("binomial", "cox"), seed = cfg$SEED) {
  family <- match.arg(family)
  fc <- intersect(feat_cols, names(train_df))
  num <- fc[vapply(fc, function(cn) is.numeric(train_df[[cn]]), logical(1))]
  X <- as.matrix(train_df[, num, drop = FALSE])
  X[is.na(X)] <- 0
  set.seed(seed)
  fit <- tryCatch({
    if (family == "binomial") {
      y <- as.integer(train_df[[outcome_col]] == 1L)
      glmnet::cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 5)
    } else {
      # glmnet Cox takes 2-col Surv(time, status); use gap time (tstop - tstart),
      # matching the recurrent-event fitters' left-truncation-free encoding.
      y <- survival::Surv(pmax(train_df$tstop - train_df$tstart, 1e-6), train_df$event)
      glmnet::cv.glmnet(X, y, family = "cox", alpha = 1, nfolds = 5)
    }
  }, error = function(e) { vlog("LASSO failed: ", conditionMessage(e), level = "warn"); NULL })
  if (is.null(fit)) return(num)
  co <- as.matrix(stats::coef(fit, s = "lambda.1se"))
  sel <- rownames(co)[which(co[, 1] != 0)]
  sel <- setdiff(sel, "(Intercept)")
  if (!length(sel)) sel <- num            # fall back to all if LASSO zeroed everything
  vlog("LASSO selected ", length(sel), " / ", length(num), " features")
  sel
}

# Boruta confirmed (+ tentative) features against a binary outcome. For the
# recurrent-event target the caller passes a binary surrogate (event ever)
# outcome column.
select_boruta <- function(train_df, feat_cols, outcome_col = "actual",
                          seed = cfg$SEED, maxRuns = 100L) {
  fc <- intersect(feat_cols, names(train_df))
  d  <- train_df[, c(fc, outcome_col), drop = FALSE]
  d  <- d[!is.na(d[[outcome_col]]), , drop = FALSE]
  for (cn in fc) if (is.numeric(d[[cn]])) d[[cn]][is.na(d[[cn]])] <- stats::median(d[[cn]], na.rm = TRUE)
  d[[outcome_col]] <- factor(d[[outcome_col]])
  set.seed(seed)
  bor <- tryCatch(Boruta::Boruta(stats::as.formula(paste(outcome_col, "~ .")),
                                 data = d, maxRuns = maxRuns, doTrace = 0),
                  error = function(e) { vlog("Boruta failed: ", conditionMessage(e), level = "warn"); NULL })
  if (is.null(bor)) return(fc)
  dec <- Boruta::getSelectedAttributes(bor, withTentative = TRUE)
  if (!length(dec)) dec <- fc
  vlog("Boruta selected ", length(dec), " / ", length(fc), " features")
  dec
}

## ---- EDA embedding plot ---------------------------------------------------
# emb_df: data.frame with x, y (UMAP dims) + a `colour_by` column.
umap_embedding_plot <- function(emb_df, x = "umapG_1", y = "umapG_2",
                                colour_by, title = NULL) {
  ggplot2::ggplot(emb_df, ggplot2::aes(.data[[x]], .data[[y]],
                                       colour = .data[[colour_by]])) +
    ggplot2::geom_point(size = 0.6, alpha = 0.5) +
    ggplot2::labs(x = x, y = y, colour = colour_by,
                  title = title %||% paste("UMAP embedding by", colour_by)) +
    ggplot2::theme_bw()
}
`%||%` <- function(a, b) if (is.null(a)) b else a
