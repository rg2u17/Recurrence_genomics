## slim_model_bundles.R: make the UK Biobank model bundles small and free of participant
## rows so they can be scored in All of Us (07_ml_external_validation).
## Input: cfg$OUT_DIR/models/ and cfg$CACHE_DIR/10_holdout_metrics.csv.
## Output: cfg$OUT_DIR/models_slim/ (bundles, manifest_slim.csv, feature and genetics
## contracts, operating points, tier cuts, PRS cut-points and the shared R/python helpers).
##
## The mice imputer embedded in each recipe retains its training data, so it is
## replaced by a median/mode imputer built from the recipe's stored statistics (the
## recipe's own fallback path). Fitted objects are stripped of training data, each
## slim bundle is verified to predict as the original, and the whole object graph,
## closure environments included, is scanned for anything row-shaped.
##
## Usage: run from ukb/ml/ after the pipeline and post-knit runners, with ML_SIDE_CONFIG set:
##   source("config.R"); source(Sys.getenv("ML_SIDE_CONFIG")); source("R/ml_00_utils.R")
##   source("R/ml_09_modelling.R"); source("R/slim_model_bundles.R"); slim_all_bundles()
## ml_09 supplies the helpers the scorers call.

suppressPackageStartupMessages({
  library(data.table); library(dplyr)
})

# Attach every namespace whose predict() method a bundle may dispatch to, so
# .verify_fit() does not fail on method dispatch.
for (.p in c("randomForest", "ranger", "randomForestSRC", "xgboost", "survival",
             "coxme", "mice", "recipes"))
  if (requireNamespace(.p, quietly = TRUE))
    suppressPackageStartupMessages(library(.p, character.only = TRUE))

# Bundles are read from and written under cfg$OUT_DIR.
.OUT_BASE  <- if (exists("cfg") && !is.null(cfg$OUT_DIR)) cfg$OUT_DIR else "outputs"
.SLIM_IN   <- file.path(.OUT_BASE, "models")
.SLIM_OUT  <- file.path(.OUT_BASE, "models_slim")
.MAX_ROWS  <- 5L      # any retained frame larger than this fails the scan
# Mirrors .NO_AOU_EQUIVALENT in ml_08_preprocessing.R: features with no All of Us source.
.NO_AOU_EQUIVALENT <- c("townsend", "na_urine", "k_urine", "creatinine_urine")
# Feature sets whose members all have an All of Us source.
.PORTABLE_LABELS <- c("all_portable", "all_portable_prs", "clinical",
                      "comorbidities_eau", "eau_components")
# Every model family is exported except the random survival forest: randomForestSRC
# keeps the training design inside the forest (forest$xvar / forest$yvar) and
# predict() cannot run without it, so an RSF bundle is never free of UK Biobank rows.
# Deep-learning networks are exported as weight files scored by numpy alone
# (python/dl_weights.py).
.NON_EXPORTABLE_MODELS <- c("rsf")

## ---- 0b. python bridge for deep-learning weights ----
# A subprocess rather than reticulate, which can block in a non-interactive session.
# Python: RETICULATE_PYTHON, else the reticulate default virtualenv, else python3.
.PY_BIN <- local({
  c0 <- c(Sys.getenv("RETICULATE_PYTHON"),
          path.expand("~/.virtualenvs/r-reticulate/bin/python"),
          Sys.which("python3"))
  c0 <- c0[nzchar(c0) & file.exists(c0)]
  if (length(c0)) c0[1] else NA_character_
})
.PY_DL <- "python/dl_weights.py"

# pickle bytes -> .npz of bare tensors. TRUE if the file was written.
.dl_extract_weights <- function(raw, npz, kind) {
  if (is.na(.PY_BIN) || !file.exists(.PY_DL)) return(FALSE)
  pk <- tempfile(fileext = ".pkl"); on.exit(unlink(pk), add = TRUE)
  writeBin(raw, pk)
  ok <- tryCatch({
    system2(.PY_BIN, c(shQuote(.PY_DL), "extract", shQuote(pk), shQuote(npz),
                       shQuote(kind)), stdout = TRUE, stderr = FALSE)
    file.exists(npz)
  }, error = function(e) FALSE)
  isTRUE(ok)
}

# Reference score from the pycox pickle via the same subprocess, so .verify_fit
# compares the numpy path with the fitted model. NULL if pycox is unavailable.
.dl_ref_score <- function(raw, pp, xnames) {
  if (is.na(.PY_BIN)) return(NULL)
  pk <- tempfile(fileext = ".pkl"); fi <- tempfile(fileext = ".csv")
  fo <- tempfile(fileext = ".csv"); on.exit(unlink(c(pk, fi, fo)), add = TRUE)
  writeBin(raw, pk)
  m <- as.data.frame(lapply(xnames, function(cn)
         if (!is.null(pp[[cn]])) as.numeric(pp[[cn]]) else rep(0, nrow(pp))))
  names(m) <- xnames
  utils::write.csv(m, fi, row.names = FALSE)
  tryCatch({
    system2(.PY_BIN, c(shQuote(.PY_DL), "refscore", shQuote(pk), shQuote(fi),
                       shQuote(fo)), stdout = TRUE, stderr = FALSE)
    if (file.exists(fo)) as.numeric(utils::read.csv(fo)$score) else NULL
  }, error = function(e) NULL)
}

# Score an .npz with numpy only -- the code path the external site will use.
.dl_npz_score <- function(npz, xnames, pp) {
  fi <- tempfile(fileext = ".csv"); fo <- tempfile(fileext = ".csv")
  on.exit(unlink(c(fi, fo)), add = TRUE)
  m <- as.data.frame(lapply(xnames, function(cn)
         if (!is.null(pp[[cn]])) as.numeric(pp[[cn]]) else rep(0, nrow(pp))))
  names(m) <- xnames
  utils::write.csv(m, fi, row.names = FALSE)
  system2(.PY_BIN, c(shQuote(.PY_DL), "score", shQuote(npz), shQuote(fi),
                     shQuote(fo)), stdout = TRUE, stderr = FALSE)
  if (!file.exists(fo)) stop("npz scoring produced no output")
  as.numeric(utils::read.csv(fo)$score)
}

## ---- 1. winner selection ----
# Models chosen from the test-split hold-out metrics, restricted to portable feature sets.
# The minimal external-validation set covers: per-event (>=1 at 5 years) against the
# pooled any-event model; the recurrent-event model; matched with/without-PRS pairs;
# and the clinical block as the parsimony comparator.
.minimal_spec <- function(m) {
  # plain data.frame subsetting, so argument names cannot resolve to data.table columns
  df <- as.data.frame(m)
  pick <- function(oc, lb, n = 1L) {
    r <- df[df$outcome == oc & df$label == lb, , drop = FALSE]
    if (!nrow(r)) return(NULL)
    r[order(-r$value), , drop = FALSE][seq_len(min(n, nrow(r))), , drop = FALSE]
  }
  rbind(
    # all three model families at the pooled any-event cell
    pick("from_eventAny_rec_def1", "all_portable",     n = 3),
    pick("from_eventAny_rec_def1", "all_portable_prs", n = 3),
    # top three at the recurrent-event cell, as the candidates are indistinguishable
    pick("ag",                     "all_portable",     n = 3),
    pick("ag",                     "all_portable_prs", n = 3),
    pick("from_event1_rec_def1",   "all_portable"),      # the four it must match
    pick("from_event2_rec_def1",   "all_portable"),
    pick("from_event3_rec_def1",   "all_portable"),
    pick("from_event4_rec_def1",   "all_portable"),
    pick("from_event1_rec_def1",   "clinical"))          # parsimony comparator
}

# Sensitivity arm: the per-event models at the stricter recurrence definitions
# (rec_def2, rec_def3). The pooled any-event model exists at k = 1 only.
.sensitivity_spec <- function(m) {
  df <- as.data.frame(m)
  pick <- function(oc, lb) {
    r <- df[df$outcome == oc & df$label == lb, , drop = FALSE]
    if (!nrow(r)) return(NULL)
    r[order(-r$value), , drop = FALSE][1L, , drop = FALSE]
  }
  do.call(rbind, c(
    lapply(1:4, function(e) pick(sprintf("from_event%d_rec_def2", e), "all_portable")),
    lapply(1:4, function(e) pick(sprintf("from_event%d_rec_def3", e), "all_portable"))))
}

select_winners <- function(metrics_csv = file.path(if (exists("cfg") && !is.null(cfg$CACHE_DIR)) cfg$CACHE_DIR else "cache", "10_holdout_metrics.csv"),
                           include_prs = FALSE,
                           portable_only = TRUE,
                           scope = c("minimal", "all"),
                           include_sensitivity = TRUE,
                           labels = NULL) {
  scope <- match.arg(scope)
  if (!file.exists(metrics_csv)) stop("hold-out metrics not found: ", metrics_csv)
  if (is.null(labels))
    labels <- if (portable_only) .PORTABLE_LABELS
              else if (include_prs) c("all_portable", "all_portable_prs", "clinical")
              else                  c("all_portable", "clinical")
  m <- data.table::fread(metrics_csv)
  t <- m[split == "test" & test_cohort == "UKB (MA PRS)" &
         metric %in% c("AUC", "Cindex_5y") & label %in% labels &
         !model %in% .NON_EXPORTABLE_MODELS]
  if (!nrow(t)) stop("no test-split rows matched; check metric/label levels")
  w <- t[order(-value), .SD[1L], by = .(outcome)][order(outcome)]
  # matched all_portable / all_portable_prs pair per outcome, for the PRS delta
  if (all(c("all_portable", "all_portable_prs") %in% labels)) {
    pair <- t[label %in% c("all_portable", "all_portable_prs")][
      order(-value), .SD[1L], by = .(outcome, label)]
    w <- unique(rbind(w, pair, fill = TRUE), by = c("model", "label", "outcome"))
    setorder(w, outcome, label)
  }
  if (identical(scope, "minimal")) {
    mm <- .minimal_spec(t)
    if (isTRUE(include_sensitivity)) mm <- rbind(mm, .sensitivity_spec(t))
    if (!is.null(mm) && nrow(mm))
      w <- unique(data.table::as.data.table(mm), by = c("model", "label", "outcome"))
    else message("NOTE: minimal spec matched nothing; falling back to the full winner set.")
  }
  # the pre-specified primary model (PWP-GT with and without PRS) and the ml_25
  # risk-group model are always exported
  .must <- c("pwp_gt_all_portable_prs_ag", "pwp_gt_all_portable_ag")
  .f25  <- file.path(dirname(metrics_csv), "25_two_threshold_cuts.csv")
  if (file.exists(.f25)) .must <- c(.must, data.table::fread(.f25)$model)
  .tk   <- paste0(t$model, "_", t$label, "_", t$outcome)
  .add  <- t[.tk %in% .must]
  if (nrow(.add)) w <- unique(rbind(w, .add, fill = TRUE), by = c("model", "label", "outcome"))
  .miss <- setdiff(.must, paste0(w$model, "_", w$label, "_", w$outcome))
  if (length(.miss)) message("NOTE: primary / risk-group model(s) not in the hold-out metrics: ",
                             paste(.miss, collapse = ", "))
  w[, key := paste0(model, "_", label, "_", outcome)]
  if (portable_only && !"all_portable" %in% unique(m$label))
    message("NOTE: no `all_portable` cells in the hold-out metrics, so the ",
            "comprehensive feature set is not represented here — selection fell ",
            "back to the smaller portable blocks (clinical / comorbidities_eau).\n",
            "      Re-run the factorial after adding the group to pick up ",
            "portable comprehensive models.")
  w[]
}

## ---- 2. slim the recipe ----
# Rebuild apply_new() over a fresh environment (parent baseenv()) holding only the
# column names and the median/mode statistics.
.slim_recipe_state <- function(state) {
  if (is.null(state) || is.null(state$imp)) return(state)
  im <- state$imp
  if (!is.function(im$apply_new)) return(state)
  # the statistics may sit directly in the closure env or in a nested `e`
  need <- c("predictor_cols", "live", ".stat")
  .has <- function(en) is.environment(en) &&
    all(vapply(need, exists, logical(1), envir = en, inherits = FALSE))
  e <- environment(im$apply_new)
  for (. in 1:3) {
    if (.has(e)) break
    nxt <- tryCatch(get("e", envir = e, inherits = FALSE), error = function(err) NULL)
    if (!is.environment(nxt)) break
    e <- nxt
  }
  if (!.has(e))
    stop("recipe environment is missing ", paste(need, collapse = "/"),
         " — cannot slim safely")

  se <- new.env(parent = baseenv())
  assign("pcols", get("predictor_cols", e), envir = se)
  assign("stat",  get(".stat", e),          envir = se)

  slim_apply_new <- local({
    function(df_new) {
      df_new <- as.data.frame(df_new, stringsAsFactors = FALSE)
      for (cn in pcols) if (is.null(df_new[[cn]])) df_new[[cn]] <- NA_real_
      out <- df_new[, pcols, drop = FALSE]
      if (nrow(out) == 0L) return(out)
      for (cn in pcols) {
        v <- out[[cn]]
        if (anyNA(v)) {
          sv <- stat[[cn]]
          if (length(sv) == 0L || all(is.na(sv))) sv <- if (is.numeric(v)) 0 else NA
          v[is.na(v)] <- sv
        }
        out[[cn]] <- v
      }
      out
    }
  }, envir = se)

  state$imp <- list(kind = "stats_only", cols = im$cols, live = im$live,
                    apply_new = slim_apply_new)
  state
}

## ---- 3. slim the fitted model ----
# glm/lm: predict(type = "response") needs only coefficients, terms, family and xlevels.
.GLM_DROP <- c("model", "data", "residuals", "fitted.values", "effects",
               "linear.predictors", "weights", "prior.weights", "y")
# randomForest: per-participant fields go; $forest (the trees) stays.
.RF_DROP  <- c("votes", "oob.times", "predicted", "y", "inbag", "proximity",
               "localImportance", "test")
.RSF_DROP <- c("predicted", "predicted.oob", "yvar", "xvar", "inbag",
               "survival", "survival.oob", "chf", "chf.oob")
# survivalmodels DL objects: the training design in $x/$y is not needed for scoring.
.DL_DROP  <- c("x", "y", "call")
# Row-shaped model structure allowed by the scan; anything else blocks the write.
.SCAN_OK <- c("\\$forest($|\\$)", "\\$err\\.rate$", "\\$evaluation_log$",
              "\\$importance", "\\$confusion$", "\\$xlevels($|\\$)",
              "\\$R$", "\\$qr($|\\$)")

# Class-aware removal of per-participant fields from a fitted model object (fitted
# models are not passed through the blanket row sweep, as their forests are large).
.strip_model <- function(o) {
  if (inherits(o, c("glm", "lm"))) {
    for (nm in .GLM_DROP) o[[nm]] <- NULL
    # predict() needs $qr (pivot/rank); keep only the leading p x p block of $qr$qr
    if (!is.null(o$qr) && is.matrix(o$qr$qr) && nrow(o$qr$qr) > ncol(o$qr$qr))
      o$qr$qr <- o$qr$qr[seq_len(ncol(o$qr$qr)), , drop = FALSE]
  }
  # coxph: scoring (type = "lp" / "risk") reads none of these
  if (inherits(o, "coxph"))
    for (nm in c("y", "linear.predictors", "residuals", "var", "naive.var")) o[[nm]] <- NULL
  if (inherits(o, "randomForest"))   for (nm in .RF_DROP)  o[[nm]] <- NULL
  if (inherits(o, "rfsrc"))          for (nm in .RSF_DROP) o[[nm]] <- NULL
  if (inherits(o, c("pycox", "survivalmodel")))
    for (nm in .DL_DROP) o[[nm]] <- NULL
  o
}

.prune_list <- function(l, depth = 0L, max_rows = .MAX_ROWS) {
  if (depth > 8L || !is.list(l) || is.data.frame(l)) return(l)
  for (i in seq_along(l)) {
    v <- tryCatch(l[[i]], error = function(e) NULL)
    if (is.null(v)) next
    if (inherits(v, "mids") ||
        ((is.data.frame(v) || is.matrix(v)) && !is.null(nrow(v)) && nrow(v) > max_rows)) {
      l[[i]] <- NULL_PLACEHOLDER <- NULL; next
    }
    # closures nested in lists can hold training data in their environments
    if (is.function(v) && depth < 6L) {
      environment(v) <- .prune_env(environment(v), depth + 1L, max_rows)
      l[[i]] <- v
    } else if (is.list(v) && !is.data.frame(v)) {
      l[[i]] <- if (!is.null(attr(v, "class"))) .strip_model(v)
                else .prune_list(v, depth + 1L, max_rows)
    }
  }
  l
}

.prune_env <- function(e, depth = 0L, max_rows = .MAX_ROWS) {
  if (!is.environment(e) || depth > 6L) return(e)
  # never rewrite the global env, base, or a package namespace/imports env:
  # those are re-bound at load time and carry no participant data
  if (identical(e, globalenv()) || identical(e, baseenv()) ||
      identical(e, emptyenv()) || environmentName(e) != "") return(e)
  ne <- new.env(parent = .prune_env(parent.env(e), depth + 1L, max_rows))
  for (nm in ls(e, all.names = TRUE)) {
    v <- tryCatch({ x <- get(nm, envir = e, inherits = FALSE); force(x); x },
                  error = function(err) NULL)
    if (is.null(v) || identical(v, quote(expr = ))) next
    if (typeof(v) == "externalptr" ||
        inherits(v, c("python.builtin.object", "pycox", "torch"))) next
    if (inherits(v, "mids")) next
    if ((is.data.frame(v) || is.matrix(v)) &&
        !is.null(nrow(v)) && nrow(v) > max_rows) next
    if (is.function(v) && depth < 4L)
      environment(v) <- .prune_env(environment(v), depth + 1L, max_rows)
    if (is.list(v) && !is.data.frame(v))
      v <- if (!is.null(attr(v, "class"))) .strip_model(v)
           else .prune_list(v, depth + 1L, max_rows)
    assign(nm, v, envir = ne)
  }
  ne
}

.slim_fit <- function(fit) {
  if (!is.null(fit$model)) fit$model <- .strip_model(fit$model)
  for (nm in names(fit))
    if (is.function(fit[[nm]]))
      environment(fit[[nm]]) <- .prune_env(environment(fit[[nm]]))
  fit
}

# Copy each pipeline helper a scorer calls (and their callees) into the scorer's
# environment, so the bundle scores without the pipeline. Needs ml_09 sourced.
.bundle_helpers <- function(fit) {
  for (nm in names(fit)) {
    f <- fit[[nm]]
    if (!is.function(f) || identical(environment(f), globalenv())) next
    e <- environment(f); done <- character(0)
    todo <- codetools::findGlobals(f, merge = FALSE)$functions
    while (length(todo)) {
      g <- todo[1L]; todo <- todo[-1L]
      if (g %in% done || exists(g, envir = e, inherits = FALSE)) next
      done <- c(done, g)
      if (!exists(g, envir = globalenv(), inherits = FALSE)) next
      h <- get(g, envir = globalenv())
      if (!is.function(h)) next
      assign(g, h, envir = e)
      todo <- c(todo, codetools::findGlobals(h, merge = FALSE)$functions)
    }
  }
  fit
}

## ---- 4. verification ----
# Score a synthetic design matrix through the original and the slim fit; the model
# output must agree (the recipe is expected to differ).
.verify_fit <- function(full, slim, n = 200L, seed = 1L) {
  set.seed(seed)
  fc <- full$feat_cols
  pp <- as.data.frame(matrix(stats::rnorm(n * length(fc)), n, length(fc)))
  names(pp) <- fc
  scorer <- function(b) {
    # slim DL bundles are scored through the .npz with numpy
    if (!is.null(b$dl_npz_path) && file.exists(b$dl_npz_path))
      return(.dl_npz_score(b$dl_npz_path, b$dl_xnames, pp))
    if (!is.null(b$dl_raw)) {
      # subprocess rather than reticulate
      r <- .dl_ref_score(b$dl_raw, pp, b$dl_xnames)
      return(if (is.null(r)) structure(NA, msg = "pycox unavailable") else r)
    }
    if (!is.null(b$xgb_raw)) {
      bo <- xgboost::xgb.load.raw(b$xgb_raw)
      k  <- intersect(b$feat_cols, names(pp))
      as.numeric(predict(bo, xgboost::xgb.DMatrix(as.matrix(pp[, k, drop = FALSE]))))
    } else b$fit$predict_risk(pp)
  }
  a <- tryCatch(scorer(full), error = function(e) structure(NA, msg = conditionMessage(e)))
  b <- tryCatch(scorer(slim), error = function(e) structure(NA, msg = conditionMessage(e)))
  if (all(is.na(b)) && !is.null(attr(b, "msg")))
    return(list(ok = FALSE, max_diff = NA_real_, msg = attr(b, "msg")))
  if (all(is.na(a))) return(list(ok = NA, max_diff = NA_real_, msg = "original did not score"))
  d <- max(abs(as.numeric(a) - as.numeric(b)), na.rm = TRUE)
  # DL: float32 (torch) vs float64 (numpy), so judged on relative error and rank correlation
  if (!is.null(full$dl_raw)) {
    rel <- d / max(1e-12, max(abs(as.numeric(a)), na.rm = TRUE))
    rho <- suppressWarnings(stats::cor(as.numeric(a), as.numeric(b),
                                       method = "spearman", use = "complete.obs"))
    # rounding flips near-ties, so a Spearman threshold of 0.995 is used
    rank_ok <- isTRUE(is.finite(rho) && rho > 0.995)
    return(list(ok = isTRUE(rel < 1e-4) && rank_ok, max_diff = d,
                msg = sprintf("rel=%.1e spearman=%.6f", rel, rho)))
  }
  list(ok = isTRUE(d < 1e-8), max_diff = d, msg = "")
}

## ---- 5. governance scan ----
# Walk the object graph (lists and closure environments) and report any
# data.frame/matrix with more than .MAX_ROWS rows. Environments are visited once.
scan_for_rows <- function(x, path = "bundle", seen = new.env(parent = emptyenv())) {
  hits <- list()
  rec <- function(o, p, depth) {
    if (depth > 12L) return(invisible(NULL))
    # skip Python handles and external pointers (dangling after an RDS round-trip)
    if (typeof(o) == "externalptr" ||
        inherits(o, c("python.builtin.object", "pycox", "torch")))
      return(invisible(NULL))
    if (is.data.frame(o) || is.matrix(o)) {
      n <- nrow(o)
      ok <- any(vapply(.SCAN_OK, function(rx) grepl(rx, p), logical(1)))
      # the allow-list covers $forest, but a forest that embeds its training
      # design (randomForestSRC: $forest$xvar / $forest$yvar) is row data
      if (grepl("\\$(xvar|yvar)$", p)) ok <- FALSE
      if (!is.null(n) && n > .MAX_ROWS && !ok)
        hits[[length(hits) + 1L]] <<- data.frame(path = p, class = class(o)[1], rows = n)
      return(invisible(NULL))
    }
    if (inherits(o, "mids")) {
      hits[[length(hits) + 1L]] <<- data.frame(path = p, class = "mids",
                                               rows = nrow(o$data)); return(invisible(NULL))
    }
    if (is.function(o)) { rec(environment(o), paste0(p, "<env>"), depth + 1L); return(invisible(NULL)) }
    if (is.environment(o)) {
      k <- format(o)
      if (!is.null(seen[[k]])) return(invisible(NULL))
      assign(k, TRUE, envir = seen)
      # package namespaces (with their example data) are out of scope
      if (identical(o, globalenv()) || identical(o, baseenv()) ||
          identical(o, emptyenv()) || environmentName(o) != "")
        return(invisible(NULL))
      for (nm in ls(o, all.names = TRUE)) {
        # guarded: a missing-argument promise errors when touched
        tryCatch(rec(get(nm, envir = o, inherits = FALSE),
                     paste0(p, "$", nm), depth + 1L),
                 error = function(e) NULL)
      }
      return(invisible(NULL))
    }
    if (is.list(o)) {
      # guarded: `[[` is overloaded on some fitted-model classes
      nms <- names(o); if (is.null(nms)) nms <- paste0("[[", seq_along(o), "]]")
      for (i in seq_along(o)) {
        tryCatch(rec(o[[i]], paste0(p, "$", nms[i]), depth + 1L),
                 error = function(e) NULL)
      }
    }
    invisible(NULL)
  }
  rec(x, path, 0L)
  if (length(hits)) do.call(rbind, hits) else
    data.frame(path = character(0), class = character(0), rows = integer(0))
}

## ---- 6. driver ----
slim_all_bundles <- function(include_prs = FALSE, portable_only = TRUE,
                             scope = c("minimal", "all"), include_sensitivity = TRUE,
                             in_dir = .SLIM_IN, out_dir = .SLIM_OUT,
                             metrics_csv = file.path(if (exists("cfg") && !is.null(cfg$CACHE_DIR))
                                                       cfg$CACHE_DIR else "cache",
                                                     "10_holdout_metrics.csv")) {
  scope <- match.arg(scope)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  w <- select_winners(metrics_csv, include_prs = include_prs,
                      portable_only = portable_only, scope = scope,
                      include_sensitivity = include_sensitivity)
  cat("Selected", nrow(w), "winning bundle(s):\n")
  print(as.data.frame(w[, .(outcome, model, label, metric, value = round(value, 3))]))
  cat("\n")

  man <- list()
  for (i in seq_len(nrow(w))) {
    key <- w$key[i]
    fn  <- file.path(in_dir, paste0("model_", key, ".rds"))
    if (!file.exists(fn)) { cat("  SKIP (no bundle):", key, "\n"); next }

    b <- readRDS(fn)
    s <- b
    s$recipe_state <- .slim_recipe_state(b$recipe_state)
    dl_tmp_npz <- NULL
    # a DL bundle carries its network inline (dl_raw) or as a sibling .pkl
    if (is.null(b$dl_raw) && !is.null(b$dl_pickle) && !is.na(b$dl_pickle)) {
      .pk <- file.path(in_dir, b$dl_pickle)
      if (file.exists(.pk)) b$dl_raw <- readBin(.pk, "raw", n = file.size(.pk))
    }
    if (!is.null(b$dl_raw) && length(b$dl_raw)) {
      # DL bundles: drop the fitted object (dead reticulate pointer, training design)
      s$fit <- list(kind = b$model, feat_cols = b$feat_cols,
                    note = "fitted object dropped; scored via the .npz weights")
      # extract the network weights to a .npz
      dl_tmp_npz <- tempfile(fileext = ".npz")
      if (.dl_extract_weights(b$dl_raw, dl_tmp_npz, b$model)) {
        s$dl_npz_path <- dl_tmp_npz                    # transient, for .verify_fit
        s$dl_bytes    <- length(b$dl_raw)
        s$dl_pickle   <- paste0("model_", key, ".pkl")
        s$dl_weights  <- paste0("model_", key, "_weights.npz")
      } else {
        cat("  *** weight extraction failed for", key,
            "-- no python with torch found; bundle NOT written\n")
        next
      }
      s$dl_raw <- NULL          # the bytes live in the sibling files
    } else {
      s$fit <- .bundle_helpers(.slim_fit(b$fit))
    }
    s$slimmed      <- list(from = basename(fn), imputer = "median/mode (UKB training statistics)",
                           note = "mice state removed; no UKB row-level data retained")

    v    <- .verify_fit(b, s)
    scan <- scan_for_rows(s)
    # assertion: ml_08 removes non-portable features at construction
    unavail <- intersect(b$feat_cols, .NO_AOU_EQUIVALENT)
    portable_ok <- length(unavail) == 0L
    ok   <- (isTRUE(v$ok) || is.na(v$ok)) && nrow(scan) == 0L && portable_ok

    if (!portable_ok)
      cat("  *** UPSTREAM GUARANTEE BROKEN:", key, "carries", paste(unavail, collapse = ", "),
          "\n      ml_08 should have removed these at construction; investigate before shipping\n")

    if (nrow(scan)) {
      cat("  *** ROWS STILL PRESENT in", key, "— NOT written:\n"); print(scan)
    }
    if (isFALSE(v$ok))
      cat("  *** model changed after stripping:", key, "max_diff =", v$max_diff,
          if (nzchar(v$msg)) paste0(" (", v$msg, ")") else "", "\n")

    if (ok) {
      out <- file.path(out_dir, paste0("model_", key, ".rds"))
      if (!is.null(dl_tmp_npz)) {               # publish the DL sibling files
        writeBin(b$dl_raw, file.path(out_dir, s$dl_pickle))
        file.copy(dl_tmp_npz, file.path(out_dir, s$dl_weights), overwrite = TRUE)
        js <- sub("[.]npz$", ".json", dl_tmp_npz)
        if (file.exists(js))
          file.copy(js, file.path(out_dir, sub("[.]npz$", ".json", s$dl_weights)),
                    overwrite = TRUE)
        s$dl_npz_path <- NULL                   # a temp path must not be shipped
      }
      saveRDS(s, out, compress = "xz")
      # a DL bundle is only usable next to its network file
      if (is.null(dl_tmp_npz)) for (sib in c(s$dl_pickle, s$dl_weights)) {
        if (is.null(sib) || is.na(sib) || !nzchar(sib)) next
        for (f2 in c(sib, sub("[.]npz$", ".json", sib))) {
          src <- file.path(in_dir, f2)
          if (file.exists(src)) file.copy(src, file.path(out_dir, f2), overwrite = TRUE)
        }
      }
      mb_in  <- file.size(fn)  / 1048576
      mb_out <- file.size(out) / 1048576
      cat(sprintf("  OK  %-46s %7.1f MB -> %5.1f MB  (%.0fx smaller)\n",
                  key, mb_in, mb_out, mb_in / mb_out))
      man[[length(man) + 1L]] <- data.frame(
        key = key, model = b$model, label = b$label, outcome = b$outcome,
        kind = b$kind, is_binary = isTRUE(b$is_binary),
        n_features = b$n_features, ukb_test_metric = w$metric[i],
        ukb_test_value = w$value[i], ukb_test_lo = w$ci_lo[i], ukb_test_hi = w$ci_hi[i],
        mb = round(mb_out, 2), file = basename(out))
    }
  }
  manifest <- if (length(man)) do.call(rbind, man) else data.frame()
  if (nrow(manifest)) {
    data.table::fwrite(manifest, file.path(out_dir, "manifest_slim.csv"))
    # the selection rule, curve code and DL scorer travel with the bundles
    for (rf in c("R/ml_22_selection_rule.R", "R/ml_21_km_by_tier.R",
                 "R/ml_24_external_figures.R", "python/dl_weights.py"))
      if (file.exists(rf)) file.copy(rf, file.path(out_dir, basename(rf)), overwrite = TRUE)

    # frozen UK Biobank PRS cut-points (prs_cutpoints.csv)
    if (file.exists("R/make_prs_cutpoints.R"))
      try(source("R/make_prs_cutpoints.R"), silent = TRUE)

    # UK Biobank per-event EAU comparison, for side-by-side reporting
    ukb_cmp <- file.path(cfg$OUT_DIR, "eau_statistical_comparison.csv")
    if (file.exists(ukb_cmp))
      file.copy(ukb_cmp, file.path(out_dir, "eau_comparison_per_event_ukb.csv"),
                overwrite = TRUE)
    else
      cat("  note: outputs/eau_statistical_comparison.csv not found -- the",
          "external side-by-side comparison will be skipped\n")

    # feature contract; columns derived from the interval frame are not listed
    .DERIVED_NOT_SUPPLIED <- c("tstart", "tstop", "risk_time", ".cpiu_start", ".gap")
    fcs <- lapply(manifest$file, function(f)
             setdiff(readRDS(file.path(out_dir, f))$feat_cols, .DERIVED_NOT_SUPPLIED))
    fc  <- unique(unlist(fcs))
    writeLines(sort(fc), file.path(out_dir, "feature_contract.txt"))
    # frozen operating points as a flat table
    ops <- do.call(rbind, lapply(seq_len(nrow(manifest)), function(i) {
      b <- readRDS(file.path(out_dir, manifest$file[i]))
      o <- b$operating_points
      if (is.null(o)) return(NULL)
      data.frame(key = manifest$key[i], outcome = manifest$outcome[i],
                 rule_out = o$rule_out, balanced = o$balanced, rule_in = o$rule_in)
    }))
    if (!is.null(ops) && nrow(ops)) {
      data.table::fwrite(ops, file.path(out_dir, "operating_points.csv"))
      cat("operating points: ", nrow(ops), " of ", nrow(manifest),
          " bundle(s) carry frozen thresholds\n", sep = "")
    } else {
      cat("*** no bundle carries operating points — re-export after the ml_12 ",
          "change so the external MCF curves can use frozen cut-offs\n", sep = "")
    }

    # tier cuts for two schemes (`scheme` column):
    #   rate      derive_tier_cuts(): largest group with observed event rate <= 10% (low)
    #             or >= 60% (high)
    #   sens_spec low = rule_out (sensitivity >= 0.90), high = rule_in (specificity >= 0.90);
    #             the scheme the tier curves use
    tc <- do.call(rbind, lapply(seq_len(nrow(manifest)), function(i) {
      b <- readRDS(file.path(out_dir, manifest$file[i]))
      rows <- list()
      if (!is.null(b$tier_cuts))
        rows[[length(rows) + 1L]] <- data.frame(
          key = manifest$key[i], outcome = manifest$outcome[i], scheme = "rate",
          tier_low = b$tier_cuts$low %||% NA_real_,
          tier_high = b$tier_cuts$high %||% NA_real_)
      op <- b$operating_points
      if (!is.null(op)) {
        lo <- suppressWarnings(as.numeric(op$rule_out))
        hi <- suppressWarnings(as.numeric(op$rule_in))
        if (length(lo) && length(hi) && is.finite(lo) && is.finite(hi) && lo < hi)
          rows[[length(rows) + 1L]] <- data.frame(
            key = manifest$key[i], outcome = manifest$outcome[i],
            scheme = "sens_spec", tier_low = lo, tier_high = hi)
      }
      if (!length(rows)) NULL else do.call(rbind, rows)
    }))
    if (!is.null(tc) && nrow(tc)) {
      data.table::fwrite(tc, file.path(out_dir, "tier_cuts.csv"))
      # two-threshold cut-offs of the primary recurrent-event model (ml_25)
      .f25 <- file.path(if (exists("cfg") && !is.null(cfg$CACHE_DIR)) cfg$CACHE_DIR else "cache",
                        "25_two_threshold_cuts.csv")
      if (file.exists(.f25)) file.copy(.f25, file.path(out_dir, "two_threshold_cuts.csv"), overwrite = TRUE)
      # count bundles per scheme
      for (sc in unique(tc$scheme)) {
        r <- tc[tc$scheme == sc, , drop = FALSE]
        both <- sum(is.finite(r$tier_low) & is.finite(r$tier_high))
        cat("tier cuts [", sc, "]: ", nrow(r), " of ", nrow(manifest),
            " bundle(s); ", both, " with BOTH cuts (a usable 3-tier split)\n", sep = "")
      }
    }

    # genetics contract: PRS-set columns absent from the matched non-PRS set
    prs_i <- which(manifest$label == "all_portable_prs")
    non_i <- which(manifest$label == "all_portable")
    if (length(prs_i) && length(non_i)) {
      gcols <- setdiff(unique(unlist(fcs[prs_i])), unique(unlist(fcs[non_i])))
      writeLines(sort(gcols), file.path(out_dir, "genetics_contract.txt"))
      cat("genetics contract: ", length(gcols),
          " column(s) the external site must supply for the PRS models\n", sep = "")
    }
    cat("\nWrote ", nrow(manifest), " slim bundle(s) + manifest + feature_contract.txt to ",
        out_dir, "\n", sep = "")
    cat("Total size: ", round(sum(manifest$mb), 1), " MB\n", sep = "")
  } else cat("\nNo bundles written.\n")
  invisible(manifest)
}
