## ml_00_utils.R: shared utilities (packages, logging, caching, input-path
## resolution, copying of external inputs, presentation labels).
## Defines functions only; requires `cfg` from config.R. Sourced first by the pipeline.

## ---- packages -------------------------------------------------------------
.ml_pkgs <- c(
  "tidyverse", "data.table", "purrr", "stringr",
  "survival", "randomForestSRC", "randomForest", "xgboost", "caret",
  "mice", "pROC", "timeROC", "cutpointr",
  "gt", "kableExtra", "fastshap", "iml", "cli", "reticulate",
  "uwot", "glmnet", "Boruta"
)
load_ml_packages <- function() {
  # Set a CRAN mirror for non-interactive sessions; installs are non-fatal.
  repos <- getOption("repos")
  if (is.null(repos[["CRAN"]]) || !nzchar(repos[["CRAN"]]) || repos[["CRAN"]] == "@CRAN@")
    options(repos = c(CRAN = "https://cloud.r-project.org"))
  miss <- setdiff(.ml_pkgs, rownames(installed.packages()))
  if (length(miss)) try(install.packages(miss), silent = TRUE)
  suppressPackageStartupMessages(
    invisible(lapply(.ml_pkgs, require, character.only = TRUE)))
  if (!requireNamespace("survivalmodels", quietly = TRUE))
    try(install.packages("survivalmodels"), silent = TRUE)
}

## ---- verbose logging + memory --------------------------------------------
.t0 <- Sys.time()
mem_str <- function() {
  mb <- tryCatch(sum(gc(verbose = FALSE)[, 2]), error = function(e) NA_real_)
  if (is.na(mb)) "? MB" else sprintf("%.0f MB", mb)
}
vlog <- function(..., level = c("info", "step", "ok", "warn")) {
  if (!isTRUE(cfg$VERBOSE)) return(invisible())
  level <- match.arg(level)
  el <- as.numeric(difftime(Sys.time(), .t0, units = "mins"))
  stamp <- sprintf("[%s | +%5.1fm | %s]",
                   format(Sys.time(), "%H:%M:%S"), el, mem_str())
  msg <- paste0(stamp, " ", paste0(..., collapse = ""))
  switch(level,
    info = message(msg),
    step = message("\n", strrep("-", 72), "\n", msg),
    ok   = message(msg, "  [OK]"),
    # message(), not warning(): the Rmd sets warning = FALSE, and messages stream in place.
    warn = message(msg, "  [WARN]"))
  invisible()
}

## ---- generic cache helpers ------------------------------------------------
# Stage-level CSV cache: short-circuit a stage when its CSV exists.
read_or_build <- function(cache_file, build_fn, refresh = cfg$REFRESH_CACHE) {
  path <- file.path(cfg$CACHE_DIR, cache_file)
  if (isTRUE(cfg$USE_CACHE) && !isTRUE(refresh) && file.exists(path)) {
    vlog("cache HIT  -> ", cache_file, level = "ok")
    return(data.table::fread(path) |> tibble::as_tibble() |>
             dplyr::mutate(participant_id = as.character(participant_id)))
  }
  vlog("cache MISS -> ", cache_file, " (building ...)")
  out <- build_fn()
  if (!is.null(out)) {
    if (!dir.exists(cfg$CACHE_DIR)) dir.create(cfg$CACHE_DIR, recursive = TRUE)
    data.table::fwrite(out, path)
    vlog("cached     -> ", cache_file, " (", nrow(out), " rows x ",
         ncol(out), " cols)", level = "ok")
  }
  out
}

# Per-CV-cell RDS cache (resumable model training).
run_or_load <- function(tag, fun) {
  path <- file.path(cfg$ML_CACHE_DIR, paste0("cvres_", tag, ".rds"))
  if (isTRUE(cfg$USE_CACHE) && !isTRUE(cfg$REFRESH_CACHE) && file.exists(path)) {
    vlog("cv cache HIT  -> ", tag, level = "ok")
    return(readRDS(path))
  }
  vlog("cv cache MISS -> ", tag, " (computing ...)")
  res <- fun()
  if (!is.null(res)) {
    if (!dir.exists(cfg$ML_CACHE_DIR)) dir.create(cfg$ML_CACHE_DIR, recursive = TRUE)
    saveRDS(res, path)
    vlog("cv cached     -> ", tag, level = "ok")
  }
  res
}

## ---- input-path resolution + bootstrap -----------------------------------
# Inputs copied into cfg$INPUTS_DIR: logical key -> (external path, local basename).
.input_map <- function() {
  list(
    transitions = list(ext = file.path(cfg$REC_DIR, "transitions_long_ukb.csv"),  loc = "transitions_long_ukb.csv"),
    dates       = list(ext = file.path(cfg$REC_DIR, "dates_detailed_ukb.csv"),    loc = "dates_detailed_ukb.csv"),
    events      = list(ext = file.path(cfg$REC_DIR, "event_dates_long_ukb.csv"),  loc = "event_dates_long_ukb.csv"),
    presentation = list(ext = file.path(cfg$REC_DIR, "event_presentation_ukb.csv"), loc = "event_presentation_ukb.csv"),
    event_cov   = list(ext = file.path(cfg$REC_DIR, "event_covariates_ukb.rds"),   loc = "event_covariates_ukb.rds"),
    pmhx        = list(ext = file.path(cfg$REC_DIR, "pmhx_cleaned_1.rds"),         loc = "pmhx_cleaned_1.rds"),
    pmhx2       = list(ext = file.path(cfg$REC_DIR, "pmhx_cleaned_2.rds"),         loc = "pmhx_cleaned_2.rds"),
    pmhx3       = list(ext = file.path(cfg$REC_DIR, "pmhx_cleaned_3.rds"),         loc = "pmhx_cleaned_3.rds"),
    pmhx4       = list(ext = file.path(cfg$REC_DIR, "pmhx_cleaned_4.rds"),         loc = "pmhx_cleaned_4.rds"),
    age         = list(ext = file.path(cfg$REC_DIR, "age_at_first_stone_df.rds"),  loc = "age_at_first_stone_df.rds"),
    sfnsf       = list(ext = cfg$SF_NSF_PATH,                                      loc = "pheno_allsf_nsf.txt")
  )
}
# PRS profiles are resolved separately. MA and AoU were scored at different
# p-thresholds, so the threshold list depends on the discovery cohort (prefix).
prs_thresholds_for <- function(prefix) {
  if (identical(prefix, cfg$PRS_PREFIX_AOU))
    cfg$PRS_THRESHOLDS_AOU %||% cfg$PRS_THRESHOLDS
  else if (!is.null(cfg$PRS_PREFIX_REC) && identical(prefix, cfg$PRS_PREFIX_REC))
    cfg$PRS_THRESHOLDS_REC %||% cfg$PRS_THRESHOLDS
  else
    cfg$PRS_THRESHOLDS_UKB %||% cfg$PRS_THRESHOLDS
}

# Discovery cohorts to look for; the recurrent-event score (REC_score) is used
# only when enabled and its profiles are present.
prs_prefixes <- function() {
  p <- c(cfg$PRS_PREFIX_UKB, cfg$PRS_PREFIX_AOU)
  if (isTRUE(cfg$USE_REC_PRS) && !is.null(cfg$PRS_PREFIX_REC))
    p <- c(p, cfg$PRS_PREFIX_REC)
  p
}

prs_input_path <- function(thr, prefix) {
  loc <- file.path(cfg$INPUTS_DIR, paste0(prefix, thr, ".profile"))
  if (file.exists(loc)) loc else paste0(prefix, thr, ".profile")
}
# Resolve a reused input by key: prefer the local cfg$INPUTS_DIR copy if present.
input_file <- function(key) {
  m <- .input_map()[[key]]
  if (is.null(m)) stop("unknown input key: ", key)
  loc <- file.path(cfg$INPUTS_DIR, m$loc)
  if (file.exists(loc)) loc else m$ext
}

# Idempotent copy of all reused inputs (REC_DIR, PRS profiles, SF_NSF_PATH) into cfg$INPUTS_DIR.
bootstrap_inputs <- function() {
  if (!dir.exists(cfg$INPUTS_DIR)) dir.create(cfg$INPUTS_DIR, recursive = TRUE)
  copied <- 0L; missing <- character(0)
  # Copies a source file again whenever it is newer than the local copy, and reports the refresh.
  stale <- character(0)
  do_copy <- function(src, dst) {
    if (!file.exists(src)) { missing <<- c(missing, src); return(invisible()) }
    if (!file.exists(dst)) { file.copy(src, dst); copied <<- copied + 1L; return(invisible()) }
    if (file.mtime(src) > file.mtime(dst) + 1) {
      stale <<- c(stale, basename(dst))
      file.copy(src, dst, overwrite = TRUE); copied <<- copied + 1L
    }
  }
  for (m in .input_map())
    do_copy(m$ext, file.path(cfg$INPUTS_DIR, m$loc))
  for (pfx in prs_prefixes())
    for (thr in prs_thresholds_for(pfx))
      do_copy(paste0(pfx, thr, ".profile"),
              file.path(cfg$INPUTS_DIR, paste0(pfx, thr, ".profile")))
  vlog("bootstrap_inputs: copied ", copied, " file(s) into ", cfg$INPUTS_DIR,
       if (length(missing)) paste0("; MISSING: ", paste(basename(missing), collapse = ", ")) else "",
       level = if (length(missing)) "warn" else "ok")
  invisible(list(copied = copied, missing = missing))
  if (length(stale))
    vlog("inputs REFRESHED (source was newer): ", paste(stale, collapse = ", "),
         " -- cached model cells built on the old inputs are now stale and ",
         "should be rebuilt", level = "warn")
}

## ---- small data helpers ---------------------------------------------------
# Robust read of a wide UKB CSV (quoted multi-line headers handled by fread).
read_ukb <- function(path) {
  if (!file.exists(path)) stop("file not found: ", path)
  data.table::fread(path, check.names = FALSE, showProgress = FALSE) |>
    tibble::as_tibble()
}
# Find the single column whose name matches `pattern` (regex). Returns NA if
# none / multiple-and-`first`=FALSE. UKB headers often carry " | Instance n".
pick_col <- function(df, pattern, first = TRUE) {
  hit <- grep(pattern, names(df), value = TRUE, perl = TRUE)
  if (!length(hit)) return(NA_character_)
  if (length(hit) > 1L && !first) return(NA_character_)
  hit[1]
}
# Coalesce the first non-NA across a set of instance columns matching `pattern`
# (e.g. Instance 0 then 1 then 2 ...). Returns a numeric vector.
coalesce_instances <- function(df, pattern, instances = NULL) {
  hit <- grep(pattern, names(df), value = TRUE, perl = TRUE)
  if (!length(hit)) return(rep(NA_real_, nrow(df)))
  # order by the trailing Instance number so 0 wins, then 1, ...
  inst <- suppressWarnings(as.integer(stringr::str_match(hit, "Instance\\s*(\\d+)")[, 2]))
  # `instances` restricts to the listed instance numbers (e.g. 0 = the dated
  # recruitment visit; see ml_04b_timing_censoring.R)
  if (!is.null(instances)) { keep <- !is.na(inst) & inst %in% instances; hit <- hit[keep]; inst <- inst[keep] }
  if (!length(hit)) return(rep(NA_real_, nrow(df)))
  hit  <- hit[order(ifelse(is.na(inst), 99L, inst))]
  out  <- rep(NA_real_, nrow(df))
  for (cn in hit) {
    v <- suppressWarnings(as.numeric(df[[cn]]))
    out <- ifelse(is.na(out), v, out)
  }
  out
}
# Try to set up pycox + torch via reticulate for DeepHit/DeepSurv. Returns
# TRUE on success; the caller assigns the result to cfg$RUN_DL.
try_dl_setup <- function() {
  if (!requireNamespace("reticulate", quietly = TRUE)) return(FALSE)
  ok <- tryCatch({
    reticulate::use_condaenv("r-pycox", required = FALSE)
    if (!reticulate::py_module_available("pycox"))
      reticulate::py_install(c("pycox", "torch", "torchtuples", "numpy<2"), pip = TRUE)
    reticulate::py_module_available("pycox") &&
      reticulate::py_module_available("torch") &&
      reticulate::py_module_available("torchtuples")
  }, error = function(e) { message("DL bootstrap failed: ", conditionMessage(e)); FALSE })
  if (ok) try({ reticulate::import("torch")$manual_seed(as.integer(cfg$SEED)) }, silent = TRUE)
  ok
}

# Standardise the participant id column (UKB "Participant ID" / eid / IID).
std_pid <- function(df) {
  idcol <- pick_col(df, "^Participant ID$|^participant_id$|^eid$|^IID$")
  if (is.na(idcol)) stop("no participant id column found in: ",
                         paste(head(names(df)), collapse = ", "))
  df[["participant_id"]] <- as.character(df[[idcol]])
  df
}

## ---- human-readable labels for figures ------------------------------------
# Applied at presentation only; CSVs keep the raw names. Unknown codes fall
# back to de-underscored Title Case.

.FEATURE_LABELS <- c(
  # EAU high-risk comorbidities
  eau_high = "EAU high-risk", n_eau_components = "Number of EAU risk components", metabolic_disorder = "Metabolic disorder",
  metabolic_syndrome = "Metabolic syndrome", hyperpth = "Hyperparathyroidism",
  immunosuppression = "Immunosuppression",
  transplant_immunosuppression = "Transplant immunosuppression",
  pkd = "Polycystic kidney disease", msk = "Medullary sponge kidney",
  bowel_surgery = "Bowel surgery", ibd = "Inflammatory bowel disease",
  malabsorption = "Malabsorption", sarcoidosis = "Sarcoidosis",
  spinal_injury = "Spinal injury", cf = "Cystic fibrosis",
  pujo = "PUJ obstruction", diverticulum = "Calyceal diverticulum",
  ureteric_stricture = "Ureteric stricture",
  vur = "Vesicoureteric reflux", single_kidney = "Solitary kidney",
  ileal_conduit = "Ileal conduit", eating_disorder = "Eating disorder",
  horshoe_kidney = "Horseshoe kidney",
  # stone history / demographics
  age_at_first_stone = "Age at first stone", age_lt_25 = "First stone before age 25",
  prior_gap_months = "Months since previous stone",
  last_stone_eswl = "Last stone treated: ESWL", last_stone_urs = "Last stone treated: URS",
  last_stone_pcnl_open = "Last stone treated: PCNL/open",
  n_recurrences = "Number of recurrences", subsequent_events = "Subsequent events",
  subsequent_events_horizon = "Subsequent events within horizon",
  follow_up_from_start_years = "Follow-up from start (years)",
  sex = "Sex", townsend = "Townsend deprivation index", dob = "Date of birth",
  # anthropometry / vitals
  bmi = "Body mass index", whr = "Waist-to-hip ratio",
  waist_circumference = "Waist circumference", hip_circumference = "Hip circumference",
  systolic_bp = "Systolic blood pressure", diastolic_bp = "Diastolic blood pressure",
  # serum biochemistry
  calcium = "Serum calcium", adjca = "Adjusted calcium", albumin = "Albumin",
  vitamin_d = "Vitamin D", phosphate = "Phosphate", creatinine = "Creatinine",
  cystatin_c = "Cystatin C", urea = "Urea", urate = "Urate",
  hdl = "HDL cholesterol", ldl = "LDL cholesterol",
  triglycerides = "Triglycerides", hba1c = "HbA1c", glucose = "Glucose",
  alp = "Alkaline phosphatase", alt = "ALT", ast = "AST",
  bilirubin = "Bilirubin",
  na_urine = "Urinary sodium", k_urine = "Urinary potassium",
  creatinine_urine = "Urinary creatinine",
  # polygenic scores
  PRS_cont = "Polygenic risk score (continuous)",
  Optimal_cutpoint_ge = "PRS above optimal cut-point",
  Optimal_cutpoint_le = "PRS below optimal cut-point",
  Top_decile = "PRS top decile", Bottom_decile = "PRS bottom decile",
  Top_quartile = "PRS top quartile", Bottom_quartile = "PRS bottom quartile",
  # derived / engineered
  tstart = "Time since index (years)", risk_time = "Exposure time",
  .cpiu_start = "Interval start (years)",
  from_event_num = "Stone episode number",
  fluid_intake = "Fluid intake", meat_eater = "Meat eater")

.MODEL_LABELS <- c(
  glm = "Logistic regression", rf = "Random forest", xgb = "XGBoost",
  rsf = "Random survival forest", xgb_ag = "XGBoost (Cox)",
  pwp_gt = "PWP gap-time", pwp_tt = "PWP total-time",
  cpiu_xgb = "CPIU XGBoost", cpiu_rf = "CPIU random forest",
  deephit = "DeepHit", deepsurv = "DeepSurv",
  lasso = "LASSO-selected", boruta = "Boruta-selected")

.FEATURESET_LABELS <- c(
  all_portable = "All features (no PRS)", all_portable_prs = "All features + PRS",
  all_no_prs = "All features (no PRS)", all_with_prs = "All features + PRS",
  clinical = "Clinical only", eau_components = "EAU component count", genetics = "Genetics only", serum = "Serum only",
  comorbidities_eau = "EAU comorbidities", demographics_anthro = "Demographics",
  umap_global = "UMAP (all features)", umap_serum = "UMAP (serum)",
  umap_genetics = "UMAP (genetics)", decorrelated_all = "Decorrelated features",
  selected_lasso = "LASSO-selected", selected_boruta = "Boruta-selected")

# De-underscore and Title Case, preserving known acronyms.
.titlecase <- function(x) {
  y <- gsub("_", " ", x)
  y <- sub("^(.)", "\\U\\1", y, perl = TRUE)
  for (a in c("prs", "eau", "bmi", "hdl", "ldl", "alt", "ast", "alp", "ibd", "puj"))
    y <- gsub(paste0("\\b", a, "\\b"), toupper(a), y, ignore.case = TRUE)
  y
}
.lookup <- function(x, dict) {
  x <- as.character(x)
  out <- unname(dict[x])
  ifelse(is.na(out), .titlecase(x), out)
}
pretty_feature    <- function(x) .lookup(x, .FEATURE_LABELS)
pretty_model      <- function(x) .lookup(x, .MODEL_LABELS)
pretty_featureset <- function(x) .lookup(x, .FEATURESET_LABELS)
# "Model - feature set"; the model name alone when the label is empty or repeats it.
pretty_series <- function(model, label) {
  mm <- pretty_model(model); ll <- pretty_featureset(label)
  ifelse(is.na(label) | !nzchar(as.character(label)) | mm == ll, mm,
         paste0(mm, " - ", ll))
}

## ---- outcome / metric / scope labels --------------------------------------
# Outcome and metric codes -> readable labels for strips, axes and legends.
pretty_outcome <- function(x) {
  x <- as.character(x)
  ord <- c("1st", "2nd", "3rd", "4th")
  vapply(x, function(o) {
    if (is.na(o)) return(NA_character_)
    if (identical(o, "ag")) return("Recurrent event (all episodes)")
    if (identical(o, "ag_bin5y")) return(">=1 recurrence @5y")
    m <- regmatches(o, regexec("^from_event(Any|[0-9]+)_rec_def([0-9]+)$", o))[[1]]
    if (length(m) != 3L) return(.titlecase(o))
    ev <- if (identical(m[2], "Any")) "Any event" else {
      i <- suppressWarnings(as.integer(m[2])); paste0(ord[min(i, 4L)], " event") }
    k <- suppressWarnings(as.integer(m[3]))
    sprintf("%s | >=%d recurrence%s @5y", ev, k, if (k > 1) "s" else "")
  }, character(1), USE.NAMES = FALSE)
}

# Operating points, spelled out.
.MODE_LABELS <- c(youden = "Youden", balanced = "Youden",
                  rule_in = "Rule-in (>=90% specificity)",
                  rule_out = "Rule-out (>=90% sensitivity)")
.METRIC_STEMS <- c(Sens = "Sensitivity", Spec = "Specificity", PPV = "PPV",
                   NPV = "NPV", LRpos = "LR+", LRneg = "LR-",
                   BalancedAcc = "Balanced accuracy", MCC = "MCC",
                   NetBenefit = "Net benefit")
.METRIC_LABELS <- c(
  AUC = "AUC-ROC", Cindex_5y = "C-index (5 years)", Brier = "Brier score",
  Brier_skill = "Brier skill score",
  IBS = "Integrated Brier score", Avg_precision = "Average precision",
  Prevalence = "Prevalence", Calib_slope = "Calibration slope",
  Calib_intercept = "Calibration intercept")
pretty_metric <- function(x) {
  x <- as.character(x)
  vapply(x, function(m) {
    if (is.na(m)) return(NA_character_)
    if (m %in% names(.METRIC_LABELS)) return(unname(.METRIC_LABELS[m]))
    stem <- sub("_.*$", "", m); mode <- sub("^[A-Za-z]+_", "", m)
    if (stem %in% names(.METRIC_STEMS) && nzchar(mode) && mode != m)
      return(sprintf("%s - %s", unname(.METRIC_STEMS[stem]),
                     if (mode %in% names(.MODE_LABELS)) unname(.MODE_LABELS[mode]) else .titlecase(mode)))
    if (stem %in% names(.METRIC_STEMS)) return(unname(.METRIC_STEMS[stem]))
    .titlecase(m)
  }, character(1), USE.NAMES = FALSE)
}
pretty_mode <- function(x) .lookup(x, .MODE_LABELS)

.SCOPE_LABELS <- c(per_event = "per starting event", any_event = "any event (pooled)",
                   survival = "recurrent-event models", all = "all targets")
pretty_scope <- function(x) .lookup(x, .SCOPE_LABELS)

# Subgroup variables and their levels. sex is coded 1 = Male in ml_02.
.SUBGROUP_VARS <- c(sex = "Sex", age_band = "Age at first stone",
                    from_event = "Starting event (frame of reference)")
pretty_subgroup_var <- function(x) .lookup(x, .SUBGROUP_VARS)
pretty_subgroup_level <- function(variable, level) {
  variable <- as.character(variable); level <- as.character(level)
  out <- level
  ix <- variable == "sex"
  out[ix] <- ifelse(level[ix] %in% c("1", "1.0"), "Male",
             ifelse(level[ix] %in% c("0", "0.0"), "Female", level[ix]))
  iy <- variable == "from_event"
  out[iy] <- ifelse(grepl("^[0-9]+$", level[iy]),
                    paste0("From event ", level[iy]), level[iy])
  out <- gsub(">=", ">=", out); out <- gsub("<=", "<=", out)
  out
}
