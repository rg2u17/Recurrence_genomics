## config.R: settings shared by both recurrence definitions of the ML pipeline.
## Sourced first by the pipeline Rmd and every runner (run from a copy of ukb/ml/). The definition-specific
## settings (hand-off folder, cache/output folders, instability, PRS threshold) are in
## config_original.R and config_icd_pair.R, named by the ML_SIDE_CONFIG environment variable.

cfg <- list(

  ## ---- UK Biobank extracts (working directory) ----
  RAW_DIET    = "diet_data_updated__participant.csv",
  RAW_FLUID   = "fluid_table.csv",
  RAW_FLUIDX  = "extra_fluid_participant.csv",
  RAW_BIOCHEM = "biochem_participant.csv",
  RAW_BLOODS  = "additional_bloods_participant.csv",
  # Year/month of birth and age at recruitment, which date the assessment visit (ml_04b)
  RAW_PARTICIPANT = "diet_data_updated__participant.csv",
  RAW_DEATH   = "diet_data_updated__death.csv",

  # PRS profiles (PLINK --score output) in the working directory.
  # The model is trained on the meta-analysis-discovered score; the held-out test set is also
  # scored with the All of Us-discovered score as a portability check (both scored in UKB).
  PRS_PREFIX_UKB = "MA_score.",    # training/CV PRS (meta-analysis-discovered)
  PRS_PREFIX_AOU = "AoU_score.",   # nested test PRS (All of Us-discovered)
  # Profiles negated on loading (ml_03), so that a higher score means higher genetic risk.
  PRS_NEGATE_PREFIXES = c("MA_score."),
  # Recurrent-event GWAS PRS: used only when REC_score.<thr>.profile files are present.
  PRS_PREFIX_REC = "REC_score.",
  PRS_THRESHOLDS_REC = c("0.001", "0.05", "0.1", "0.5"),
  USE_REC_PRS    = TRUE,           # FALSE = ignore even if profiles are present
  # Each discovery source was scored at its own p-value thresholds.
  PRS_THRESHOLDS_UKB = c("0.001", "0.05", "0.1", "0.3"),
  PRS_THRESHOLDS_AOU = c("0.001", "0.05", "0.1", "0.2"),
  PRS_THRESHOLDS = c("0.001", "0.05", "0.1"),   # shared subset
  # Stone-former phenotype file: copied by bootstrap_inputs() only; no stage reads it.
  SF_NSF_PATH    = "pheno_allsf_nsf.txt",

  INPUT_MODE   = "external",                # not read by any stage

  ## ---- run configuration ----
  SEED          = 42L,
  FOLLOW_UP_YRS = 5,
  ## ---- time zero + censoring (ml_04b_timing_censoring.R) ----
  # Bloods/anthropometrics count only if measured on or before the stone event a prediction
  # starts from: "pre_t0" (later -> missing, imputed), "incident_only" (sensitivity: drop rows
  # whose stone precedes the visit), "all" (no timing rule).
  PREDICTOR_TIMING = "pre_t0",
  # Death: "censor" (follow-up ends at death), "competing" (death before the k-th event is an
  # observed non-event), "ignore".
  DEATH_HANDLING   = "censor",
  IPCW_MAX         = 20,                 # cap on inverse-probability-of-censoring weights
  # X-axis cap for every time-axis figure (KM, MCF); coord_cartesian() zooms without dropping rows.
  PLOT_MAX_YEARS = 10,
  K_FOLDS       = 5L,
  # ml_14 extra validation
  TD_AUC_TIMES        = c(1, 2, 5, 10),   # horizons for time-dependent AUC
  SUBGROUP_VARS       = c("sex", "age_band"),
  SUBGROUP_MIN_N      = 50L,              # below this a subgroup metric is suppressed
  SUBGROUP_MIN_EVENTS = 10L,
  # nested CV (ml_13): inner tuning folds, scope, and models too costly to nest
  NESTED_INNER_K   = 3L,
  NESTED_SCOPE     = "winners",          # "winners" | "all"
  NESTED_SKIP_MODELS = c("deephit", "deepsurv"),
  CPIU_WIDTH_YEARS = 0.5,                # counting-process unit width (ml_09)
  INNER_K       = 3L,
  # 4-way participant-blocked split (70:10:10:10): training fits and inner-CV tuning; the
  # calibration set fits Platt scaling; the validation set selects winners and derives
  # operating-point thresholds; the test set is for final reporting only.
  CALIB_FRAC    = 0.10,
  VALID_FRAC    = 0.10,
  TEST_FRAC     = 0.10,                   # training = 1 - (CALIB + VALID + TEST) = 0.70
  # MICE: m imputed datasets, maxit chained-equation iterations.
  MICE_M        = 5L,
  MICE_MAXIT    = 2L,
  PLATT_CALIBRATE = TRUE,                 # Platt logistic recalibration (binary models)
  RULEIN_MIN_SPEC = 0.90,                 # rule-in operating point: maximise Youden s.t. spec >= this
  RULEOUT_MIN_SENS = 0.90,                # rule-out operating point: maximise Youden s.t. sens >= this
  B_BOOT        = 500L,
  # Individual prediction instability (ml_26): resamples of the complete development
  # procedure, >= 200 (Riley & Collins 2023). Each refit is cached in
  # <cfg$CACHE_DIR>/26_instability/<key>/.
  RUN_INSTABILITY = TRUE,
  INSTAB_B      = 200L,
  INSTAB_B_AOU  = 100L,                  # tree models shipped to All of Us only (not the winners)
  PRIMARY_DICH  = "Top_quartile",       # comparator classifier only: the PRS is a continuous predictor
  PRIMARY_BIN_K = 1L,                    # binary target for the feature-group ablation
  STARTING_POINTS = 1:4,                 # per-event grid: starting event (1st-4th); each
                                         # binary target = >=k subsequent events from sp @5y
  RUN_ANY_EVENT   = TRUE,                # also build a pooled "any-event" binary target
                                         # (one row per participant x transition reached)
  # Comparator classifiers shown alongside the models (decision curves and benchmark
  # forests): EAU high risk alone, and EAU plus recurrent disease at >= 2 episodes.
  SHORT_TIME_MONTHS  = integer(0),       # EAU + short-time risk: high if prior gap <= X months
  RECURRENT_DISEASE_K = 2L,              # EAU + recurrent-disease: high if from_event_num >= k
  NTHREAD       = max(1L, parallel::detectCores() - 1L),
  USE_CACHE     = TRUE,                  # short-circuit stages from the cached CSVs
  REFRESH_CACHE = FALSE,                 # TRUE -> recompute and overwrite caches
  GC_EACH_CELL  = TRUE,
  VERBOSE       = TRUE,
  RUN_DL        = TRUE,                  # DeepHit/DeepSurv (set FALSE if pycox is unavailable)
  SMOKE_TEST    = FALSE,                 # TRUE -> tiny folds/grids/bootstrap for a dry run

  ## ---- dimensionality reduction ----
  DR_ENABLE        = TRUE,               # build UMAP/filter feature sets + DR factorial arm
  DR_UMAP_K_GLOBAL = 10L,                # UMAP dims for the global embedding
  DR_UMAP_K_BLOCK  = 3L,                 # UMAP dims per block (serum/diet/genetics)
  DR_CORR_CUTOFF   = 0.90,               # |r| above which one of a pair is dropped
  DR_TRAIN_ONLY    = FALSE,              # TRUE -> fit unsupervised DR on training rows only
  DR_SELECTION     = c("lasso", "boruta")# supervised selection methods to run
)

if (isTRUE(cfg$SMOKE_TEST)) {
  cfg$K_FOLDS <- 2L; cfg$INNER_K <- 2L; cfg$B_BOOT <- 20L
  cfg$STARTING_POINTS <- 1:2          # dry-run only the first two starting points
}
