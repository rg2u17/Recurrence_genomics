## run_instability_plotdata.R: per-interval plot data for the instability figures
## (reporting/27_instability_models.R). Summarises the cached refits only; a key is skipped unless all
## B refits are cached (run_instability.R first). Writes, to cfg$CACHE_DIR (participant level, not shared):
##   26_instability_plotdata_<key>[_<method>].rds: $per, one row per held-out test interval (original risk,
##   2.5th/97.5th refit percentiles, MAPE, original tier, share of refits that move it); $long, original vs
##   refit risk for every test interval x refit; $B, $method, $n_zero (refit predictions <= 1e-6).
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_instability_plotdata.R [key[:method] ...]   (from ukb/ml/)
## Default keys: the three models of the main figures (first-stone and pooled logistic regression,
## PWP gap-time + PRS), bootstrap.
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:10,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_26_instability.R")
load_ml_packages()

args <- commandArgs(TRUE)
if (!length(args)) args <- c("glm_all_portable_from_event1_rec_def1:bootstrap",
                             "glm_all_portable_from_eventAny_rec_def1:bootstrap",
                             "pwp_gt_all_portable_prs_ag:bootstrap")
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))

for (a in args) {
  key <- sub(":.*$", "", a); meth <- if (grepl(":", a)) sub("^.*:", "", a) else "bootstrap"
  B   <- if (meth == "oob") length(list.files(file.path(.instab_dir(key), "oob"), "^b[0-9]+[.]rds$"))
         else cfg$INSTAB_B %||% 200L
  ## never start refits from here: summarise only when all B are cached
  have <- length(list.files(file.path(.instab_dir(key), meth), "^b[0-9]+[.]rds$"))
  if (have < B || B < 20) { cat("SKIP", key, ":", have, "of", B, "refits cached\n"); next }
  pi  <- prediction_instability(registry, clean_df, ag_df, key = key, B = B, method = meth)
  if (is.null(pi$R)) { cat("SKIP", key, ": refits not finished\n"); next }
  te <- which(pi$split == "test")
  r0 <- pi$orig$risk[te]; R <- pi$R[te, , drop = FALSE]; Tm <- pi$T[te, , drop = FALSE]
  q  <- t(apply(R, 1, stats::quantile, c(.025, .975), na.rm = TRUE))
  per <- tibble::tibble(r0 = r0, lo = q[, 1], hi = q[, 2],
                        mape = rowMeans(abs(R - r0), na.rm = TRUE),
                        tier0 = pi$orig$tier[te],
                        moved = rowMeans(Tm != pi$orig$tier[te], na.rm = TRUE),
                        n_models = rowSums(!is.na(R)))
  ok <- !is.na(R)
  long <- tibble::tibble(r0 = rep(r0, ncol(R))[ok], r = R[ok])
  tag <- if (meth == "bootstrap") key else paste0(key, "_", meth)
  out <- list(key = key, method = meth, B = pi$B, per = per, long = long,
              n_zero = sum(R <= 1e-6, na.rm = TRUE), n_pred = sum(ok))
  saveRDS(out, file.path(cfg$CACHE_DIR, sprintf("26_instability_plotdata_%s.rds", tag)))
  cat(sprintf("%s [%s]: B = %d, test intervals = %d, MAPE = %.4f, moved > 20%% = %.1f%%, zero preds = %d of %d\n",
              key, meth, pi$B, length(te), mean(per$mape), 100 * mean(per$moved > 0.2, na.rm = TRUE),
              out$n_zero, out$n_pred))
}
