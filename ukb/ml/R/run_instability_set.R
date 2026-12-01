## run_instability_set.R: every prediction-instability run for one recurrence definition:
##   1. the primary model pwp_gt_all_portable_prs_ag, bootstrap, B = cfg$INSTAB_B
##   2. the tree winners of stage 10a (rf / xgb / xgb_ag), oob, B = cfg$INSTAB_B
##   3. the other tree models shipped to All of Us (models_slim), oob, B = cfg$INSTAB_B_AOU
## Each model runs as its own R process via run_instability.R (resumable).
##   ML_SIDE_CONFIG=config_original.R Rscript R/run_instability_set.R   (from ukb/ml/)
source("config.R")
side <- Sys.getenv("ML_SIDE_CONFIG")
if (nzchar(side)) source(side)
`%||%` <- function(a, b) if (is.null(a)) b else a
source("R/ml_10_validation.R")

hm <- data.table::fread(file.path(cfg$CACHE_DIR, "10_holdout_metrics.csv"), data.table = FALSE)
winners <- pick_winners(hm)
win_keys <- winners$key[winners$model %in% c("rf", "xgb", "xgb_ag")]
slim <- file.path(cfg$OUT_DIR, "models_slim", "manifest_slim.csv")
if (!file.exists(slim)) stop("no ", slim, " -- build the slim bundles first")
aou_keys <- setdiff(subset(read.csv(slim), model %in% c("rf", "xgb", "xgb_ag"))$key, win_keys)

jobs <- rbind(
  data.frame(key = "pwp_gt_all_portable_prs_ag", B = cfg$INSTAB_B %||% 200L, method = "bootstrap"),
  if (length(win_keys)) data.frame(key = win_keys, B = cfg$INSTAB_B %||% 200L, method = "oob"),
  if (length(aou_keys)) data.frame(key = aou_keys, B = cfg$INSTAB_B_AOU %||% 100L, method = "oob"))
cat("instability on", cfg$CACHE_DIR, "--", nrow(jobs), "models\n"); print(jobs)

for (i in seq_len(nrow(jobs))) {
  j <- jobs[i, ]
  cat(sprintf("\n==== [%d/%d] %s (%s, B = %d) %s\n", i, nrow(jobs), j$key, j$method, j$B, format(Sys.time())))
  rc <- system2("Rscript", c("R/run_instability.R", j$key, j$B, j$method),
                env = if (nzchar(side)) paste0("ML_SIDE_CONFIG=", side) else character())
  cat(sprintf("==== %s exit=%d %s\n", j$key, rc, format(Sys.time())))
}
cat("\nall done", format(Sys.time()), "\n")
