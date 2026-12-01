## run_instability.R: individual prediction instability (ml_26_instability.R) for one model on the
## finished caches. Resumable: each refit is cached in <cfg$CACHE_DIR>/26_instability/<key>/.
##   ML_SIDE_CONFIG=config_original.R Rscript R/run_instability.R [key] [B] [method]   (from ukb/ml/)
## method = bootstrap (regression cells, default) | oob (RF / XGBoost cells). Writes the
## 26_instability_*_<key>*.csv summaries to cfg$CACHE_DIR and instability_<key>*.pdf to cfg$OUT_DIR.
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
cat("instability on", cfg$CACHE_DIR, "\n")
for (f in sprintf("R/ml_%02d_%s.R", 0:10,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_26_instability.R")
load_ml_packages()

args <- commandArgs(TRUE)
key  <- if (length(args) >= 1) args[1] else "pwp_gt_all_portable_prs_ag"   # the primary model
B    <- if (length(args) >= 2) as.integer(args[2]) else (cfg$INSTAB_B %||% 200L)
meth <- if (length(args) >= 3) args[3] else "bootstrap"
# A key listed in <CACHE_DIR>/26_instability_hold.txt is skipped (exit 0), so refits are never
# run against an original fit that is being replaced.
hold <- file.path(cfg$CACHE_DIR, "26_instability_hold.txt")
if (file.exists(hold) && key %in% trimws(readLines(hold))) {
  cat("HELD:", key, "is listed in", hold, "-- skipped\n"); quit(save = "no")
}

rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))

pi <- prediction_instability(registry, clean_df, ag_df, key = key, B = B, method = meth)
if (is.null(pi$R)) {
  cat(sprintf("\n%s [%s]: %d refit(s) cached; minutes per refit: %s\n", key, meth, pi$B,
              paste(round(pi$minutes, 1), collapse = ", ")))
  quit(save = "no")
}
s  <- instability_summary(pi)
instability_plots(pi, s)
print(as.data.frame(s$overall)); print(as.data.frame(s$by_tier)); print(as.data.frame(s$cuts))
if (!is.null(s$coefs)) print(as.data.frame(dplyr::filter(s$coefs, term == "PRS_cont")))
if (!is.null(s$hp)) print(as.data.frame(s$hp))
cat("\nwrote", file.path(cfg$CACHE_DIR, sprintf("26_instability_*_%s*.csv", key)), "and",
    file.path(cfg$OUT_DIR, sprintf("instability_%s*.pdf", key)), "\n")
