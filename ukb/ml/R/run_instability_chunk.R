## run_instability_chunk.R: a range of instability refits for one key, to run in parallel with
## other chunks (non-overlapping ranges). Each refit is seeded by its index (set.seed(SEED + b)),
## so chunked results equal a sequential run. Writes refits only; run_instability.R summarises.
##   ML_SIDE_CONFIG=config_original.R Rscript R/run_instability_chunk.R key b_from b_to [method]
## INSTAB_NTHREAD caps xgboost / ranger threads per worker (default 2).
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
nt <- as.integer(Sys.getenv("INSTAB_NTHREAD", "2"))
cfg$NTHREAD <- nt; options(ranger.num.threads = nt)
for (f in sprintf("R/ml_%02d_%s.R", 0:10,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_26_instability.R")
load_ml_packages()
cfg$NTHREAD <- nt; options(ranger.num.threads = nt)
args <- commandArgs(TRUE)
key <- args[1]; b0 <- as.integer(args[2]); b1 <- as.integer(args[3])
meth <- if (length(args) >= 4) args[4] else "oob"
hold <- file.path(cfg$CACHE_DIR, "26_instability_hold.txt")
if (file.exists(hold) && key %in% trimws(readLines(hold))) { cat("HELD:", key, "\n"); quit(save = "no") }
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
invisible(prediction_instability(registry, clean_df, ag_df, key = key, B = b1, method = meth,
                                 b_subset = b0:b1))
cat(sprintf("CHUNK DONE %s b%03d-b%03d\n", key, b0, b1))
