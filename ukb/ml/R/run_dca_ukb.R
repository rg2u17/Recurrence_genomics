## run_dca_ukb.R: every UK Biobank decision curve with the EAU comparators and the best 2-3
## models, from the finished caches. Refits nothing: binary cells are rescored on their test split.
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_dca_ukb.R   (from ukb/ml/)
## Writes to cfg$OUT_DIR: dca_per_event.*, dca_any_event.* (+ _model_rank.csv), pwp_dca.* (test
## split), two_vs_one_cut_dca.pdf; and 25_two_vs_one_cut_dca.csv to cfg$CACHE_DIR.
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_15_pwp_reporting.R"); source("R/ml_27_dca.R")
load_ml_packages()
cfg$RUN_DL <- FALSE                                   # DCA uses binary + PWP cells only
cat("cache:", cfg$CACHE_DIR, "| outputs:", cfg$OUT_DIR, "\n")

rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))

# only the cells dca_panels() draws: comprehensive binary models, rec_def1 per event and
# the pooled any-event targets
keep <- names(registry)[vapply(registry, function(e) !is.null(e) &&
          e$label %in% c("all_portable", "all_portable_prs") &&
          grepl("^from_event([0-9]+_rec_def1|Any_rec_def[0-9]+)$", e$outcome), logical(1))]
cat("rescoring", length(keep), "binary cells on their test split\n")
# collect_predictions() always saves cfg$CACHE_DIR/11_predictions.rds; keep the full
# pipeline copy and put it back, so this subset never replaces it
.pf <- file.path(cfg$CACHE_DIR, "11_predictions.rds"); .bk <- paste0(.pf, ".keep_dca")
if (file.exists(.pf)) file.copy(.pf, .bk, overwrite = TRUE)
preds <- collect_predictions(registry[keep], clean_df, ag_df)
if (file.exists(.bk)) { file.copy(.bk, .pf, overwrite = TRUE); unlink(.bk) }
dca_panels(preds, clean_df, scope = "per_event")
dca_panels(preds, clean_df, scope = "any_event")
pwp_dca_test(registry, clean_df, ag_df)
two_cut_dca_refresh(registry, clean_df, ag_df)
cat("done:", cfg$OUT_DIR, "\n")
