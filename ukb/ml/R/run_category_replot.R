## run_category_replot.R: redraws the category-comparison figures from their saved CSVs (no
## refitting, no participant-level data): the UK Biobank pair in cfg$OUT_DIR and, if given, an
## All of Us results folder's aou_category_comparison{,_eur}*.csv.
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_category_replot.R [aou_results_dir]
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
source("R/ml_00_utils.R"); source("R/ml_11_figures.R"); source("R/ml_16_category_comparison.R")
suppressMessages(library(dplyr))
cc <- read.csv(file.path(cfg$OUT_DIR, "category_comparison_binary_k1.csv"))
category_comparison_plot(cc, recurrent_models = c("pwp_gt", "pwp_tt", "xgb_ag"))
category_comparison_plot(cc, file = "category_comparison_all_models.pdf")
cat("wrote", file.path(cfg$OUT_DIR, c("category_comparison.pdf", "category_comparison_all_models.pdf")), sep = "\n  ")

aou <- commandArgs(TRUE)[1]
if (!is.na(aou)) {
  source("R/ml_24_external_figures.R")
  # plain names (workspace) or exported names with the model set appended
  for (f in c(Sys.glob(file.path(aou, "aou_category_comparison.csv")),
              Sys.glob(file.path(aou, "aou_category_comparison_eur.csv")),
              Sys.glob(file.path(aou, "aou_category_comparison__*.csv")),
              Sys.glob(file.path(aou, "aou_category_comparison_eur__*.csv")))) {
    sfx <- if (grepl("_eur", basename(f))) "_eur" else ""
    p <- external_category_plot(read.csv(f),
                                cohort_note = if (nzchar(sfx)) "All of Us (EUR)" else "All of Us")
    out <- sub("[.]csv$", ".pdf", f)
    ggplot2::ggsave(out, p, width = 12.5, height = 8)
    cat("\n  ", out)
  }
  cat("\n")
}
