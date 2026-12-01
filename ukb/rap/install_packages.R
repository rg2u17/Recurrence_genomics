# Installs every CRAN package used by ukb/phenotype and ukb/recurrence_models. Run once per RAP instance:
#   Rscript install_packages.R
pkgs <- c("anytime", "cowplot", "coxme", "cutpointr", "data.table", "dcurves", "dplyr", "forcats",
          "ggplot2", "gridExtra", "gt", "gtExtras", "gtable", "gtsummary", "janitor", "kableExtra",
          "knitr", "lmtest", "lubridate", "patchwork", "pROC", "purrr", "rlang", "rmarkdown", "rmda",
          "sandwich", "scales", "stringr", "survival", "survminer", "tibble", "tidyr", "tidyverse",
          "timeROC", "vctrs")
todo <- setdiff(pkgs, rownames(installed.packages()))
if (length(todo)) install.packages(todo, repos = "https://cloud.r-project.org", Ncpus = 4)
still <- setdiff(pkgs, rownames(installed.packages()))
if (length(still)) warning("not installed: ", paste(still, collapse = ", ")) else message("all packages present")
