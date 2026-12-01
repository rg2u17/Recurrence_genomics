## make_prs_cutpoints.R: frozen UK Biobank PRS thresholds (Youden cut-points, deciles, quartiles) and
## the PRS_cont scale, written to <cfg$OUT_DIR>/models_slim/prs_cutpoints.csv for the external site.
## Reads 03_genetics.csv, 04_outcomes.csv and 06_best_prs.txt from cfg$CACHE_DIR. Sourced by
## slim_all_bundles(); can also be run alone: ML_SIDE_CONFIG=... Rscript R/make_prs_cutpoints.R
suppressPackageStartupMessages({library(data.table); library(dplyr); library(tibble)})
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
rd <- function(n) fread(file.path(cfg$CACHE_DIR, n)) |> as_tibble() |>
        mutate(participant_id = as.character(participant_id))
gen <- rd("03_genetics.csv"); out <- rd("04_outcomes.csv")

best_ukb <- sub("^train_ukb=", "",
                grep("^train_ukb=", readLines(file.path(cfg$CACHE_DIR,"06_best_prs.txt")), value=TRUE))
cat("best UKB PRS column:", best_ukb, "\n")

coh <- gen |> inner_join(select(out, participant_id, actual_k1), by="participant_id")
cpd <- coh |> filter(!is.na(actual_k1) & is.finite(.data[[best_ukb]]))
.cp <- function(dir) tryCatch(
  cutpointr::cutpointr(cpd, x = !!rlang::sym(best_ukb), class = actual_k1,
    pos_class = 1L, direction = dir, method = cutpointr::maximize_metric,
    metric = cutpointr::youden, silent = TRUE)$optimal_cutpoint,
  error = function(e) stats::median(cpd[[best_ukb]], na.rm = TRUE))
cp_ge <- .cp(">="); cp_le <- .cp("<=")
# PRS_cont reads higher = higher risk, so cp_ge is the risk direction; cp_le carries no signal.
# The bundles take PRS_cont only: none of the six flags is a model input.
pv <- gen[[best_ukb]]
q <- function(p) stats::quantile(pv, p, na.rm=TRUE, names=FALSE)

tb <- tibble(
  column = c("Optimal_cutpoint_ge","Optimal_cutpoint_le","Top_decile",
             "Bottom_decile","Top_quartile","Bottom_quartile"),
  rule   = c(">=", "<=", ">=", "<=", ">=", "<="),
  threshold = c(cp_ge, cp_le, q(0.90), q(0.10), q(0.75), q(0.25)),
  basis  = c("cutpointr Youden (UKB, actual_k1)","cutpointr Youden (UKB, actual_k1)",
             "UKB 90th pctile","UKB 10th pctile","UKB 75th pctile","UKB 25th pctile"))
print(as.data.frame(tb), digits=10)

cat("\nUKB PRS_cont distribution (for scale comparison against AoU):\n")
cat(sprintf("  n=%d mean=%.8g sd=%.8g min=%.8g max=%.8g\n",
    sum(is.finite(pv)), mean(pv,na.rm=TRUE), sd(pv,na.rm=TRUE),
    min(pv,na.rm=TRUE), max(pv,na.rm=TRUE)))
cat("  cutpointr n used:", nrow(cpd), " events:", sum(cpd$actual_k1==1, na.rm=TRUE), "\n")

meta <- tibble(column="PRS_cont", rule="continuous", threshold=NA_real_,
               basis=sprintf("NEGATED PLINK .profile SCORE (higher = higher risk), %s, p<%s, ~1662 SNPs; UKB mean=%.8g sd=%.8g",
                             best_ukb, sub("^PRS_p","",sub("_ukb$","",best_ukb)),
                             mean(pv,na.rm=TRUE), sd(pv,na.rm=TRUE)))
.pc_out <- file.path(if (exists("cfg") && !is.null(cfg$OUT_DIR)) cfg$OUT_DIR else "outputs",
                     "models_slim", "prs_cutpoints.csv")
fwrite(bind_rows(meta, tb), .pc_out)
cat("\nwrote", .pc_out, "\n")
