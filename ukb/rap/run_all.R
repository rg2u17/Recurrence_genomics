#!/usr/bin/env Rscript
# Runs the UK Biobank recurrence pipeline on the RAP in order, each step in its own R process:
#   grid          01_prognostic_accuracy_grid_search.Rmd (sources the phenotype scripts):
#                 recurrence identification, EAU ascertainment at every stone, PWP / frailty / AUC
#   sensitivity   02_pwp_uncapped_sensitivity.R (capped vs uncapped EAU)
#   presentation  03_pwp_presentation_effect.R (presentation of a stone vs the next)
#   prs           04_prognostic_accuracy_with_prs.Rmd (PRS + EAU recurrent-event models)
# Later steps read files the grid step writes. Every script and file sits in the working directory;
# logs go to logs/.
# Run in that directory:  Rscript run_all.R            (every step)
#                         Rscript run_all.R prs        (one or more named steps)
STEPS <- c("grid", "sensitivity", "presentation", "prs")
args  <- commandArgs(TRUE)

run_step <- function(step) {
  t0 <- Sys.time()
  if (step == "grid") {
    rmarkdown::render("01_prognostic_accuracy_grid_search.Rmd", output_format = "html_document",
                      envir = globalenv(), quiet = FALSE)
  } else if (step == "sensitivity") {
    source("02_pwp_uncapped_sensitivity.R", echo = FALSE)
  } else if (step == "presentation") {
    source("03_pwp_presentation_effect.R", echo = FALSE)
  } else if (step == "prs") {
    rmarkdown::render("04_prognostic_accuracy_with_prs.Rmd", output_format = "html_document",
                      envir = globalenv(), quiet = FALSE)
  }
  message(sprintf("[%s] done in %s", step, format(round(difftime(Sys.time(), t0, units = "hours"), 2))))
}

# ---- child process: run exactly one step ----------------------------------------------
if (length(args) == 2 && args[1] == "--step") {
  run_step(args[2])
  quit(save = "no", status = 0)
}

# ---- parent: input checks, then one child process per step ----------------------------
steps <- if (length(args)) args else STEPS
bad <- setdiff(steps, STEPS)
if (length(bad)) stop("unknown step(s): ", paste(bad, collapse = ", "),
                      " -- choose from: ", paste(STEPS, collapse = ", "))
steps <- STEPS[STEPS %in% steps]                      # always in pipeline order

need <- c("diet_data_updated__participant.csv", "gp_data_gp_clinical.csv",
          "data_hesin.csv", "data_hesin_diag.csv", "data_hesin_critical.csv",
          "data_hesin_oper.csv", "icd10_upto196_participant.csv",
          "icd10_morethan196_participant.csv", "icd10_extra_participant.csv",
          "icd9_participant.csv", "biochem_participant.csv")
if ("prs" %in% steps)
  need <- c(need, "pheno_allsf_nsf.txt", "UMOD_collapsed_genotype.csv",
            "AoU_score.0.001.profile", "prs_ct_recurrence_selection_ukb.csv")
miss <- need[!file.exists(need)]
if (length(miss)) stop("input files not found in the working directory:\n  ", paste(miss, collapse = "\n  "))

if (!any(steps == "grid")) {
  handoff <- c("event_dates_long_ukb.csv", "transitions_long_ukb.csv",
               "dates_detailed_ukb.csv", "event_covariates_ukb.rds",
               "age_at_first_stone_df.rds", "pmhx_cleaned_1.rds")
  if (length(m <- handoff[!file.exists(handoff)]))
    stop("run the grid step first; missing: ", paste(m, collapse = ", "))
}
if (any(steps %in% c("grid", "prs")) && !rmarkdown::pandoc_available("1.12.3"))
  stop("pandoc not found. In RStudio it is bundled; from a terminal set RSTUDIO_PANDOC to ",
       "RStudio's pandoc folder, or install pandoc.")

log_dir <- "logs"
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
self <- normalizePath("run_all.R", mustWork = TRUE)
message("recurrence definition: ", Sys.getenv("RECURRENCE_DEFINITION", "original"),
        " | working directory: ", getwd())
for (s in steps) {
  log <- file.path(log_dir, sprintf("%s_%s.log", s, format(Sys.time(), "%Y%m%d_%H%M")))
  message(sprintf("%s  starting %s  (log: %s)", format(Sys.time(), "%H:%M"), s, log))
  rc <- system2(rscript, c(shQuote(self), "--step", s), stdout = log, stderr = log)
  if (rc != 0) stop(sprintf("step '%s' failed (exit %d) -- see %s", s, rc, log))
  message(sprintf("%s  finished %s", format(Sys.time(), "%H:%M"), s))
}
message("All steps done.")
