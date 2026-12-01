## run_eau_head_to_head_ukb.R: UK Biobank test split, every binary 5-year model (>=1 further stone,
## rec_def1) against EAU high risk on the same rows, for both recurrence definitions. Reads
## 11_predictions.rds and 07b_clean_dr.csv from each cache; writes aggregate tables to
## figures_adhoc/eau_head_to_head_ukb_{metrics,reclass}.csv.
##   Rscript R/run_eau_head_to_head_ukb.R   (from the ml/ working directory, after both definitions are run)
source("config.R")
source("R/ml_27_eau_head_to_head.R")
`%||%` <- function(a, b) if (is.null(a)) b else a
SETS <- c(ICDpair = "cache_icd_pair", Original = "cache_original")
ADHOC <- "figures_adhoc"
out_m <- list(); out_r <- list()
for (s in names(SETS)) {
  cd <- SETS[[s]]
  pr <- readRDS(file.path(cd, "11_predictions.rds"))
  pr <- pr[pr$kind == "binary" & grepl("_rec_def1$", pr$outcome) & pr$cohort == "UKB (MA PRS)", ]
  eau <- data.table::fread(file.path(cd, "07b_clean_dr.csv"), select = c("participant_id", "eau_high"))
  eau$participant_id <- as.character(eau$participant_id)
  pr <- merge(pr, eau, by = "participant_id")
  for (k in unique(pr$key)) {
    dk <- pr[pr$key == k, ]
    panels <- if (grepl("eventAny", k)) c("Any", sort(unique(dk$from_event))) else unique(dk$outcome)
    for (pn in panels) {
      d <- if (pn == "Any") dk else if (grepl("^from_event", pn)) dk else dk[dk$from_event == as.integer(pn), ]
      lab <- if (pn == "Any") "Any starting stone (pooled)" else
             sprintf("Stone %s", if (grepl("^from_event", pn)) sub("from_event([0-9]).*", "\\1", pn) else pn)
      r <- eau_head_to_head(data.frame(participant_id = d$participant_id, y = d$y, w = d$ipcw,
                                       eau = d$eau_high, pred = d$pred), B = 200L, min_cell = 10L)
      if (is.null(r)) next
      out_m[[length(out_m) + 1]] <- cbind(definition = s, panel = lab, key = k, r$metrics)
      out_r[[length(out_r) + 1]] <- cbind(definition = s, panel = lab, key = k, r$reclass)
      cat(s, lab, k, "\n")
    }
  }
}
dir.create(ADHOC, showWarnings = FALSE, recursive = TRUE)
data.table::fwrite(do.call(rbind, out_m), file.path(ADHOC, "eau_head_to_head_ukb_metrics.csv"))
data.table::fwrite(do.call(rbind, out_r), file.path(ADHOC, "eau_head_to_head_ukb_reclass.csv"))
