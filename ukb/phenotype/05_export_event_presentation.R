# Writes event_presentation_ukb.csv (intervention at every stone episode) without knitting the whole
# grid Rmd: runs its setup, load-data and identify-recurrence chunks, then its export block, reading
# the code out of the Rmd so there is no second copy. Participant-level output, in the working directory.
# Run in the grid step's working directory (grid Rmd, phenotype scripts, extracts): Rscript 05_export_event_presentation.R
rmd <- readLines("01_prognostic_accuracy_grid_search.Rmd")

chunk <- function(label) {
  s <- grep(sprintf("^```\\{r %s[,}]", label), rmd)
  if (length(s) != 1L) stop("chunk '", label, "' not found exactly once")
  e <- s + which(grepl("^```\\s*$", rmd[(s + 1):length(rmd)]))[1]
  rmd[(s + 1):(e - 1)]
}
for (lb in c("setup", "load-data", "identify-recurrence")) {
  cat("== running chunk", lb, "\n")
  eval(parse(text = chunk(lb)), envir = globalenv())
}

# The export block: from its `if (exists("episodes_long"))` to the closing brace
s <- grep('^if \\(exists\\("episodes_long"\\)\\) \\{', rmd)
s <- s[grepl("\\.pres_grp", rmd[s + 1])]
e <- grep("pipeline needs it for the intervention covariate", rmd)
if (length(s) != 1L || length(e) != 1L || e < s) stop("export block not found in the Rmd")
cat("== running the event_presentation export block\n")
eval(parse(text = rmd[s:(e + 1)]), envir = globalenv())

# Check against the event dates written by the grid knit
if (file.exists("event_dates_long_ukb.csv")) {
  edl <- read.csv("event_dates_long_ukb.csv")
  ep  <- read.csv("event_presentation_ukb.csv")
  m <- merge(edl, ep, by = c("participant_id", "event_num"), all = TRUE)
  cat(sprintf("\nvs event_dates_long_ukb.csv on disk: %d rows there, %d here, %d unmatched, %d date mismatches\n",
              nrow(edl), nrow(ep), sum(is.na(m$event_date.x) | is.na(m$event_date.y)),
              sum(m$event_date.x != m$event_date.y, na.rm = TRUE)))
}
