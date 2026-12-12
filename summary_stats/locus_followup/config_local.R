# Paths for locus_followup/: the shared summary_stats paths (../../config.R), plus pandoc and the SPARE look-up.
# ../../config.R already makes a relative KSD_WORK absolute against locus_followup/ (the parent of the working folder),
# so the step below leaves it there: set KSD_WORK to an absolute path to share one KSD_WORK with the other folders.
# Source from a subfolder (umod/, slc30a10/, shared/): source("../config_local.R")
source(file.path("..", "..", "config.R"))
.abs <- function(p) if (grepl("^(/|~)", p)) path.expand(p) else file.path(dirname(dirname(getwd())), p)
for (.v in c("KSD_WORK", grep("^DIR_", ls(), value = TRUE))) assign(.v, .abs(get(.v)))
PANDOC <- Sys.getenv("PANDOC", "pandoc")                                    # pandoc, for the Word tables
SPARE_LOOKUP <- file.path(DIR_FIGURES, "gwas", "newma_occ_loci_in_recurrence.csv")   # summary_stats/reporting look-up
