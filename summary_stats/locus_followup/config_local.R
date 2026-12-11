# Paths for locus_followup/: the shared summary_stats paths (../../config.R) made absolute (relative paths are
# taken from summary_stats/, so every folder shares one KSD_WORK).
# Source from a subfolder (umod/, slc30a10/, shared/): source("../config_local.R")
source(file.path("..", "..", "config.R"))
.abs <- function(p) if (grepl("^(/|~)", p)) path.expand(p) else file.path(dirname(dirname(getwd())), p)
for (.v in c("KSD_WORK", grep("^DIR_", ls(), value = TRUE))) assign(.v, .abs(get(.v)))
PANDOC <- Sys.getenv("PANDOC", "pandoc")                                    # pandoc, for the Word tables
SPARE_LOOKUP <- file.path(DIR_FIGURES, "gwas", "newma_occ_loci_in_recurrence.csv")   # summary_stats/reporting look-up
