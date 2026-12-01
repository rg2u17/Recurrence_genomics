# Paths for prs_weights/: the shared summary_stats paths (../config.R) made absolute (relative paths are
# taken from summary_stats/, so every folder shares one KSD_WORK), plus tool locations.
# Source from this folder (source("config_local.R")).
source(file.path("..", "config.R"))
.abs <- function(p) if (grepl("^(/|~)", p)) path.expand(p) else file.path(dirname(getwd()), p)
for (.v in c("KSD_WORK", grep("^DIR_", ls(), value = TRUE))) assign(.v, .abs(get(.v)))
PLINK <- Sys.getenv("PLINK", file.path(DIR_TOOLS, "plink19", "plink"))   # PLINK 1.9
for (.d in c(DIR_PRS, DIR_CAO, DIR_RESOURCES)) dir.create(.d, recursive = TRUE, showWarnings = FALSE)
