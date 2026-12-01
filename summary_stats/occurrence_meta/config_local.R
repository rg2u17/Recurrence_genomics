# Paths for occurrence_meta/: the shared summary_stats paths (../config.R) made absolute (relative paths are
# taken from summary_stats/, so every folder shares one KSD_WORK), plus tool locations.
# Source from this folder (source("config_local.R")); scripts then work inside DIR_META.
source(file.path("..", "config.R"))
.abs <- function(p) if (grepl("^(/|~)", p)) path.expand(p) else file.path(dirname(getwd()), p)
for (.v in c("KSD_WORK", grep("^DIR_", ls(), value = TRUE))) assign(.v, .abs(get(.v)))
OM_DIR <- getwd()                              # this folder: R/ helpers and reference/ tables
OM_REF <- file.path(dirname(OM_DIR), "reference")   # summary_stats/reference
MRMEGA <- Sys.getenv("MRMEGA", file.path(DIR_TOOLS, "mrmega_src", "MR-MEGA"))   # MR-MEGA v0.2 binary
PANDOC <- Sys.getenv("PANDOC", "pandoc")
dir.create(DIR_META, recursive = TRUE, showWarnings = FALSE)
