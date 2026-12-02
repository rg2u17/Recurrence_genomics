# Shared set-up for the GWAS figure and table scripts: paths, cached scan readers and gene labels for lead tables.
# Thresholds, palettes, distance clumping, gene annotation (Ensembl v86) and label layout come from ../R/gwas_core.R.
# Inputs: the All of Us scans in DIR_AOU_GWAS, the UK Biobank scan in DIR_UKB_GWAS. Sourced by fig02_*.R, fig03_*.R
# and the table_*.R GWAS scripts; run those from summary_stats/reporting/.
source("../config.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

AOU_DIR  <- DIR_AOU_GWAS
CACHE    <- file.path(AOU_DIR, "mirror_manhattan")      # collated_*.rds live here
UKB_FILE <- file.path(DIR_UKB_GWAS, "plink_wgs_ksd_no_ksd_gwas.txt")
NEWMA_DIR <- DIR_META                                   # occurrence meta-analysis working directory
FUMA_DIR <- DIR_FUMA                                    # FUMA SNP2GENE job folders
OUT      <- file.path(DIR_FIGURES, "gwas")
if (!exists("REF_DIR")) REF_DIR <- "../reference"       # look-up tables shipped in summary_stats/reference
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)
source("../R/gwas_core.R")                              # thresholds, palettes, clumping, gene annotation

# Change READER_VERSION whenever a reader's output changes: caches written by an older reader are then rebuilt
# rather than read as current. PLOT_VERSION does the same for cached figures.
READER_VERSION <- "2026-10-16b"
PLOT_VERSION   <- "2026-10-16"

HL_COL      <- "#d7191c"
AOU_KSD_ANC   <- c("AFR", "AMR", "EAS", "EUR", "MID", "SAS")
AOU_SPARE_ANC <- c("AFR", "AMR", "EAS", "EUR")   # MID/SAS: < 50 recurrences, no null model fitted

fmt_p <- function(p, digits = 1) formatC(p, format = "e", digits = digits)

# ---- Readers ----
# Every expensive source is parsed once and cached as .rds together with the reader version, the build time and the
# reader's diagnostics. A cache is rebuilt when READER_VERSION changes or when any source file is newer than it, so a
# replaced GWAS file is never read silently from a stale cache.
CACHE_DIAG <- list()
.cache <- function(tag, fn, src, dir = CACHE, version = READER_VERSION) {
  src <- src[file.exists(src)]
  if (!length(src)) return(NULL)
  f <- file.path(dir, sprintf("collated_%s.rds", tag))
  if (file.exists(f)) {
    obj <- readRDS(f)
    why <- if (inherits(obj, "data.frame") || !identical(obj$version, version)) "reader changed"
           else if (any(file.mtime(src) > obj$built)) "source newer than cache"
           else NA_character_
    if (is.na(why)) {
      CACHE_DIAG[[tag]] <<- obj$diag
      message("  cache hit: ", basename(f))
      return(obj$data)
    }
    message("  rebuilding ", basename(f), ": ", why)
  }
  built <- Sys.time()
  x <- fn(src)
  # Sources exist, so an empty result is a reader fault (e.g. a renamed column), not a missing scan -- stop rather
  # than let the scan vanish.
  if (is.null(x) || !nrow(x$data))
    stop(tag, ": reader returned 0 rows from ", length(src), " existing source file(s)")
  saveRDS(list(data = x$data, diag = x$diag, version = version, built = built), f)
  CACHE_DIAG[[tag]] <<- x$diag
  x$data
}

# Allele key: REF>ALT, in that order. Orientation matters for indels: at a repeat, T>TAC (an insertion) and TAC>T
# (a deletion) carry the same two alleles but are different variants. Every key is built from GRCh38 REF/ALT, so
# REF>ALT identifies the same variant across files -- whichever allele each calls the effect allele -- and keeps
# apart the records of a split multi-allelic site.
.al <- function(ref, alt) paste(toupper(ref), toupper(alt), sep = ">")
# Orientation-free form, only for sources that sort their alleles (FUMA's uniqID).
.al_sorted <- function(al) {
  a <- tstrsplit(al, ">", fixed = TRUE)
  paste(pmin(a[[1]], a[[2]]), pmax(a[[1]], a[[2]]), sep = "/")
}

# Last step of every reader. p = 0 is a p-value that underflowed double precision -- the strongest associations in
# the file -- so it is clamped to the smallest positive double and counted, never dropped.
.finish <- function(z, diag = list()) {
  n_read <- nrow(z)
  z <- z[CHR %in% CHROMS & !is.na(BP) & !is.na(P) & P >= 0 & P <= 1]
  n_zero <- z[P == 0, .N]
  if (n_zero) z[P == 0, P := .Machine$double.xmin]
  list(data = z, diag = c(diag, list(rows_read = n_read, rows_kept = nrow(z),
                                     p_zero_clamped = n_zero)))
}

.chr_files <- function(stem) { f <- paste0(stem, ".gz"); ifelse(file.exists(f), f, stem) }

read_spare_anc <- function(anc) .cache(sprintf("spare_%s", anc),
  src = .chr_files(file.path(AOU_DIR, paste0(anc, "_SPARE"), sprintf("spare_chr%d.txt", CHROMS))),
  fn = function(src) {
    used <- character(0)
    z <- rbindlist(lapply(src, function(f) {
      z  <- fread(f, showProgress = FALSE)
      pc <- intersect(c("pSPA", "pMG"), names(z))[1]
      if (is.na(pc)) stop("no pSPA or pMG column in ", f)
      used <<- union(used, pc)
      id <- tstrsplit(z$SNP, ":", fixed = TRUE)            # chr:pos:REF:ALT
      data.table(CHR = as.integer(z$Chr), BP = as.integer(z$BP), AL = .al(id[[3]], id[[4]]),
                 P = suppressWarnings(as.numeric(z[[pc]])))
    }))
    .finish(z, list(p_column = paste(used, collapse = "/")))
  })

# All of Us metas, built from the workbench GWAS (summary_stats/recurrence_gwas/): occurrence MR-MEGA, the pooled
# SPARE scan (the recurrence meta, primary) and the SPARE MR-MEGA (sensitivity). Every file carries beta / eaf on ALT
# (SPARE's own effect is on REF and is flipped after an allele-frequency check).
AOU_META_SRC <- c(ksd          = file.path(AOU_DIR, "ksd_mrmega_sumstats.txt.gz"),
                  spare_pooled = file.path(AOU_DIR, "spare_method_compare", "spare_pooled_sumstats.txt.gz"),
                  spare_mrmega = file.path(AOU_DIR, "spare_mrmega_sumstats.txt.gz"))
read_meta <- function(which) .cache(sprintf("meta_%s", which),
  src = AOU_META_SRC[[which]],
  fn = function(src) {
    z <- fread(src, select = c("chromosome", "position", "ref", "alt", "p", "beta", "eaf"),
               showProgress = FALSE)
    ea <- z$alt
    .finish(data.table(CHR = as.integer(z$chromosome), BP = as.integer(z$position),
                       AL = .al(z$ref, z$alt), P = suppressWarnings(as.numeric(z$p)),
                       EA = toupper(ea), BETA = as.numeric(z$beta), EAF = as.numeric(z$eaf)))
  })

# UK Biobank: PLINK2 --glm, ~8 GB, only the needed columns read. A1 is the effect allele but is not reliably ALT, so
# it is carried as EA in its own right.
read_ukb <- function() .cache("ukb_ksd_EUR", src = UKB_FILE, version = paste0(READER_VERSION, "-ukbid"),
                              fn = function(src) {
  hdr  <- names(fread(src, nrows = 0))
  # This file's header reads X.CHROM: it was written by R, which renames #CHROM.
  want <- c("#CHROM", "X.CHROM", "CHROM", "POS", "ID", "REF", "ALT", "A1", "A1_FREQ",
            "TEST", "OBS_CT", "OR", "P", "ERRCODE")
  z <- fread(src, select = intersect(want, hdr), showProgress = FALSE)
  setnames(z, sub("^(#|X[.])", "", names(z)))
  stopifnot(c("CHROM", "POS", "ID", "REF", "ALT", "A1", "P") %in% names(z))
  if ("TEST" %in% names(z)) z <- z[TEST == "ADD"]
  n_err <- 0L
  if ("ERRCODE" %in% names(z)) {
    n_err <- z[!ERRCODE %in% c(".", ""), .N]
    z <- z[ERRCODE %in% c(".", "")]
  }
  or <- suppressWarnings(as.numeric(z$OR))
  id <- tstrsplit(z$ID, ":", fixed = TRUE)
  .finish(data.table(SNP = z$ID, CHR = suppressWarnings(as.integer(sub("^chr", "", z$CHROM))),
                     # REF/ALT from the ID (chr:pos:REF:ALT): this file's REF and ALT
                     # columns are reversed relative to its IDs and to GRCh38.
                     BP = as.integer(z$POS), AL = .al(id[[3]], id[[4]]),
                     P = suppressWarnings(as.numeric(z$P)), EA = toupper(z$A1),
                     A1_FREQ = as.numeric(z$A1_FREQ), OR = or,
                     BETA = suppressWarnings(log(or)), OBS_CT = as.integer(z$OBS_CT)),
          list(failed_fits_removed = n_err))
})

# ---- Helpers ----
# Adds nearest_gene (each lead's own), locus and label (drawn) to a table of leads. Leads with no gene within 500 kb
# get chr:position; the chr16 lead is UMOD throughout. group (optional, one value per lead, e.g. the FUMA locus):
# leads in the same group share one label, the nearest gene of the group's strongest lead (column p); the MHC group
# is labelled MHC. A relabel row for any lead relabels its whole group.
.gene_labels <- function(d, tag, group = NULL, p = "P") {
  g <- copy(d)[, gene := mapply(.nearest, CHR, BP)]
  g[, label := fifelse(is.na(gene), sprintf("chr%d:%.1fM", CHR, BP / 1e6), gene)]
  g[CHR == CHR16$CHR & abs(BP - CHR16$BP) < LOCUS_KB * 1000, label := "UMOD"]
  g[, nearest_gene := label]
  g[, locus := if (is.null(group)) NA_character_ else as.character(group)]
  g[is.na(locus), locus := paste0("lead_", .I)]                 # ungrouped: its own group
  g[, label := label[which.min(get(p))], by = locus][locus == "MHC", label := "MHC"]
  if (file.exists(RELABEL_FILE)) {
    rl <- fread(RELABEL_FILE, colClasses = list(integer = c("CHR", "BP"), character = "label"))
    g[rl, on = .(CHR, BP), relabel := i.label]
    g[, label := if (any(!is.na(relabel))) relabel[!is.na(relabel)][1] else label, by = locus]
    cat(sprintf("\n%s: %d of %d relabel rows match a lead in this set.\n",
                tag, sum(!is.na(g$relabel)), nrow(rl)))
    g[, relabel := NULL]
  }
  g[grepl("^lead_", locus), locus := NA_character_]
  g[, gene := NULL][]
}
