# Shared set-up for the GWAS figure and table scripts: paths, thresholds, palettes, cached scan readers, distance
# clumping and gene annotation (Ensembl v86). Inputs: the All of Us scans in DIR_AOU_GWAS, the UK Biobank scan in
# DIR_UKB_GWAS. Sourced by fig02_*.R, fig03_*.R and the table_*.R GWAS scripts; run those from summary_stats/reporting/.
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

CHROMS      <- 1:22
P_SIG       <- 5e-8      # genome-wide significant
P_SUGG      <- 1e-5      # suggestive
LOCUS_KB    <- 250       # half-window for clumping and cross-biobank lookup

# Change READER_VERSION whenever a reader's output changes: caches written by an older reader are then rebuilt
# rather than read as current. PLOT_VERSION does the same for cached figures.
READER_VERSION <- "2026-10-16b"
PLOT_VERSION   <- "2026-10-16"

# Gene annotation (EnsDb.Hsapiens.v86) for the suggestive-loci table and gene labels
have_genes <- requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE) &&
              requireNamespace("ensembldb", quietly = TRUE)
if (!have_genes) message("EnsDb.Hsapiens.v86 absent -- gene annotation omitted")
# Chromosome shading, keyed to the data source so a panel is identifiable at a glance. Each pair alternates across
# chromosomes in the usual way.
PAL <- list(
  AoU  = c("#1a1a1a", "#c0392b"),   # black / red
  UKB  = c("#1f4e79", "#2e8b57"),   # navy / sea green
  META = c("#5e3c99", "#e66101"),   # purple / orange  (UKB + AoU combined)
  NEWMA = c("#3b3b98", "#b8860b"),  # indigo / dark gold (13-cohort primary meta)
  # recurrence half of a Miami plot: teal / cyan, clear of the meta's purple / orange and of UKB's navy / green
  REC  = c("#006d77", "#4cb8c4"))   # dark teal / light cyan
HL_COL      <- "#d7191c"
# The replicated chr16 lead variant
CHR16 <- list(CHR = 16L, BP = 20381010L, AL = "G>A", rsid = "rs77924615")

AOU_KSD_ANC   <- c("AFR", "AMR", "EAS", "EUR", "MID", "SAS")
AOU_SPARE_ANC <- c("AFR", "AMR", "EAS", "EUR")   # MID/SAS: < 50 recurrences, no null model fitted

fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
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
# lambda on every variant in the scan.
lambda_gc <- function(p) median(qchisq(p, df = 1, lower.tail = FALSE)) / qchisq(0.5, 1)

# Distance clumping, not LD: "independent" means +/- LOCUS_KB apart. This splits long-range LD blocks (the MHC
# especially) and merges genuinely distinct nearby signals.
clump <- function(d, p_thresh = P_SIG, kb = LOCUS_KB) {
  s <- d[P < p_thresh][order(P)]
  if (!nrow(s)) return(s[0])
  keep <- logical(nrow(s)); lc <- integer(0); lp <- numeric(0)
  for (i in seq_len(nrow(s))) {
    if (!length(which(lc == s$CHR[i] & abs(lp - s$BP[i]) < kb*1000))) {
      keep[i] <- TRUE; lc <- c(lc, s$CHR[i]); lp <- c(lp, s$BP[i])
    }
  }
  s[keep]
}

# Cached figures and files. Each output is regenerated only when its key -- code version, thresholds, palette and a
# fingerprint of the data -- differs from the key stored beside it, so an unchanged scan is not redrawn every run.
.fp <- function(d) sprintf("%d|%.17g|%.17g|%.17g", nrow(d), sum(as.numeric(d$BP)), sum(d$P), min(d$P))
.is_current <- function(f, key) {
  k <- paste0(f[1], ".key")
  all(file.exists(f)) && file.exists(k) && identical(readLines(k, warn = FALSE), key)
}
.stamp <- function(f, key) writeLines(key, paste0(f[1], ".key"))

# All protein-coding genes overlapping [lo, hi], nearest to the lead first.
genes_window <- function(chr, lo, hi, lead) {
  if (!have_genes) return(character(0))
  r <- tryCatch(as.data.table(as.data.frame(ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
         filter = ~ seq_name == as.character(chr) & gene_start < hi & gene_end > lo))),
       error = function(e) NULL)
  if (is.null(r) || !nrow(r)) return(character(0))
  r <- r[gene_biotype == "protein_coding" & !is.na(symbol) & symbol != ""]
  r[, dist := pmax(0, start - lead, lead - end)]
  unique(r[order(dist)]$symbol)
}
# Nearest protein-coding gene to a lead (+/- 500 kb; Ensembl v86), for gene-labelled plots.
.nearest <- function(chr, bp) {
  if (!have_genes) return(NA_character_)
  g <- genes_window(chr, bp - 5e5, bp + 5e5, bp)
  if (length(g)) g[1] else NA_character_
}
# Manual relabels for every gene-labelled plot (Manhattan and Miami): reference/locus_label_overrides.csv, columns
# CHR, BP, label (BP = the lead's GRCh38 position, as in the *_genes.csv outputs). A row replaces that lead's automatic
# label in every plot that has the lead. Editing the file triggers a redraw.
RELABEL_FILE <- file.path(REF_DIR, "locus_label_overrides.csv")
.relabel_md5 <- function() if (file.exists(RELABEL_FILE)) unname(tools::md5sum(RELABEL_FILE)) else "none"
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
# Spreads labels left to right along the genome axis with a fixed minimum gap so no two overlap: one label per gene
# per chromosome (adjacent leads that share a gene share a label), placed at the mean position of its leads, then
# pulled back inside the axis if the last one runs past it.
.spread_labels <- function(g, xmax, gap = xmax / 235) {
  L <- g[, .(xl = mean(x)), by = .(CHR, label)][order(xl)]
  for (i in seq_len(nrow(L))[-1]) L$xl[i] <- max(L$xl[i], L$xl[i - 1] + gap)
  if (L$xl[nrow(L)] > xmax) for (i in rev(seq_len(nrow(L)))) {
    L$xl[i] <- min(L$xl[i], if (i == nrow(L)) xmax else L$xl[i + 1] - gap)
  }
  L
}
# Staggered rows for labels spread with gap / tiers: neighbours alternate rows, so each label needs only 1/tiers of a
# text line of axis. A label in a higher row starts above the taller of its neighbours in the row below. len_frac:
# one character's length as a fraction of the panel height; base and len come back in those units.
.tier_labels <- function(L, tiers, len_frac, pad = 0.012) {
  L <- copy(L)[order(xl)]
  L[, `:=`(tier = (seq_len(.N) - 1L) %% tiers, len = nchar(label) * len_frac, base = 0)]
  if (tiers > 1) for (i in which(L$tier > 0)) {
    nb <- L[unique(pmin(pmax(c(i - 1L, i + 1L), 1L), nrow(L)))][tier == L$tier[i] - 1L]
    L$base[i] <- max(c(0, nb$base + nb$len)) + pad
  }
  L
}
# Labels at the height of their own peak (Manhattan label_style "peaks"). Spread along the axis with half a text line
# between neighbours, each label starts just above the highest point under its column (and under its connector),
# then is raised above any label already placed within one text line of it. Heights are in axis units; one character
# is pc of the panel height, so text length depends on the y-range, which is solved by iteration.
# G: CHR, label, x, peak; binm: b (0.5% bins of the axis), m (highest point in the bin).
.peak_layout <- function(G, binm, xmax, gx, pc, ytop, off = 0.04, pad = 0.015) {
  L <- .spread_labels(G, xmax, gap = gx / 2)
  L[G, `:=`(x = i.x, peak = i.peak), on = c("CHR", "label")]
  setorder(L, xl)
  hmax <- function(lo, hi) max(c(0, binm[b >= floor(lo / xmax / 0.005) & b <= floor(hi / xmax / 0.005), m]))
  L[, floor_y := mapply(function(x, xl, pk) max(pk, hmax(min(x, xl - gx / 2), max(x, xl + gx / 2))), x, xl, peak)]
  yhi <- 1.5 * ytop
  for (it in 1:6) {
    L[, `:=`(len = nchar(label) * pc * yhi, base = floor_y + off * ytop)]
    for (i in seq_len(nrow(L))[-1]) repeat {
      j <- which(seq_len(nrow(L)) < i & abs(L$xl - L$xl[i]) < gx &
                 L$base < L$base[i] + L$len[i] + pad * ytop & L$base + L$len + pad * ytop > L$base[i])
      if (!length(j)) break
      L$base[i] <- max(L$base[j] + L$len[j]) + pad * ytop
    }
    yhi_new <- max(ytop * 1.05, max(L$base + L$len) / 0.97)
    if (abs(yhi_new - yhi) / yhi < 0.005) break
    yhi <- yhi_new
  }
  L[, `:=`(len = nchar(label) * pc * yhi_new, elbow = floor_y + off * ytop / 2)]
  list(L = L[, top := base + len][], yhi = yhi_new)
}
