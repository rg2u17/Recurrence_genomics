# Settings and helpers shared by the GWAS figures and tables (summary_stats/reporting/) and the occurrence
# meta-analysis loci table and Manhattan (summary_stats/occurrence_meta/): thresholds, palettes, distance clumping,
# figure caching, gene annotation (Ensembl v86), manual relabels and label layout.
# The caller loads data.table and sets REF_DIR (summary_stats/reference) before sourcing.

CHROMS      <- 1:22
P_SIG       <- 5e-8      # genome-wide significant
P_SUGG      <- 1e-5      # suggestive
LOCUS_KB    <- 250       # half-window for clumping and cross-biobank lookup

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
# The replicated chr16 lead variant
CHR16 <- list(CHR = 16L, BP = 20381010L, AL = "G>A", rsid = "rs77924615")
# GRCh38 extended MHC
MHC38 <- c(28510120, 33480577)

fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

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
