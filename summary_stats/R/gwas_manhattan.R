# Gene-labelled Manhattan with inset QQ plot (and optional further insets): fuma_manhattan() and its settings, the
# FUMA locus placement on GRCh38, the known / novel rule and the IVW vs MR-MEGA inset data. Needs gwas_core.R, and
# from the caller NEWMA_DIR, DIR_RESOURCES, REF_DIR, OUT and PLOT_VERSION; labelled plots also need the harmonised rsID
# map `.rs`. Sourced by summary_stats/reporting/ (fig02_recurrence_manhattan.R, fig03_locus_miami.R) and by
# summary_stats/occurrence_meta/R/report_helpers.R (the occurrence Manhattan, figure 1).
# ---- Labelled Manhattans: settings ----
MH_SET <- list(
  # Where each FUMA locus's label comes from:
  #   "fuma_nearest"    FUMA's nearest gene to the locus lead SNP (ANNOVAR; any gene type)
  #   "fuma_eqtl"       FUMA's eQTL-mapped protein-coding gene with the smallest eQTL p
  #                     (fuma_nearest where a locus has none)
  #   "ensembl_nearest" nearest protein-coding gene to the lead (Ensembl v86, +/- 500 kb),
  #                     as in the gene-labelled Miami plots
  label_source = "fuma_nearest",
  noncoding_to_ensembl = TRUE,  # fuma_nearest: clone/lncRNA/pseudogene names -> nearest protein-coding
  label_style  = "peaks",       # "peaks": each name just above its own peak | "top": staggered rows above the plot | "repel"
  label_size   = 3.2,           # mm; 3.2 is about 9 pt (at the printed size: width x height below)
  label_tiers  = 2,             # "top": labels in this many staggered rows, so larger text still fits
  label_gap    = NA,            # "top" only: minimum gap between labels as a fraction of the axis;
                                # NA = just over one line of text at label_size
  y_max        = NA,            # cap the y-axis, e.g. 60; points above are drawn as triangles at the cap
  novel_colour = "#00b050",     # labels not at a known locus (black = known); used when `known` is given
  known_kb     = 250,           # a Cao 2025 lead or GWAS Catalog kidney-stone SNP this close makes a locus known
  qq_size      = c(w = 0.2, h = 0.4),     # inset QQ (qq_inset = TRUE): width of the slot cleared for it, as a fraction of the axis
  width = 10, height = 6.6, dpi = 300)    # inches: a landscape A4 page within ~2 cm margins, so it prints at 100%

# Published kidney-stone loci, for the known/novel colouring:
#   Cao et al. 2025 (Nat Commun) Supplementary Data 2, 59 loci (rsID -> GRCh38 via .rs), and
#   the kidney-stone associations in the FUMA job's GWAS Catalog file (Howles 2019, Sakaue
#   2021, Tanikawa 2019, Oddsson 2015, ...), also placed on GRCh38 by rsID.
CAO_FILE <- file.path(DIR_RESOURCES, "cao2025_supplementary", "41467_2025_58782_MOESM4_ESM.xls")
# Lovegrove et al. 2025 (J Clin Invest 135:e186915), Supplementary Table S4: the 79 independent signals of the
# UK Biobank + FinnGen R12 meta-analysis (GRCh37 positions; placed on GRCh38 by rsID); the GWAS Catalog snapshot
# in FUMA predates it.
LOVEGROVE_FILE <- file.path(REF_DIR, "published_ksd_signals_s4.tsv")
.pub_ksd_loci <- function(job) {
  cao <- as.data.table(readxl::read_excel(CAO_FILE, skip = 3, col_names = FALSE, .name_repair = "minimal"))[, c(1, 3, 5)]
  setnames(cao, c("CHR", "rsid", "gene")); cao <- cao[grepl("^rs", rsid)][, source := "Cao 2025"]
  gc <- fread(file.path(job, "gwascatalog.txt"))[
    grepl("kidney stone|nephrolith|urolith|calcul|renal colic|urinary stone", Trait, ignore.case = TRUE),
    .(rsid = snp, gene = ReportedGene, source = paste(sub(" .*", "", FirstAuth), substr(Date, 1, 4)))]
  lv <- fread(LOVEGROVE_FILE)[, .(rsid, gene, source = "Lovegrove 2025")]
  z <- rbind(cao[, .(rsid, gene, source)], unique(gc), lv)[.rs, on = "rsid", nomatch = 0]
  z[, c("CHR", "BP") := { y <- tstrsplit(MARKERNAME, ":", fixed = TRUE); list(as.integer(y[[1]]), as.integer(y[[2]])) }]
  z[, .(CHR, BP, rsid, gene, source)]
}
# Why each label counts as known (NA = novel): one of the `known` genes among its "/"
# parts, or a published locus (pub, from .pub_ksd_loci) within kb of the position.
# Labels in `novel` are novel whatever the published lists say.
.known_by <- function(label, CHR, BP, known, novel = NULL, pub, kb = MH_SET$known_kb) {
  mapply(function(l, c, b) {
    if (l %in% novel) return(NA_character_)
    why <- c(if (any(strsplit(l, "/", fixed = TRUE)[[1]] %in% known)) "listed known gene",
             unique(pub[CHR == c & abs(BP - b) <= kb * 1000, source]))
    if (length(why)) paste(why, collapse = "; ") else NA_character_
  }, label, CHR, BP, USE.NAMES = FALSE)
}

# FUMA loci of one SNP2GENE job, on the GRCh38 axis. FUMA reports hg19; each locus is
# anchored at its lead SNP through the new meta's harmonised rsID map (.rs, unique rsIDs;
# else at its strongest candidate SNP that maps) and spans its mapped candidate SNPs.
.fuma_loci38 <- function(job) {
  loci  <- fread(file.path(job, "GenomicRiskLoci.txt"))
  snps  <- fread(file.path(job, "snps.txt"), select = c("rsID", "gwasP", "GenomicLocus", "nearestGene"))
  genes <- fread(file.path(job, "genes.txt"))
  cand  <- merge(snps, .rs[rsid %in% snps$rsID], by.x = "rsID", by.y = "rsid")
  cand[, c("CHR", "BP") := { z <- tstrsplit(MARKERNAME, ":", fixed = TRUE); list(as.integer(z[[1]]), as.integer(z[[2]])) }]
  a <- cand[loci[, .(GenomicLocus, rsID)], on = .(GenomicLocus, rsID), nomatch = 0][, anchor := "lead SNP"]
  miss <- setdiff(loci$GenomicLocus, a$GenomicLocus)
  if (length(miss)) a <- rbind(a, cand[GenomicLocus %in% miss][order(gwasP)][, .SD[1], by = GenomicLocus][
    , anchor := "strongest candidate SNP"], use.names = TRUE)
  a <- a[, .(GenomicLocus, CHR, BP, anchor)][cand[, .(lo = min(BP), hi = max(BP)), by = GenomicLocus], on = "GenomicLocus"]
  a[loci, `:=`(lead_rsID = i.rsID, fuma_p = i.p), on = "GenomicLocus"]
  a[, fuma_nearest := sub(":.*", "", snps$nearestGene[match(lead_rsID, snps$rsID)])]
  if (nrow(genes) && "eqtlMapminP" %in% names(genes)) {
    eq <- genes[type == "protein_coding" & !is.na(suppressWarnings(as.numeric(eqtlMapminP))),
                .(GenomicLocus = as.integer(unlist(strsplit(as.character(GenomicLocus), ":")))),
                by = .(symbol, eqtlMapminP = as.numeric(eqtlMapminP))][order(eqtlMapminP)][, .SD[1], by = GenomicLocus]
    a[eq, fuma_eqtl := i.symbol, on = "GenomicLocus"]
  }
  if (!"fuma_eqtl" %in% names(a)) a[, fuma_eqtl := NA_character_]
  a[order(GenomicLocus)]
}
.noncoding <- function(s) is.na(s) |
  grepl("^(RP[0-9]+-|CT[A-D]-|XXbac-|LINC|MIR|SNOR|RN7S|Y_RNA)|^[A-Z]{1,2}[0-9]{5,6}\\.[0-9]+$|-AS[0-9]|P[0-9]+$", s)

# ---- IVW (primary, LDSC) against MR-MEGA, variant by variant ----
# primary/new_meta_ivw_ldsc.txt.gz (occurrence_meta primary IVW + LDSC step) holds both p-values per variant.
# Like for like: MR-MEGA has the per-cohort LDSC correction only, so each IVW chi2 is multiplied back by
# the meta-level intercept it was divided by (a constant). Cached beside the source as counts on a
# 0.02 x 0.02 grid of -log10 p (drawn as hexagons weighted by the counts) plus the lead variants.
.ivw_mrmega_data <- function() {
  src <- file.path(NEWMA_DIR, "primary", c("new_meta_ivw_ldsc.txt.gz", "primary_summary.csv", "loci_primary.csv"))
  f <- file.path(NEWMA_DIR, "primary", "ivw_vs_mrmega_binned.rds")
  if (file.exists(f) && all(file.mtime(src) < file.mtime(f))) return(readRDS(f))
  mint <- fread(src[2])$meta_intercept
  d <- fread(src[1], select = c("MARKERNAME", "CHR", "P", "P_mrmega", "P_anc_het"), showProgress = FALSE)[
    CHR %in% 1:22 & is.finite(P) & P > 0 & is.finite(P_mrmega) & P_mrmega > 0]
  d[, x := -pchisq(qchisq(P, 1, lower.tail = FALSE) * mint, 1, lower.tail = FALSE, log.p = TRUE) / log(10)]
  d[, y := -log10(P_mrmega)]
  loci <- fread(src[3]); GW <- -log10(P_SIG)
  lead <- d[MARKERNAME %in% loci$MARKERNAME, .(MARKERNAME, x, y, het = P_anc_het < 0.05 / nrow(loci))]
  st <- list(n = nrow(d), both = d[x > GW & y > GW, .N], ivw_only = d[x > GW & y <= GW, .N],
             mrm_only = d[x <= GW & y > GW, .N], rho_all = cor(d$x, d$y, method = "spearman"),
             rho5 = d[x > 5, cor(x, y, method = "spearman")], ratio = d[x > GW, median(y / x)],
             n_loci = nrow(loci), leads = nrow(lead), leads_sig = lead[y > GW, .N],
             leads_above = lead[y > x, .N], leads_het = lead[het == TRUE, .N], intercept = mint)
  out <- list(bins = d[, .(n = .N), by = .(x = round(x / 0.02) * 0.02, y = round(y / 0.02) * 0.02)],
              lead = lead, stats = st)
  saveRDS(out, f); out
}
# z: .ivw_mrmega_data(). lim: axis limit (NULL = full range). inset = TRUE: small, no legend, for the Manhattan.
.ivw_mrmega_plot <- function(z, lim = NULL, inset = FALSE) {
  GW <- -log10(P_SIG)
  b <- z$bins; ld <- z$lead
  if (is.null(lim)) lim <- ceiling(max(b$x, b$y) / 10) * 10 else { b <- b[x <= lim & y <= lim]; ld <- ld[x <= lim & y <= lim] }
  ld[, grp := fifelse(het, "Lead variant, ancestry-heterogeneous", "Lead variant")]
  ggplot(b, aes(x, y)) +
    geom_hex(aes(weight = n), bins = if (inset) 70 else 110) +
    scale_fill_viridis_c(trans = "log10", option = "mako", direction = -1, name = "Variants per hexagon",
                         breaks = c(1, 100, 1e4, 1e6), labels = c("1", "100", "10k", "1M"),
                         limits = c(1, 1e7), oob = scales::squish) +   # fixed, so side-by-side panels share one legend
    geom_abline(colour = "grey40", linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = GW, colour = "red", linewidth = 0.3) +
    geom_vline(xintercept = GW, colour = "red", linewidth = 0.3) +
    geom_point(data = ld, aes(colour = grp), size = if (inset) 0.5 else 1.2, shape = 16) +
    scale_colour_manual(values = c("Lead variant, ancestry-heterogeneous" = "#d95f02", "Lead variant" = "black"), name = NULL) +
    coord_equal(xlim = c(0, lim), ylim = c(0, lim), expand = FALSE) +
    labs(x = if (inset) expression(IVW ~ -log[10](italic(p))) else expression(IVW ~ "(per-cohort LDSC)" ~ -log[10](italic(p))),
         y = if (inset) expression(MR-MEGA ~ -log[10](italic(p))) else expression(MR-MEGA ~ "(per-cohort LDSC)" ~ -log[10](italic(p)))) +
    theme_classic(base_size = if (inset) 8 else 11) +
    (if (inset) theme(legend.position = "none") else theme(legend.position = "bottom", legend.box = "vertical"))
}

# Manhattan labelled by FUMA locus, plus a separate QQ plot with lambda inside it.
# d: CHR, BP, P. job: FUMA SNP2GENE folder, or NULL for no labels. relabel:
# c("<FUMA locus>" = "label"); NA leaves that locus unlabelled. extra: data.table(CHR, BP,
# label, lo, hi) for labels not at a FUMA lead (lo/hi: the region the label covers); an NA
# label covers a peak without drawing one. known: gene names counted as known; with it, a
# label is black if any of its "/" parts is one of them or a published kidney-stone locus
# (.pub_ksd_loci) lies within s$known_kb of it, and s$novel_colour otherwise; labels in
# `novel` are always novel. lambda: the
# value shown in the QQ plot (default: lambda_GC of d$P).
# panel letter for an inset (A = QQ, then B, C, ...); NULL = none
.inset_tag <- function(x) if (is.null(x)) NULL else
  list(labs(tag = x), theme(plot.tag = element_text(face = "bold", size = 11), plot.tag.position = "topleft"))
fuma_manhattan <- function(d, job, tag, pal, relabel = NULL, extra = NULL, known = NULL, novel = NULL,
                           lambda = NULL, qq_inset = FALSE, s = MH_SET, inset2 = NULL, inset2_key = NULL) {
  # inset2: an optional second ggplot inset (e.g. .ivw_mrmega_plot(..., inset = TRUE)), placed like the
  # QQ inset ("peaks" style only) in the lowest stretch of axis that does not overlap the QQ slot.
  # inset2_key: a string identifying its content, so a change redraws the figure.
  # inset2 may also be a list of ggplots; unlabelled ("none" style) Manhattans place each in turn,
  # clear of the QQ slot and of each other; labelled ("peaks") Manhattans take the first only.
  if (inherits(inset2, "ggplot")) inset2 <- list(inset2)
  labelled <- !is.null(job)
  f   <- file.path(OUT, sprintf("%s_%s.png", tag, if (labelled) "fuma_manhattan" else "manhattan"))
  fq  <- file.path(OUT, sprintf("%s_qq.png", tag))
  loc <- if (labelled) .fuma_loci38(job)
  key <- paste(PLOT_VERSION, "fuma-manhattan-10", qq_inset, .fp(d), paste(unlist(loc), collapse = ","), paste(known, collapse = ","),
               paste(novel, collapse = ","),
               paste(unlist(s), collapse = ","), paste(pal, collapse = ","),
               paste(names(relabel), relabel, collapse = ","), paste(unlist(extra), collapse = ","),
               if (is.null(lambda)) NULL else paste(lambda, collapse = ";"), .relabel_md5(),
               if (is.null(inset2)) NULL else paste("inset2", inset2_key), sep = "|")
  if (!labelled) s$label_style <- "none"
  # Labels: FUMA locus first, then the shared relabel file, then this plot's relabels.
  lab <- if (labelled) copy(loc) else data.table(GenomicLocus = integer(0), lead_rsID = character(0),
           anchor = character(0), CHR = integer(0), BP = integer(0), lo = integer(0), hi = integer(0),
           fuma_nearest = character(0), fuma_eqtl = character(0))
  lab[, label := switch(s$label_source,
    fuma_nearest    = fuma_nearest,
    fuma_eqtl       = fifelse(is.na(fuma_eqtl), fuma_nearest, fuma_eqtl),
    ensembl_nearest = mapply(.nearest, CHR, BP),
    stop("MH_SET$label_source must be fuma_nearest, fuma_eqtl or ensembl_nearest"))]
  if (s$label_source == "fuma_nearest" && s$noncoding_to_ensembl) {
    i <- which(.noncoding(lab$label))
    if (length(i)) lab[i, label := mapply(.nearest, CHR, BP)]
  }
  lab[is.na(label), label := sprintf("chr%d:%.1fM", CHR, BP / 1e6)]
  lab[, auto_label := label]
  if (file.exists(RELABEL_FILE)) {
    rl <- fread(RELABEL_FILE, colClasses = list(integer = c("CHR", "BP"), character = "label"))
    for (i in seq_len(nrow(rl))) lab[CHR == rl$CHR[i] & lo <= rl$BP[i] & hi >= rl$BP[i], label := rl$label[i]]
  }
  if (length(relabel)) lab[.(as.integer(names(relabel))), label := unname(relabel), on = "GenomicLocus"]
  lab <- rbind(lab[, .(locus = as.character(GenomicLocus), lead_rsID, anchor, CHR, BP, lo, hi, auto_label, label)],
               if (!is.null(extra)) extra[, .(locus = "extra", lead_rsID = NA_character_, anchor = "manual",
                                              CHR, BP, lo, hi, auto_label = NA_character_, label)])
  lab[, drawn := !is.na(label) & nzchar(label)]
  lab[, known_by := NA_character_]
  if (labelled && length(known)) {
    lab[drawn == TRUE, known_by := .known_by(label, CHR, BP, known, novel, .pub_ksd_loci(job), s$known_kb)]
  }
  lab[, colour := fifelse(!length(known) | !is.na(known_by), "grey15", s$novel_colour)]
  if (!.is_current(c(f, fq), key)) {
    if (labelled) fwrite(lab[order(CHR, BP), !"colour"], sub("\\.png$", ".csv", f))
    off  <- d[, .(len = max(BP)), by = CHR][order(CHR)][, tot := cumsum(as.numeric(len)) - len][, mid := tot + len / 2]
    xmax <- max(off$tot + off$len)
    w <- d[, .(CHR, BP, y = -log10(P))][off, x := BP + i.tot, on = "CHR"]
    lab[off, x := BP + i.tot, on = "CHR"][w, y := i.y, on = .(CHR, BP)]
    # A label whose anchor variant is not in this scan (e.g. interim labels from another FUMA job):
    # take the strongest variant in its locus window; drop it if that window has no GW variant.
    if (any(miss <- lab$drawn & is.na(lab$y))) {
      lab[miss, c("BP", "y") := rbindlist(Map(function(c, l, h) {
        v <- w[CHR == c & BP >= l & BP <= h]
        if (!nrow(v) || max(v$y) < -log10(P_SIG)) list(NA_integer_, NA_real_) else v[which.max(y), .(BP = as.integer(BP), y)]
      }, CHR, lo, hi))]
      lab[miss & !is.na(y), x := BP + off$tot[match(CHR, off$CHR)]]
      if (any(gone <- miss & is.na(lab$y))) message("labels dropped (no GW variant in this scan): ", paste(lab$label[gone], collapse = ", "))
      lab[gone, drawn := FALSE]
    }
    ytop <- if (is.na(s$y_max)) max(w$y) else s$y_max
    lab[, y_draw := pmin(y, ytop)]
    y1 <- ytop * 1.02; y2 <- ytop * 1.09
    yhi <- ytop * switch(s$label_style, repel = 1.1, 1.05)
    win <- NULL; Lw <- NULL
    if (s$label_style == "top") {
      # One label per name per chromosome, spread along the axis and stacked in staggered
      # rows (.tier_labels); the y-axis is extended just enough for the tallest stack.
      # .pc: one character's length as a fraction of the panel height (a character is ~0.68
      # of the font size; the panel is ~85% of the figure height).
      tiers <- max(1L, as.integer(s$label_tiers))
      gap <- if (is.na(s$label_gap)) (s$label_size * 1.15 / 25.4) / (s$width - 0.7) else s$label_gap
      gx  <- xmax * gap                                   # one line of text, in axis units
      .pc <- s$label_size * 0.68 / (s$height * 25.4 * 0.85)
      Ld  <- lab[drawn == TRUE]
      if (qq_inset) {
        # A slot for the QQ plot: the stretch of axis (qq_size w wide) with the lowest peaks
        # among those holding few enough labels to fit there (in the same staggered rows).
        # Labels inside it sit just above its tallest peak; everything above them is left
        # empty for the QQ plot.
        W <- s$qq_size[["w"]]; cap <- max(1L, floor(W * xmax / (gx / tiers)) - 1L)
        binm <- w[, .(m = max(pmin(y, ytop))), by = .(b = floor(x / xmax / 0.005))]
        lx <- Ld[, .(xm = mean(x)), by = .(CHR, label)]$xm / xmax
        cand <- data.table(left = seq(0.12, 0.98 - W, by = 0.005))
        cand[, `:=`(peak = vapply(left, function(l) max(c(0, binm[b >= floor(l / 0.005) & b <= floor((l + W) / 0.005), m])), 0),
                    n = vapply(left, function(l) sum(lx >= l & lx <= l + W), 0L))]
        if (any(cand$n <= cap)) win <- cand[n <= cap][order(peak, n)][1]
      }
      if (!is.null(win)) {
        a <- win$left * xmax; b <- (win$left + W) * xmax
        G <- Ld[, .(xm = mean(x)), by = .(CHR, label)][, side := fifelse(xm < a, "L", fifelse(xm > b, "R", "W"))]
        Ld[G, side := i.side, on = c("CHR", "label")]
        # top rows: left of the slot pulled back inside it, right of it mirrored and likewise
        Ll <- if (any(Ld$side == "L")) .spread_labels(Ld[side == "L"], a - gx, gap = gx / tiers) else NULL
        Lr <- if (any(Ld$side == "R")) {
          z <- .spread_labels(copy(Ld[side == "R"])[, x := xmax - x], xmax - b - gx, gap = gx / tiers)
          z[, xl := xmax - xl][order(xl)]
        } else NULL
        L <- .tier_labels(rbind(Ll, Lr), tiers, .pc)
        # slot labels: staggered rows starting at a common height just above the slot's tallest peak
        if (any(Ld$side == "W")) {
          Lw <- .spread_labels(Ld[side == "W"], b - gx / 2, gap = gx / tiers)
          if (Lw$xl[1] < a + gx / 2) Lw[, xl := xl + (a + gx / 2 - xl[1])]
          Lw <- .tier_labels(Lw, tiers, .pc)[, y_base := win$peak + ytop * 0.06]
        }
      } else {
        L <- .tier_labels(.spread_labels(Ld, xmax, gap = gx / tiers), tiers, .pc)
      }
      L[unique(lab[drawn == TRUE, .(CHR, label, colour)]), colour := i.colour, on = c("CHR", "label")]
      if (!is.null(Lw)) Lw[unique(lab[drawn == TRUE, .(CHR, label, colour)]), colour := i.colour, on = c("CHR", "label")]
      yhi <- y2 * 1.005 / (0.99 - max(L$base + L$len))
      L[, y_lab := y2 * 1.005 + base * yhi]
      if (!is.null(Lw)) Lw[, y_lab := y_base + base * yhi]
      seg <- merge(lab[drawn == TRUE, .(CHR, label, x, y_draw)], L, by = c("CHR", "label"))
      segw <- if (!is.null(Lw)) merge(lab[drawn == TRUE, .(CHR, label, x, y_draw)], Lw, by = c("CHR", "label")) else NULL
    }
    pk_inset <- NULL; pk_inset2 <- NULL
    if (s$label_style == "peaks") {
      gx  <- xmax * (s$label_size * 1.15 / 25.4) / (s$width - 0.7)        # one line of text, in axis units
      .pc <- s$label_size * 0.68 / (s$height * 25.4 * 0.85)
      binm <- w[, .(m = max(pmin(y, ytop))), by = .(b = floor(x / xmax / 0.005))]
      G <- lab[drawn == TRUE, .(x = mean(x), peak = max(y_draw), colour = colour[1]), by = .(CHR, label)]
      PL <- .peak_layout(G, binm, xmax, gx, .pc, ytop)
      L <- PL$L; yhi <- PL$yhi
      L[G, colour := i.colour, on = c("CHR", "label")]
      seg <- merge(lab[drawn == TRUE, .(CHR, label, xx = x, y_draw)], L[, .(CHR, label, xl, elbow, base)], by = c("CHR", "label"))
      if (qq_inset) {
        # QQ plot on the left: the stretch of the left 45% of the axis (qq_size w wide) whose
        # labels and points reach least high; its bottom sits just above them. The known /
        # novel counts take the top-left corner, so the slot starts after them.
        W <- s$qq_size[["w"]]
        fx <- function(x) (x + 0.005 * xmax) / (1.01 * xmax)
        cand <- data.table(left = seq(0.10, 0.45 - W, by = 0.005))
        cand[, reach := vapply(left, function(l) max(c(L[xl / xmax >= l - 0.01 & xl / xmax <= l + W + 0.01, top],
                                                      binm[b >= floor(l / 0.005) & b <= floor((l + W) / 0.005), m]), 0), 0)]
        best <- cand[order(reach)][1]
        bot <- best$reach / yhi + 0.03; top <- 0.985
        wid_in <- W * (s$width - 0.8)
        if ((top - bot) * s$height * 0.85 > wid_in) bot <- top - wid_in / (s$height * 0.85)
        if (top - bot >= 0.2) pk_inset <- c(left = fx(best$left * xmax), right = fx((best$left + W) * xmax), bottom = bot, top = top)
      }
      if (!is.null(inset2)) {
        # second inset: same rule over the whole axis, clear of the QQ slot (and the counts corner)
        W <- s$qq_size[["w"]]
        fx <- function(x) (x + 0.005 * xmax) / (1.01 * xmax)
        q <- if (!is.null(pk_inset)) best$left else -1
        cand2 <- data.table(left = seq(0.10, 0.98 - W, by = 0.005))[abs(left - q) >= W + 0.02]
        cand2[, reach := vapply(left, function(l) max(c(L[xl / xmax >= l - 0.01 & xl / xmax <= l + W + 0.01, top],
                                                       binm[b >= floor(l / 0.005) & b <= floor((l + W) / 0.005), m]), 0), 0)]
        b2 <- cand2[order(reach)][1]
        bot2 <- b2$reach / yhi + 0.03; top2 <- 0.985
        wid_in <- W * (s$width - 0.8)
        if ((top2 - bot2) * s$height * 0.85 > wid_in) bot2 <- top2 - wid_in / (s$height * 0.85)
        if (top2 - bot2 >= 0.2) pk_inset2 <- list(c(left = fx(b2$left * xmax), right = fx((b2$left + W) * xmax), bottom = bot2, top = top2))
        else cat("no room for the second inset\n")
      }
    }
    if (qq_inset && s$label_style == "none") {
      # No labels: the QQ plot (qq_size w wide, h tall, kept about square) goes over the stretch
      # of axis whose points reach least high, and the y-axis is extended so it clears them
      # and the genome-wide line (an inset over the line would hide part of it).
      W <- s$qq_size[["w"]]; H <- min(s$qq_size[["h"]], W * (s$width - 0.8) / (s$height * 0.85))
      fx <- function(x) (x + 0.005 * xmax) / (1.01 * xmax)
      binm <- w[, .(m = max(pmin(y, ytop))), by = .(b = floor(x / xmax / 0.005))]
      cand <- data.table(left = seq(0.02, 0.98 - W, by = 0.005))
      cand[, reach := vapply(left, function(l) max(c(0, binm[b >= floor(l / 0.005) & b <= floor((l + W) / 0.005), m])), 0)]
      best <- cand[order(reach, left)][1]
      yhi <- max(yhi, max(best$reach, -log10(P_SIG) * 1.03) / (0.985 - H - 0.03))
      pk_inset <- c(left = fx(best$left * xmax), right = fx((best$left + W) * xmax), bottom = 0.985 - H, top = 0.985)
      if (!is.null(inset2)) {
        # further insets: side by side with the QQ plot, as one row. The row (QQ + insets, a small
        # gap between them) goes over the stretch of axis whose points reach least high; y-axis extended likewise.
        n_in <- 1 + length(inset2); GAP <- 0.03
        rowW <- n_in * W + (n_in - 1) * GAP
        cr <- data.table(left = seq(0.02, 0.98 - rowW, by = 0.005))
        cr[, reach := vapply(left, function(l) max(c(0, binm[b >= floor(l / 0.005) & b <= floor((l + rowW) / 0.005), m])), 0)]
        br <- cr[order(reach, left)][1]
        yhi <- max(yhi, max(br$reach, -log10(P_SIG) * 1.03) / (0.985 - H - 0.03))
        lefts <- br$left + (seq_len(n_in) - 1) * (W + GAP)
        pk_inset <- c(left = fx(lefts[1] * xmax), right = fx((lefts[1] + W) * xmax), bottom = 0.985 - H, top = 0.985)
        pk_inset2 <- lapply(lefts[-1], function(l) c(left = fx(l * xmax), right = fx((l + W) * xmax), bottom = 0.985 - H, top = 0.985))
      }
    }
    capped <- w[y > ytop]
    # At most one point per half output pixel: looks identical to drawing every variant,
    # without asking ggplot to draw ~13M points.
    px <- c(s$width, s$height) * s$dpi * 2
    w <- unique(w[y <= ytop][, `:=`(xr = round(x / xmax * px[1]), yr = round(y / yhi * px[2]))], by = c("xr", "yr"))

    g <- ggplot()
    if (s$label_style == "top") {
      # elbow connectors from each locus up to its label, drawn under the points; a dotted
      # riser to labels in the upper rows; short elbows for the labels in the QQ slot
      g <- g +
        geom_segment(data = seg, aes(x = x, xend = x, y = y_draw, yend = y1), colour = "grey80", linewidth = 0.15) +
        geom_segment(data = seg, aes(x = x, xend = xl, y = y1, yend = y2), colour = "grey65", linewidth = 0.15) +
        geom_segment(data = L[base > 0], aes(x = xl, xend = xl, y = y2, yend = y_lab), colour = "grey70",
                     linewidth = 0.15, linetype = "22")
      if (!is.null(segw)) g <- g +
        geom_segment(data = segw, aes(x = x, xend = x, y = y_draw, yend = y_base - ytop * 0.03), colour = "grey80", linewidth = 0.15) +
        geom_segment(data = segw, aes(x = x, xend = xl, y = y_base - ytop * 0.03, yend = y_base - ytop * 0.005),
                     colour = "grey65", linewidth = 0.15) +
        geom_segment(data = Lw[base > 0], aes(x = xl, xend = xl, y = y_base, yend = y_lab), colour = "grey70",
                     linewidth = 0.15, linetype = "22")
    }
    if (s$label_style == "peaks") {
      # connector: up from each locus to a low elbow, across to the label's column, up to the label
      g <- g +
        geom_segment(data = seg, aes(x = xx, xend = xx, y = y_draw, yend = elbow), colour = "grey75", linewidth = 0.15) +
        geom_segment(data = seg, aes(x = xx, xend = xl, y = elbow, yend = elbow), colour = "grey75", linewidth = 0.15) +
        geom_segment(data = L, aes(x = xl, xend = xl, y = elbow, yend = base * 0.995), colour = "grey75", linewidth = 0.15)
    }
    g <- g +
      geom_point(data = w, aes(x, y, colour = factor(CHR %% 2)), size = 0.3, shape = 16) +
      { if (nrow(capped)) geom_point(data = capped, aes(x, ytop, colour = factor(CHR %% 2)), shape = 17, size = 1.2) } +
      # suggestive and genome-wide lines drawn over the points, so dense peaks cannot hide them
      geom_hline(yintercept = -log10(P_SUGG), colour = "blue", linewidth = 0.3) +
      geom_hline(yintercept = -log10(P_SIG),  colour = "red",  linewidth = 0.3) +
      scale_colour_manual(values = rev(pal), guide = "none") +
      scale_x_continuous(breaks = off$mid, labels = off$CHR, limits = c(0, xmax), expand = expansion(mult = 0.005)) +
      labs(x = "Chromosome", y = expression(-log[10](italic(p)))) +
      theme_classic(base_size = 11) +
      theme(axis.text.x = element_text(size = 7.5))
    g <- if (s$label_style == "none") {
      g + scale_y_continuous(limits = c(0, yhi), breaks = scales::breaks_pretty()(c(0, ytop)), expand = expansion(mult = 0))
    } else if (s$label_style == "top") {
      LL <- rbind(L[, .(xl, y_lab, label, colour)], if (!is.null(Lw)) Lw[, .(xl, y_lab, label, colour)])
      g <- g + geom_text(data = LL, aes(x = xl, y = y_lab, label = label), angle = 90, hjust = 0, vjust = 0.5,
                         size = s$label_size, fontface = "italic", colour = LL$colour) +
        scale_y_continuous(limits = c(0, yhi), breaks = scales::breaks_pretty()(c(0, ytop)), expand = expansion(mult = 0))
      # Known / novel counts (one per drawn label, i.e. per labelled locus), top left of the data
      if (length(known)) g <- g +
        annotate("text", x = xmax * 0.004, y = ytop, hjust = 0, vjust = 1, size = s$label_size * 1.1, colour = "grey15",
                 label = sprintf("Known = %d", sum(LL$colour != s$novel_colour))) +
        annotate("text", x = xmax * 0.004, y = ytop * 0.93, hjust = 0, vjust = 1, size = s$label_size * 1.1,
                 colour = s$novel_colour, label = sprintf("Novel = %d", sum(LL$colour == s$novel_colour)))
      g
    } else if (s$label_style == "peaks") {
      g <- g + geom_text(data = L, aes(x = xl, y = base, label = label), angle = 90, hjust = 0, vjust = 0.5,
                         size = s$label_size, fontface = "italic", colour = L$colour) +
        scale_y_continuous(limits = c(0, yhi), breaks = scales::breaks_pretty()(c(0, ytop)), expand = expansion(mult = 0))
      # Known / novel counts (one per labelled locus): top-left corner, above the gene names
      if (length(known)) g <- g +
        annotate("text", x = xmax * 0.004, y = yhi * 0.995, hjust = 0, vjust = 1, size = s$label_size * 1.15, colour = "grey15",
                 label = sprintf("Known = %d", sum(L$colour != s$novel_colour))) +
        annotate("text", x = xmax * 0.004, y = yhi * 0.995 - ytop * 0.075, hjust = 0, vjust = 1, size = s$label_size * 1.15,
                 colour = s$novel_colour, label = sprintf("Novel = %d", sum(L$colour == s$novel_colour)))
      g
    } else {
      R <- lab[drawn == TRUE, .(x = x[which.max(y_draw)], y_draw = max(y_draw), colour = colour[1]), by = .(CHR, label)]
      g + ggrepel::geom_text_repel(data = R, aes(x, y_draw, label = label), colour = R$colour,
                                   size = s$label_size, fontface = "italic",
                                   min.segment.length = 0, segment.size = 0.15, segment.colour = "grey50",
                                   nudge_y = ytop * 0.05, max.overlaps = Inf, seed = 1) +
        scale_y_continuous(limits = c(0, yhi), expand = expansion(mult = 0))
    }
    # QQ plot on every variant (rounded to 0.01 for drawing), lambda inside it: saved on its
    # own, and as an inset in the slot cleared for it.
    o  <- sort(-log10(d$P), decreasing = TRUE)
    qd <- unique(data.table(e = round(-log10(ppoints(length(o))), 2), o = round(o, 2)))
    # lambda: NULL (computed), a number, or a character vector of plotmath lines (the
    # primary IVW-LDSC figure adds its LDSC intercept as a second line)
    lam <- if (is.character(lambda)) lambda else sprintf('lambda == "%.3f"', if (is.null(lambda)) lambda_gc(d$P) else lambda)
    .qq <- function(base, pt, txt) ggplot(qd, aes(e, o)) +
      geom_abline(colour = "red", linewidth = 0.4) +
      geom_point(size = pt, shape = 16, colour = "grey20") +
      annotate("text", x = 0, y = max(qd$o) * (1 - 0.11 * (seq_along(lam) - 1)), hjust = 0, vjust = 1, size = txt,
               parse = TRUE, label = lam) +
      labs(x = expression(Expected ~ -log[10](italic(p))), y = expression(Observed ~ -log[10](italic(p)))) +
      theme_classic(base_size = base)
    qqp <- .qq(12, 0.6, 4.5)
    if (!is.null(win)) {
      fx <- function(x) (x + 0.005 * xmax) / (1.01 * xmax)          # axis units -> panel fraction
      bot <- (if (!is.null(Lw)) max(Lw$y_lab + Lw$len * yhi) else win$peak) / yhi + 0.03
      top <- 0.985
      # keep it about square: no taller than it is wide (inches; panel ~ figure minus margins)
      wid_in <- (fx(b) - fx(a)) * (s$width - 0.8); if ((top - bot) * s$height * 0.85 > wid_in) bot <- top - wid_in / (s$height * 0.85)
      g <- g + inset_element(.qq(8, 0.35, 3) + theme(plot.background = element_rect(fill = "white", colour = NA)),
                             left = fx(a), bottom = bot, right = fx(b), top = top, align_to = "panel")
    } else if (!is.null(pk_inset)) {
      g <- g + inset_element(.qq(8, 0.35, 3) + .inset_tag(if (length(pk_inset2)) "A") +
                               theme(plot.background = element_rect(fill = "white", colour = NA)),
                             left = pk_inset[["left"]], bottom = pk_inset[["bottom"]], right = pk_inset[["right"]],
                             top = pk_inset[["top"]], align_to = "panel")
    } else if (qq_inset) {
      cat("no room for the QQ inset; it is saved on its own only\n")
    }
    for (k in seq_along(pk_inset2))
      g <- g + inset_element(inset2[[k]] + .inset_tag(LETTERS[k + 1]) + theme(plot.background = element_rect(fill = "white", colour = NA)),
                             left = pk_inset2[[k]][["left"]], bottom = pk_inset2[[k]][["bottom"]], right = pk_inset2[[k]][["right"]],
                             top = pk_inset2[[k]][["top"]], align_to = "panel")
    ggsave(f, g, width = s$width, height = s$height, dpi = s$dpi,
           device = if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png")
    ggsave(fq, qqp, width = 5, height = 5, dpi = s$dpi,
           device = if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png")
    .stamp(c(f, fq), key)
  }
  # Genome-wide peaks (distance-clumped) that no label covers.
  pk <- if (labelled) clump(d) else d[0]
  if (nrow(pk)) {
    pk[, labelled := mapply(function(c, b) any(lab$CHR == c & lab$lo - LOCUS_KB * 1000 <= b & lab$hi + LOCUS_KB * 1000 >= b),
                            CHR, BP)]
    pk[, drawn := mapply(function(c, b) any(lab[drawn == TRUE]$CHR == c & lab[drawn == TRUE]$lo - LOCUS_KB * 1000 <= b &
                                            lab[drawn == TRUE]$hi + LOCUS_KB * 1000 >= b), CHR, BP)]
    cat(sprintf("%d genome-wide peaks (p < %.0e, +/- %d kb); %d under a drawn label, %d left unlabelled on purpose, %d not covered:\n",
                nrow(pk), P_SIG, LOCUS_KB, sum(pk$drawn), sum(pk$labelled & !pk$drawn), sum(!pk$labelled)))
    if (length(known)) { .k <- unique(lab[drawn == TRUE, .(label, known = !is.na(known_by))])
      cat(sprintf("labels: %d known, %d novel. Novel: %s\n\n", sum(.k$known), sum(!.k$known),
                  paste(.k[known == FALSE, label], collapse = ", "))) }
    if (any(!pk$labelled)) print(pk[labelled == FALSE, .(CHR, BP, P, nearest_protein_coding = mapply(.nearest, CHR, BP))])
  }
  invisible(c(f, fq))
}
