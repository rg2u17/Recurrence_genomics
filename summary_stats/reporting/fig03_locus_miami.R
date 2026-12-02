# Figure 3: locus Miami plot. Upward, each primary occurrence lead's p-value (leave-AoU-out IVW + LDSC); downward, the
# same variant in the All of Us recurrence scan (uncorrected pooled SPARE), coloured by the recurrence HR of the
# occurrence risk allele, with the per-locus Bonferroni line; occurrence leads labelled as in the occurrence Manhattan.
# Inputs: as R/gwas_lookup.R, plus DIR_META/leaveout/aou/all_ivw.txt.gz (genome axis) and the occurrence Manhattan's
# label table DIR_META/plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv (occurrence_meta). Outputs (DIR_FIGURES/gwas/):
# locus_miami_xaou_ldsc_primary_genes.png / .pdf / .csv. Run from summary_stats/reporting/: Rscript fig03_locus_miami.R
source("R/gwas_helpers.R")
source("R/gwas_lookup.R")
source("../R/gwas_manhattan.R")
source("../R/gwas_occurrence_labels.R")

# Leave-AoU-out IVW (variants in >= 2 of its 6 cohorts; GC on each input): only its extent per chromosome is used,
# for the genome axis. The marker is chr:pos:A:B with alleles in alphabetical order.
XAOU_FILE <- file.path(NEWMA_DIR, "leaveout", "aou", "all_ivw.txt.gz")
xaou <- .cache("meta_xaou_ivw", dir = dirname(XAOU_FILE), src = XAOU_FILE, fn = function(src) {
  z <- fread(src, select = c("SNP", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P", "K"), showProgress = FALSE)
  ea <- toupper(z$EA); nea <- toupper(z$NEA)
  .finish(data.table(SNP = z$SNP, CHR = as.integer(z$CHR), BP = as.integer(z$POS),
                     ALS = paste(pmin(ea, nea), pmax(ea, nea), sep = "/"), P = as.numeric(z$P),
                     EA = ea, BETA = as.numeric(z$BETA), SE = as.numeric(z$SE), K = as.integer(z$K)))
})
setkey(xaou, CHR, BP)

# Cumulative genome axis from the leave-AoU-out scan's extent per chromosome.
.off <- xaou[, .(len = max(BP)), by = CHR][order(CHR)][, `:=`(tot = cumsum(as.numeric(len)) - len)]
.off[, mid := tot + len / 2]
# genes = TRUE: every occurrence lead labelled, written as locus_miami_<tag>_genes.png/.pdf.
# Gene-labelled version: sized for a landscape A4 page (prints at 100%), labels in
# staggered rows (.tier_labels) so they can be large.
MIAMI_GENES <- list(label_size = 2.8, label_tiers = 2, width = 10, height = 7.2, heights = c(2.2, 1))
# Labels come from the primary IVW + LDSC labelled Manhattan (occurrence_meta, figure 1: its label CSV, FUMA job
# 790327), grouped by that job's loci on GRCh38 (.fuma_loci38 spans).
MIAMI_FUMA_JOB <- file.path(FUMA_DIR, NM_LDSC_JOB)
MIAMI_MH_CSV   <- file.path(NEWMA_DIR, "plots", "primary_ivw_ldsc_12cohort_fuma_manhattan.csv")
stopifnot(file.exists(MIAMI_MH_CSV))
.miami_loci <- .fuma_loci38(MIAMI_FUMA_JOB)
.miami_group <- function(chr, bp) {
  k <- mapply(function(c, b) {
    z <- .miami_loci[CHR == c & lo <= b & hi >= b]
    if (nrow(z)) as.character(z$GenomicLocus[1]) else NA_character_ }, chr, bp, USE.NAMES = FALSE)
  k[is.na(k) & chr == 6 & bp >= MHC38[1] & bp <= MHC38[2]] <- "MHC"
  k
}
# Dudbridge-corrected recurrence effects at the lead positions (REC_DUD, A1-oriented), if loaded.
REC_IEB <- if (exists("REC_DUD") && !is.null(REC_DUD))
  REC_DUD[paste(CHR, BP) %chin% paste(.pos$CHR, .pos$BP),
          .(CHR, BP, ALS = .al_sorted(AL), ieb_A1 = EA, b_adj = BETA, se_adj = SE, p_adj = P)]
locus_miami <- function(set_name, tag, genes = FALSE, ms = MIAMI_GENES, rec = c("raw", "dudbridge")) {
  rec <- match.arg(rec)
  d <- NEWMA_REC[set == set_name]
  if (rec == "dudbridge") {
    # Recurrence half replaced by the Dudbridge-corrected pooled SPARE effects (SPA-calibrated SE). Not drawn: the
    # look-up uses the uncorrected scan.
    stopifnot(!is.null(REC_IEB))
    d <- merge(d, REC_IEB[!duplicated(REC_IEB, by = c("CHR", "BP", "ALS"))], by = c("CHR", "BP", "ALS"), all.x = TRUE)
    d[, `:=`(B_rec = fifelse(RISK == ieb_A1, b_adj, -b_adj), SE_rec = se_adj, P_rec = p_adj)]
    d[, testable := is.finite(B_occ) & is.finite(B_rec) & !is.na(P_rec)]
    d[, same_dir := testable & B_rec > 0][, shared := testable & same_dir & P_rec < threshold]
    d[, c("ieb_A1", "b_adj", "se_adj", "p_adj") := NULL]
  }
  d <- merge(d, .off[, .(CHR, tot)], by = "CHR")[, x := BP + tot]
  d[, `:=`(y_occ = -log10(P_occ), y_rec = -log10(P_rec))]
  # Recurrence half coloured by the HR of the occurrence risk allele (not flipped):
  # oranges for HR > 1, blues for HR < 1, each graded by magnitude. The bands are mirror
  # images on the log scale (1.02 <-> 1/1.02 = 0.98, ...); the HRs here run ~0.89-1.13.
  .hr_cut <- c(1, 1.02, 1.04, 1.06, 1.10, Inf)
  .hr_up <- c("1.00-1.02", "1.02-1.04", "1.04-1.06", "1.06-1.10", "≥ 1.10")
  .hr_dn <- c("0.98-1.00", "0.96-0.98", "0.94-0.96", "0.91-0.94", "< 0.91")
  .hr_lv <- c(rev(.hr_dn), .hr_up)
  .hr_col <- setNames(c(rev(c("#9ecae1", "#6baed6", "#4292c6", "#2171b5", "#084594")),
                        c("#fdae6b", "#fd8d3c", "#f16913", "#d94801", "#8c2d04")), .hr_lv)
  d[, HR := exp(B_rec)]
  # band index from max(HR, 1/HR), so both directions index 1..5
  d[testable == TRUE, hr_band := {
    i <- findInterval(pmax(HR, 1 / HR), .hr_cut)
    factor(fifelse(HR >= 1, .hr_up[i], .hr_dn[i]), levels = .hr_lv) }]
  t <- if (rec == "raw") NEWMA_REC_TEST[set == set_name] else .ivw_test(d)
  f <- file.path(OUT, sprintf("locus_miami_%s%s%s.png", tag, if (rec == "dudbridge") "_dudbridge" else "",
                              if (genes) "_genes" else ""))
  key <- paste(PLOT_VERSION, "locus-miami-20", rec, .fp(d[, .(BP = x, P = P_occ)]),
               sum(d$P_rec, na.rm = TRUE), sum(d$B_rec, na.rm = TRUE), genes, have_genes,
               if (genes) .relabel_md5() else "", paste(NM_KNOWN, collapse = ","), paste(NM_NOVEL, collapse = ","),
               MH_SET$known_kb, MH_SET$novel_colour, paste(unlist(ms), collapse = ","), MIAMI_FUMA_JOB,
               if (genes && file.exists(MIAMI_MH_CSV)) unname(tools::md5sum(MIAMI_MH_CSV)) else "", sep = "|")
  if (!.is_current(f, key)) {
    # Recurrence labels: every lead past the Bonferroni line, and only those. The chr16 lead sits between PDILT and
    # UMOD (UMOD promoter region), so it is labelled UMOD. Others take the name in REC_MIAMI_LABELS within LOCUS_KB,
    # else the nearest protein-coding gene.
    REC_MIAMI_LABELS <- data.table(CHR = c(CHR16$CHR, 1L), BP = c(CHR16$BP, 219919846L), label = c("UMOD", "SLC30A10"))
    lab <- d[testable & P_rec < 0.05 / nrow(d)]
    lab[, label := mapply(function(c, b) {
      k <- REC_MIAMI_LABELS[CHR == c & abs(BP - b) < LOCUS_KB * 1000]
      if (nrow(k)) k$label[1] else .nearest(c, b) }, CHR, BP)]
    if (genes) {
      # Every lead, testable or not, labelled above the occurrence half. The nearest
      # gene is a position, not a claim about the causal gene.
      glab <- .gene_labels(d, tag, group = .miami_group(d$CHR, d$BP), p = "P_occ")
      # Names as in the 13-cohort labelled Manhattan: a lead in a
      # FUMA locus (or the MHC) takes the nearest drawn Manhattan label in that locus, and no
      # label where the Manhattan leaves the locus unlabelled. Leads outside its loci are left
      # unlabelled: the Miami adds no name the Manhattan does not have.
      glab[, known_by := NA_character_]
      if (file.exists(MIAMI_MH_CSV)) {
        mh <- fread(MIAMI_MH_CSV)[, grp := .miami_group(CHR, BP)]
        .pick <- function(g, c, b) {
          # outside a FUMA locus: the Manhattan's hand-added peaks within LOCUS_KB (e.g. the
          # no-rsID peaks left unlabelled there)
          m <- if (is.na(g)) mh[locus == "extra" & CHR == c & abs(BP - b) <= LOCUS_KB * 1000] else mh[grp == g]
          if (!nrow(m)) return(list(NA, FALSE, NA_character_))
          m <- m[drawn == TRUE]; if (!nrow(m)) return(list(NA_character_, TRUE, NA_character_))
          i <- which.min(abs(m$BP - b)); k <- as.character(m$known_by[i])
          list(m$label[i], TRUE, if (is.na(k) || !nzchar(k)) NA_character_ else k)   # blank in the CSV = novel
        }
        .m <- rbindlist(lapply(seq_len(nrow(glab)), function(i) as.data.table(.pick(glab$locus[i], glab$CHR[i], glab$BP[i]))))
        glab[.m[[2]], `:=`(label = .m[[1]][.m[[2]]], known_by = .m[[3]][.m[[2]]], from_manhattan = TRUE)]
      }
      # Known / novel by the same rule as the Manhattan (NM_KNOWN, NM_NOVEL, published loci
      # within MH_SET$known_kb); Manhattan labels keep the Manhattan's call. A label is known
      # if any of its leads is.
      if (!"from_manhattan" %in% names(glab)) glab[, from_manhattan := FALSE]
      glab[is.na(from_manhattan), from_manhattan := FALSE]
      glab[from_manhattan == FALSE, label := NA_character_]
      glab[from_manhattan == FALSE & !is.na(label),
           known_by := .known_by(label, CHR, BP, NM_KNOWN, NM_NOVEL, .pub_ksd_loci(MIAMI_FUMA_JOB))]
      glab[, known := any(!is.na(known_by)), by = .(CHR, label)]
      fwrite(glab[order(CHR, BP), .(CHR, BP, P_occ, P_rec, testable, rec_risk, nearest_gene, fuma_locus = locus, label,
                                    known_by, known)],
             sub("\\.png$", ".csv", f))
    }
    ytop <- max(d$y_occ, na.rm = TRUE)
    ylim_top <- ytop
    if (genes) {
      # Labels spread along the axis in staggered rows; the top panel's y-axis is extended
      # just enough for the tallest stack. .pc: one character's length as a fraction of the
      # top panel (~1.6 in of the figure goes to titles, legend and axes).
      .xmax <- max(.off$tot + .off$len)
      .pc <- ms$label_size * 0.68 / 25.4 / ((ms$height - 1.6) * ms$heights[1] / sum(ms$heights))
      L <- .tier_labels(.spread_labels(glab[!is.na(label)], .xmax,
                                       gap = .xmax * (ms$label_size * 1.15 / 25.4) / (ms$width - 0.7) / ms$label_tiers),
                        ms$label_tiers, .pc)
      L[, colour := "grey15"]   # all labels black here; known/novel stays in the CSV
      y1 <- ytop * 1.02; y2 <- ytop * 1.09
      ylim_top <- y2 * 1.005 / (0.99 - max(L$base + L$len))
      L[, y_lab := y2 * 1.005 + base * ylim_top]
    }
    xs <- scale_x_continuous(breaks = .off$mid, labels = .off$CHR, limits = c(0, max(.off$tot + .off$len)),
                             expand = expansion(mult = 0.005))
    th <- theme_classic(base_size = 10) + theme(panel.grid.major.y = element_line(colour = "grey92"))
    top <- ggplot(d, aes(x, y_occ)) +
      geom_segment(aes(xend = x, y = 0, yend = y_occ, colour = factor(CHR %% 2)), linewidth = 0.35) +
      geom_point(aes(colour = factor(CHR %% 2)), size = 1.1) +
      scale_colour_manual(values = PAL$NEWMA, guide = "none") +
      xs + scale_y_continuous(limits = c(0, ylim_top), breaks = scales::breaks_pretty()(c(0, ytop)),
                              expand = expansion(mult = c(0, if (genes) 0 else 0.04))) +
      labs(x = NULL, y = expression(Occurrence ~ -log[10](italic(p))),
           title = sprintf("%s: %d occurrence loci (p < 5e-8)", set_name, nrow(d)),
           subtitle = sprintf(paste0("Recurrence: the occurrence risk allele carries higher recurrence risk at %d of %d testable loci (sign test p = %s);\n",
                                     "weighted slope %.3f (95%% CI %.3f to %.3f), p = %s"),
                              t$same_dir, t$loci, fmt_p(t$p_sign), t$slope, t$lo, t$hi, fmt_p(t$p_weighted))) +
      th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                 plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 9))
    ymax <- max(c(d$y_rec, -log10(0.05 / nrow(d))), na.rm = TRUE) * 1.25
    bot <- ggplot(d[testable == TRUE], aes(x, y_rec)) +
      geom_hline(yintercept = -log10(0.05 / nrow(d)), colour = HL_COL, linetype = "dashed", linewidth = 0.4) +
      geom_segment(aes(xend = x, y = 0, yend = y_rec, colour = hr_band), linewidth = 0.35) +
      geom_point(aes(colour = hr_band), size = 1.1) +
      geom_point(data = d[testable == FALSE], aes(x, 0), shape = 4, size = 1, colour = "grey60", inherit.aes = FALSE) +
      # a label hangs just below the end of its lollipop; the axis is
      # reversed, so a larger y is lower on the page.
      geom_text(data = lab, aes(y = y_rec + ymax * 0.03, label = label), size = if (genes) ms$label_size else 2.6,
                fontface = "italic", vjust = 1) +
      # only the bands that occur; named values keep each band's colour fixed
      scale_colour_manual(values = .hr_col, drop = TRUE,
                          name = "Recurrence HR of the\noccurrence risk allele:",
                          guide = guide_legend(nrow = 2, override.aes = list(linewidth = 1.2, size = 2))) +
      xs + scale_y_reverse(limits = c(ymax, 0), expand = expansion(mult = c(0, 0))) +
      labs(x = "Chromosome", y = if (rec == "dudbridge") expression(atop(Recurrence ~ -log[10](italic(p)), "(Dudbridge-corrected)"))
                                  else expression(Recurrence ~ -log[10](italic(p)))) +
      th + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
    if (genes) {
      # Elbow connectors run from each lead up to its label (L, placed above); a dotted
      # riser to labels in the upper rows.
      seg <- merge(glab[!is.na(label), .(CHR, label, x, y_occ)], L, by = c("CHR", "label"))
      top <- top +
        geom_segment(data = L[base > 0], aes(x = xl, xend = xl, y = y2, yend = y_lab),
                     colour = "grey70", linewidth = 0.12, linetype = "22", inherit.aes = FALSE) +
        geom_segment(data = seg, aes(x = x, xend = x, y = y_occ, yend = y1),
                     colour = "grey75", linewidth = 0.12, inherit.aes = FALSE) +
        geom_segment(data = seg, aes(x = x, xend = xl, y = y1, yend = y2),
                     colour = "grey65", linewidth = 0.12, inherit.aes = FALSE) +
        geom_text(data = L, aes(x = xl, y = y_lab, label = label), angle = 90, hjust = 0,
                  vjust = 0.5, size = ms$label_size, fontface = "italic", colour = L$colour, inherit.aes = FALSE)
    }
    g <- top / bot + plot_layout(heights = if (genes) ms$heights else c(1.4, 1))
    if (genes) {
      ggsave(f, g, width = ms$width, height = ms$height, dpi = 300)
      ggsave(sub("\\.png$", ".pdf", f), g, width = ms$width, height = ms$height)   # vector copy
    } else ggsave(f, g, width = 13, height = 7, dpi = 300)
    .stamp(f, key)
  }
}
locus_miami(names(OCC_SETS)[1], "xaou_ldsc_primary", genes = TRUE)
