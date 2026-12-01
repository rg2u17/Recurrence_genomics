# Figures for the SLC30A10 locus (rs4846607), laid out as the UMOD figures
# (../umod/08_rs77924615_followup.Rmd, chunk "figures"; A4 portrait).
#   Figure 1 (figures/slc30a10_figure1_locus): regional association, rs4846607 +/- 250 kb, one track per trait
#     A recurrence, AoU pooled SPARE (primary recurrence GWAS)   B occurrence, MVP EUR
#     C occurrence, UKB WGS EUR   D serum calcium (UK Biobank)   E whole-blood manganese (Moksnes 2024)
#     + RefSeq Select gene track. Colour: r2 with rs4846607, UK Biobank LD (PolyFun, ~337,000 unrelated British-
#     ancestry participants), as UMOD figure 4a; track names in a strip on the left.
#   Figure 2 (figures/slc30a10_figure2_recurrence)
#     Every rs4846607 estimate is per copy of the RISK allele G (the AoU files count A, so HR(G) = 1/HR(A) and
#     beta(G) = -beta(A), CIs swapped). Other variants per the allele named.
#     A cumulative recurrences by genotype   B recurrence HR by genotype (AG and GG vs AA)
#     C rs4846607 alone and jointly with each other regional signal (AoU EUR, PWP, EAU-adjusted)
#     D calcium axis by genotype (AoU WGS participants, SD per copy of G; EUR and all ancestries)
#     E stone haplotype vs manganese signal: rs4846607-G and rs6541114-T alone and fitted jointly
#     F cis-MR (primary: LD-pruned r2 <= 0.1, random-effects IVW, UK Biobank LD; EUR outcomes), plus the
#       conditional Wald ratio for the manganese lead with the rs4846607 haplotype held fixed
# Inputs: DIR_SLC region files, AoU aggregate outputs of aou/notebooks/16_slc30a10 (data_ours/), results of steps
# 10-11. Outputs: DIR_SLC/figures/slc30a10_figure{1_locus,2_recurrence}.{pdf,png}. Aggregate results only.
# Run from this folder: Rscript 17_make_slc30a10_figures.R
source("../config_local.R"); CODE_DIR <- getwd(); setwd(DIR_SLC)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(jsonlite) })
dir.create("figures", showWarnings = FALSE)
# PDF through macOS quartz so the arrows and the "less than or equal" sign render (no cairo/XQuartz here)
QPDF <- function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
# Figure 1 window: cropped to the area of interest, 219.80 Mb to the end of EPRS1 inclusive
# (RefSeq Select EPRS1 txEnd 220,046,505, + 5 kb)
LEAD <- 219919846L; MN <- 219900937L; LO <- 219800000L; HI <- 220046505L + 5000L; XL <- c(LO, HI) / 1e6
TH <- theme_bw(base_size = 7.5) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 8, face = "bold"),
        legend.key.size = unit(0.25, "cm"), plot.margin = margin(3, 3, 3, 3))
mlp_z <- function(z) -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)
# per copy of G from estimates per copy of A
flip_hr <- function(d) d[, c("hr", "lo", "hi") := .(1 / hr, 1 / hi, 1 / lo)]
flip_b <- function(d) d[, c("beta", "lo", "hi") := .(-beta, -hi, -lo)]

# ---------------------------------------------------------------- Figure 1: locus
# r2 with rs4846607 from the UK Biobank LD matrix (max over alleles at a position)
ukb_pv <- fread("data_public/ukb_ld/ukb_ld_slc30a10_region.pvar", skip = "#CHROM"); setnames(ukb_pv, 1:5, c("chr", "bp", "id", "ref", "alt"))
ukb_M <- matrix(readBin("data_public/ukb_ld/ukb_ld_slc30a10_region.ld.bin", "numeric", n = nrow(ukb_pv)^2, size = 4), nrow(ukb_pv))
lead_i <- which(ukb_pv$bp == LEAD); stopifnot(length(lead_i) == 1)
ld <- data.table(bp = ukb_pv$bp, r2 = ukb_M[, lead_i]^2)[is.finite(r2), .(r2 = max(r2)), by = bp]
TR <- list(
  "Recurrence\nAoU pooled TA" =
    fread("data_ours/aou_spare_pooled_export.region.tsv")[, .(bp = position, mlp = -log10(p))],
  "Occurrence\nMVP EUR" = fread("data_ours/occ_mvp_eur.region.tsv")[, .(bp = POSITION, mlp = mlp_z(BETA / SE))],
  "Occurrence\nUKB EUR" = fread("data_ours/occ_ukb_wgs_eur.region.tsv")[, .(bp = POSITION, mlp = mlp_z(BETA / SE))],
  "Serum calcium\nUKB" =
    fread("data_public/GCST90468065.region.tsv")[, .(bp = base_pair_location, mlp = mlp_z(beta / standard_error))],
  "Blood manganese\nMoksnes 2024" = fread("data_public/manganese.region.std.tsv")[, .(bp, mlp = mlp_z(beta / se))])
reg <- rbindlist(lapply(names(TR), function(t) TR[[t]][bp >= LO & bp <= HI, .(mlp = max(mlp)), by = bp][, trait := t]))
reg[ld, r2 := i.r2, on = "bp"]
reg[, trait := factor(trait, names(TR))]
VL <- data.table(bp = c(LEAD, MN), lab = c("rs4846607", "rs6541114 (manganese lead)"), lt = c("dashed", "dotted"))
# each track's name is a grey label panel on the far left, outside the -log10(p) axis title (as UMOD 4a)
STRIP <- theme(plot.margin = margin(1, 3, 1, 0))
f1_lab <- function(txt) ggplot() + annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "grey92") +
  annotate("text", x = 0.5, y = 0.5, label = txt, size = 7.5 / .pt, lineheight = 0.9) +   # horizontal, 7.5 pt
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_void() + theme(plot.margin = margin(1, 1, 1, 3))
f1_tracks <- lapply(levels(reg$trait), function(tr) { .d <- reg[trait == tr]
  ggplot(.d[order(!is.na(r2), r2)][, strip := tr], aes(bp / 1e6, mlp, colour = r2)) +
    { if (max(.d$mlp, na.rm = TRUE) > -log10(5e-8) && -log10(5e-8) / max(.d$mlp, na.rm = TRUE) > 0.05)   # genome-wide
        # significance line: only where the axis reaches it and it sits clear of the floor (not circulating uromodulin / eGFR)
        geom_hline(yintercept = -log10(5e-8), linetype = "dashed", colour = "#B2182B", linewidth = 0.35) } +
    geom_vline(data = VL, aes(xintercept = bp / 1e6, linetype = lt), colour = "grey50", show.legend = FALSE) +
    scale_linetype_identity() +
    geom_point(size = 0.45) +
    scale_colour_viridis_c(name = expression(r^2 ~ "with rs4846607 (UK Biobank LD)"), na.value = "grey80",
                           limits = c(0, 1), option = "plasma", end = 0.9) +
    scale_x_continuous(limits = XL, expand = expansion(0)) +
    scale_y_continuous(breaks = scales::breaks_pretty(3), expand = expansion(c(0.04, 0.12))) +
    labs(x = NULL, y = expression(-log[10](p))) + TH +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.y = element_text(size = 6.5)) + STRIP })
f1_tracks[[1]] <- f1_tracks[[1]] +
  annotate("text", x = LEAD / 1e6, y = Inf, label = "rs4846607", hjust = -0.08, vjust = 1.4, size = 2.6, colour = "grey30") +
  annotate("text", x = MN / 1e6, y = Inf, label = "rs6541114", hjust = 1.08, vjust = 1.4, size = 2.6, colour = "grey30")

genes <- as.data.table(fromJSON("data_public/ucsc_refseq_region.json")$ncbiRefSeqSelect)
genes <- genes[txEnd > LO & txStart < HI & !grepl("^(LOC|LINC)", name2)][order(txStart)]
genes[, `:=`(s = pmax(txStart, LO), e = pmin(txEnd, HI))]
pad <- 0.035 * (HI - LO); row_end <- numeric(0); genes[, row := NA_integer_]
for (i in seq_len(nrow(genes))) {
  r <- which(row_end < genes$s[i] - pad)[1]
  if (is.na(r)) { r <- length(row_end) + 1L; row_end[r] <- -Inf }
  genes$row[i] <- r; row_end[r] <- max(genes$e[i], (genes$s[i] + genes$e[i]) / 2 + pad)
}
exons <- genes[, .(xs = as.integer(strsplit(exonStarts, ",")[[1]]), xe = as.integer(strsplit(exonEnds, ",")[[1]])),
               by = .(name2, row)][xe > LO & xs < HI]
genes[, lab := sprintf("%s %s", name2, ifelse(strand == "+", "→", "←"))]
f1_genes <- ggplot(genes) +
  geom_vline(data = VL, aes(xintercept = bp / 1e6, linetype = lt), colour = "grey50") + scale_linetype_identity() +
  geom_segment(aes(x = s / 1e6, xend = e / 1e6, y = -row, yend = -row), linewidth = 0.4, colour = "grey25") +
  geom_rect(data = exons, aes(xmin = pmax(xs, LO) / 1e6, xmax = pmin(xe, HI) / 1e6, ymin = -row - 0.18, ymax = -row + 0.18),
            fill = "grey25", colour = NA) +
  geom_label(aes(x = pmin(pmax((s + e) / 2, LO + 1.5 * pad), HI - 1.5 * pad) / 1e6, y = -row - 0.45, label = lab,
                 fontface = ifelse(name2 == "SLC30A10", "bold", "italic")),
             size = 2.6, vjust = 1, fill = "white", linewidth = 0, label.padding = unit(0.1, "lines")) +
  scale_x_continuous(limits = XL, expand = expansion(0)) +
  scale_y_continuous(limits = c(-max(genes$row) - 0.9, -0.6)) +
  labs(x = "chr1 position (Mb, GRCh38)", y = NULL) + TH +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank()) + STRIP
f1_cells <- c(unlist(lapply(seq_along(f1_tracks), function(i) list(f1_lab(levels(reg$trait)[i]), f1_tracks[[i]])),
                     recursive = FALSE), list(f1_lab("Genes"), f1_genes))
fig1 <- wrap_plots(f1_cells, ncol = 2, widths = c(0.135, 1),
                   heights = c(rep(1, length(f1_tracks)), 0.3 + 0.3 * max(genes$row))) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = list(c(rbind(LETTERS[seq_along(f1_tracks)], ""), "", ""))) &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 9)) &
  guides(colour = guide_colourbar(barwidth = unit(5, "cm"), barheight = unit(0.3, "cm"), title.vjust = 0.8))
# same track height as UMOD 4a: 1.2 in of legend/axis + 0.65 in per unit of panel height
F1_H <- 1.2 + 0.65 * (length(f1_tracks) + 0.3 + 0.3 * max(genes$row))
ggsave("figures/slc30a10_figure1_locus.pdf", fig1, width = 8.27, height = F1_H, device = QPDF)
ggsave("figures/slc30a10_figure1_locus.png", fig1, width = 8.27, height = F1_H, dpi = 300)

# ---------------------------------------------------------------- Figure 2
fx <- function() scale_x_log10(breaks = scales::breaks_pretty(5))
PWP <- "Cox, per-event stratified, EAU-adjusted"
POPL <- c("EUR (primary)" = "EUR", AFR = "AFR", AMR = "AMR", EAS = "EAS", "All ancestries (ancestry-adjusted)" = "Trans-ancestry")
cm <- fread("data_ours/slc30a10_conditional_models_aou.csv")[model == PWP]

# Figure 2 mirrors UMOD figure 4b: A cumulative recurrences by genotype, B recurrence HR by genotype (AG and GG vs AA),
# then panels C-F. A and B need aou/notebooks/16_slc30a10 sections 2b/2c; without those files each shows a placeholder.
.placeholder <- function(title, txt) ggplot() +
  annotate("text", x = 0, y = 0, label = paste0(title, "\n", txt), size = 2.6, colour = "grey40") +
  theme_void() + theme(panel.border = element_rect(fill = NA, colour = "grey80"), plot.margin = margin(12, 3, 3, 12))
GCOL <- c(`0` = "#c6dbef", `1` = "#4292c6", `2` = "#08306b")   # copies of G (risk allele): AA, AG, GG
MCF_F <- c(ta = "data_ours/slc30a10_mcf_all_aou.csv", eur = "data_ours/slc30a10_mcf_aou.csv")
MCF_F <- MCF_F[file.exists(MCF_F)]
pMCF <- if (length(MCF_F)) {
  mc <- fread(MCF_F[[1]])[time <= 5][, copies := factor(copies_G, 0:2)]
  ggplot(mc, aes(time, est, colour = copies, fill = copies)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + geom_step(linewidth = 0.45) +
    scale_colour_manual(values = GCOL, aesthetics = c("colour", "fill")) +
    labs(x = "Years since the index stone", y = "Mean cumulative recurrences", colour = "Copies of G", fill = "Copies of G",
         title = sprintf("Cumulative recurrences by genotype (%s)", if (names(MCF_F)[1] == "ta") "trans-ancestry" else "EUR")) +
    TH + theme(legend.position = c(0.2, 0.78))
} else .placeholder("Cumulative recurrences by genotype", "awaiting 16_slc30a10 sections 2b / 2c")
GT_F <- "data_ours/slc30a10_genotype_by_ancestry_aou.csv"
pGT <- if (file.exists(GT_F)) {
  gt5 <- fread(GT_F)[!population %in% c("SAS", "MID")]   # too few to estimate
  gt5 <- gt5[population %in% gt5[is.finite(hr), unique(population)]]   # drop rows with no estimate (EAS)
  gt5[, pop := fcase(grepl("^All", population), "Trans-ancestry", population == "Fixed-effect meta", "Fixed-effect meta",
                     default = population)]
  gt5 <- gt5[pop != "Fixed-effect meta"]   # fixed-effect meta not plotted, as UMOD 4b
  # top to bottom: trans-ancestry, EUR, then the other ancestries; levels run bottom-up
  POPB5 <- rev(c("Trans-ancestry", "EUR", sort(setdiff(unique(gt5$pop), c("Trans-ancestry", "EUR")))))
  gt5[, `:=`(pop = factor(pop, POPB5), gt = factor(sub(" vs AA", "", comparison), c("GG", "AG")))]   # GG first: dodge draws it lower
  ggplot(gt5, aes(hr, pop, colour = gt)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5), size = 0.2, linewidth = 0.4) +
    scale_colour_manual(values = c(AG = "#4292c6", GG = "#08306b"), name = "vs AA", breaks = c("AG", "GG")) + fx() +
    labs(x = "Recurrence HR vs AA", y = NULL, title = "Recurrence HR by genotype") + TH + theme(legend.position = "bottom")
} else .placeholder("Recurrence HR by genotype", "awaiting 16_slc30a10 section 2c")

# pA (built, not placed in figure 2): recurrence HR per copy of G by ancestry: AoU PWP + EAU (rs4846607 alone, the rs6541114 pair's sample) and
#    the SPARE GWAS (log_HR_approx is per G, the A2 allele: HR(G) = exp(log_HR_approx); cf. 09_susie_slc30a10.R)
a1 <- cm[pair == "rs4846607 + rs6541114" & fit == "alone" & term == "rs4846607",
         .(pop = POPL[population], hr, lo, hi, src = "PWP")]
flip_hr(a1)
a2 <- rbindlist(lapply(c("EUR", "AFR", "AMR", "EAS", "POOLED"), function(k) {
  d <- fread(sprintf("data_ours/aou_spare_%s.region.tsv", k))[BP == LEAD]
  d[, .(pop = if (k == "POOLED") "Trans-ancestry" else k, hr = exp(log_HR_approx),
        lo = exp(log_HR_approx - 1.96 * log_HR_approx_SE), hi = exp(log_HR_approx + 1.96 * log_HR_approx_SE),
        src = "SPARE GWAS")]
}))
pA_d <- rbind(a1, a2)[, `:=`(pop = factor(pop, rev(c("EUR", "AFR", "AMR", "EAS", "Trans-ancestry"))),
                             src = factor(src, c("PWP", "SPARE GWAS")))]
pA <- ggplot(pA_d, aes(hr, pop, colour = src, shape = src)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.55), size = 0.15, linewidth = 0.35) +
  scale_colour_manual(values = c("black", "#4C72B0"), name = NULL) + scale_shape_manual(values = c(15, 16), name = NULL) +
  fx() + labs(x = "Recurrence HR per copy of G", y = NULL, title = "Recurrence by genetic ancestry") + TH +
  theme(legend.position = "bottom")

# pB (panel C): rs4846607 alone and jointly with each distinct regional signal (EUR, PWP + EAU). rs3011 and rs12080020
#    (r2 0.85 and 0.99, same haplotype) and the manganese proxy rs1776029 are left out.
SEC <- c(rs6541114 = "rs6541114-T (Mn lead)", rs2795312 = "rs2795312-T (EPRS1 eQTL)",
         rs5030754 = "rs5030754-T (EPRS1, 2nd signal)", rs72740985 = "rs72740985-C (219.94 Mb)")
b1 <- cm[population == "EUR (primary)" & pair %in% paste("rs4846607 +", names(SEC))]
b1[, second := sub("rs4846607 \\+ ", "", pair)]
pB_d <- rbind(
  b1[term == "rs4846607" & fit == "alone" & second == "rs6541114", .(row = "rs4846607 alone", what = "rs4846607-A", hr, lo, hi)],
  b1[fit == "joint", .(row = paste("with", SEC[second]), what = ifelse(term == "rs4846607", "rs4846607-A", "Other variant"), hr, lo, hi)],
  fread("data_ours/slc30a10_conditional_multi_aou.csv")[model == PWP & population == "EUR (primary)" & fit == "joint" &
    set == "rs4846607 + rs6541114 + rs2795312 + rs5030754" & term == "rs4846607",
    .(row = "with all three distinct signals", what = "rs4846607-A", hr, lo, hi)])
pB_d[what == "rs4846607-A", c("hr", "lo", "hi", "what") := .(1 / hr, 1 / hi, 1 / lo, "rs4846607-G")]
# one point per row: rs4846607-G's HR alone and adjusted for each regional signal; the other variants' own
# (adjusted) HRs are not plotted
pB_d <- pB_d[what == "rs4846607-G"]
pB_d[, row := sub("^with ", "Adjusted for ", sub("^rs4846607 alone$", "Alone", row))]
pB_d[row == "Adjusted for all three distinct signals", row := "Adjusted for the Mn lead and both EPRS1 signals"]
pB_d[, row := factor(row, rev(unique(row)))]
pB <- ggplot(pB_d, aes(hr, row)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.2, linewidth = 0.4) + fx() +
  labs(x = "Recurrence HR per copy of G", y = NULL, title = "Recurrence risk adjusting rs4846607\nfor known SLC30A10 signals") + TH

# pC (panel D): calcium axis by genotype, SD per copy of G (all AoU WGS participants; flipped from the A-coded file)
LAB <- c("Serum calcium (mg/dL)" = "Serum calcium", "Albumin-adjusted calcium (mg/dL)" = "Albumin-adjusted calcium",
         "Ionised calcium (mmol/L)" = "Ionised calcium", "Intact PTH (pg/mL)" = "PTH",
         "25-hydroxyvitamin D (ng/mL)" = "25-hydroxyvitamin D", "1,25-dihydroxyvitamin D (pg/mL)" = "1,25-dihydroxyvitamin D",
         "Phosphate (mg/dL)" = "Phosphate", "Alkaline phosphatase (U/L)" = "Alkaline phosphatase",
         "eGFR (mL/min/1.73m2)" = "eGFR", "24-h urine calcium (mg/24 h)" = "24-h urine calcium",
         "Spot urine calcium/creatinine (mg/mg)" = "Spot urine calcium/creatinine")
lb <- fread("data_ours/slc30a10_labs_by_genotype_aou.csv")
pC_d <- lb[sample == "All WGS participants" & scale == "SD (inverse-normal)" & snp == "rs4846607" & analyte %in% names(LAB) &
           population %in% c("EUR (primary)", "All ancestries (ancestry-adjusted)")]
flip_b(pC_d)
pC_d[, `:=`(an = factor(LAB[analyte], rev(LAB)), pop = factor(POPL[population], c("EUR", "Trans-ancestry")))]
pC <- ggplot(pC_d, aes(beta, an, colour = pop)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.55), size = 0.12, linewidth = 0.35) +
  scale_colour_manual(values = c(EUR = "#4C72B0", `Trans-ancestry` = "black"), name = NULL) +
  labs(x = "Difference in SD per copy of G", y = NULL, title = "Effect of rs4846607 on calcium") + TH +
  theme(legend.position = "bottom")

# pD (panel E): which signal owns the lab effects: rs4846607-G and rs6541114-T, alone and jointly (same participants)
JL <- c("Albumin-adjusted calcium (mg/dL)" = "Albumin-adjusted calcium", "Intact PTH (pg/mL)" = "PTH",
        "Alkaline phosphatase (U/L)" = "Alkaline phosphatase", "eGFR (mL/min/1.73m2)" = "eGFR")
jt <- fread("data_ours/slc30a10_labs_joint_aou.csv")
pD_d <- jt[sample == "All WGS participants" & grepl("^SD", scale) & pair == "rs4846607 + rs6541114" & analyte %in% names(JL) &
           population %in% c("EUR (primary)", "All ancestries (ancestry-adjusted)")]
pD_d[snp == "rs4846607", c("beta", "lo", "hi") := .(-beta, -hi, -lo)]
pD_d[, `:=`(an = factor(JL[analyte], rev(JL)), pop = factor(POPL[population], c("EUR", "Trans-ancestry")),
            snpl = factor(ifelse(snp == "rs4846607", "rs4846607-G (stone risk haplotype)", "rs6541114-T (manganese lead)"),
                          c("rs4846607-G (stone risk haplotype)", "rs6541114-T (manganese lead)")),
            fitl = factor(ifelse(model == "joint", "Fitted jointly", "Alone"), c("Alone", "Fitted jointly")))]
pD_d[, grp := interaction(fitl, snpl)]
pD <- ggplot(pD_d, aes(beta, an, colour = snpl, shape = fitl, group = grp)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.75), size = 0.3, linewidth = 0.35, fill = "white") +
  facet_wrap(~pop, nrow = 1) + scale_x_continuous(breaks = c(-0.04, 0, 0.04)) +
  scale_colour_manual(values = c("black", "#D55E00"), name = NULL) + scale_shape_manual(values = c(21, 16), name = NULL) +
  labs(x = "Difference in SD per copy", y = NULL,
       title = "rs4846607 vs rs6541114 (Mn lead, Moksnes et al. 2024)") + TH +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "cm"),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        panel.spacing.x = unit(0.8, "lines"))

# pE (panel F): cis-MR, primary method, per SD higher exposure; manganese also with the rs4846607 haplotype held fixed
OUT <- c("Recurrence, AoU EUR SPARE" = "Recurrence, AoU EUR", "Occurrence, MVP EUR" = "Occurrence, MVP EUR",
         "Occurrence, UKB WGS EUR" = "Occurrence, UKB EUR", "Occurrence, AoU EUR" = "Occurrence, AoU EUR",
         "Occurrence, FinnGen R12" = "Occurrence, FinnGen R12")
e1 <- rbind(fread("results/slc30a10_cis_mr_manganese_ukb.csv"), fread("results/slc30a10_cis_mr_calcium_ukb.csv"), fill = TRUE)[
  primary == TRUE, .(out = OUT[outcome], ex = ifelse(grepl("manganese", exposure), "Blood manganese", "Serum calcium"),
                     est = "IVW", ratio, lo, hi)]
TRO <- c(rec_eur = "Recurrence, AoU EUR", occ_mvp = "Occurrence, MVP EUR", occ_ukb = "Occurrence, UKB EUR",
         occ_finngen = "Occurrence, FinnGen R12")
e2 <- fread("results/slc30a10_joint_two_signals_ukb.csv")[trait %in% names(TRO) & !is.na(cond_wald_ratio),
  .(out = TRO[trait], ex = "Blood manganese", est = "Manganese lead, rs4846607 held fixed",
    ratio = cond_wald_ratio, lo = cond_wald_lo, hi = cond_wald_hi)]
pE_d <- rbind(e1, e2)[, `:=`(out = factor(out, rev(unique(OUT))),
                             est = factor(est, c("IVW", "Manganese lead, rs4846607 held fixed")))]
stopifnot(!anyNA(pE_d$out))
pE <- ggplot(pE_d, aes(ratio, out, colour = est)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.12, linewidth = 0.35) +
  facet_wrap(~ex, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = c("#08519c", "#D55E00"), name = NULL) +
  scale_x_log10(breaks = function(l) if (max(l) > 5) c(0.5, 1, 2, 5, 10, 30, 100) else c(0.8, 0.9, 1, 1.1, 1.2, 1.3),
                labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE)) +
  labs(x = "HR (recurrence) or OR (occurrence) per 1 SD genetically higher exposure",
       y = NULL, title = "Mendelian randomisation") + TH +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold"))

W <- function(p) wrap_elements(full = p)
# Panels: A curves, B genotype HRs, C regional signals, D calcium axis, E haplotype vs manganese (full width), F MR.
fig2 <- (W(pMCF) | W(pGT)) / ((W(pB) | W(pC)) + plot_layout(widths = c(1, 1))) / W(pD) / W(pE) +
  plot_layout(heights = c(0.75, 1.05, 0.85, 0.75)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 10))
ggsave("figures/slc30a10_figure2_recurrence.pdf", fig2, width = 8.27, height = 11.69, device = QPDF)
ggsave("figures/slc30a10_figure2_recurrence.png", fig2, width = 8.27, height = 11.69, dpi = 300)
cat("wrote figures/slc30a10_figure1_locus.{pdf,png} and figures/slc30a10_figure2_recurrence.{pdf,png}\n")
