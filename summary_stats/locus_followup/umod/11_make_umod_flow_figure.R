# Methods flow diagram of the downstream analyses of the UMOD locus (rs77924615).
# Methods only: no results appear in the boxes.
# Writes $DIR_UMOD/figures/umod_followup_flow.pdf and .png (16 cm wide). Run from this folder:
#   Rscript 11_make_umod_flow_figure.R
suppressPackageStartupMessages(library(ggplot2))
source("../config_local.R"); setwd(DIR_UMOD)
dir.create("figures", showWarnings = FALSE)

W <- 680; H <- 735                                   # drawing units; y runs downwards
PT <- 1 / ggplot2::.pt                               # geom_text size from points
COL <- list(gray   = c(fill = "#F1EFE8", line = "#5F5E5A", text = "#444441"),
            purple = c(fill = "#EEEDFE", line = "#534AB7", text = "#3C3489"),
            teal   = c(fill = "#E1F5EE", line = "#0F6E56", text = "#085041"))

# x, y = top-left corner; lines = body text, one string per line
boxes <- list(
  list(x = 120, y = 30,  w = 440, h = 56, col = "gray", centre = TRUE,
       title = "Prespecified recurrence look-up of occurrence loci",
       lines = "Lead variants tested in the AoU recurrence GWAS (Bonferroni)"),
  list(x = 190, y = 116, w = 300, h = 44, col = "gray", centre = TRUE,
       title = "rs77924615 (UMOD / PDILT)", lines = character()),
  list(x = 55, y = 232, w = 172, h = 160, col = "purple", title = "Function and eQTL",
       lines = c("Ensembl VEP, CADD", "SpliceAI", "Open Targets L2G",
                 "Kidney eQTL meta-analysis", "NephQTL2 compartments", "snATAC kidney cell types",
                 "GeneHancer, ENCODE cCREs")),
  list(x = 243, y = 232, w = 172, h = 160, col = "purple", title = "Fine-mapping, coloc",
       lines = c("Regional association", "Lead variant per trait", "coloc.abf", "SuSiE + coloc.susie",
                 "Uromodulin (3 measures)", "eGFR, occurrence, recurrence")),
  list(x = 55, y = 412, w = 172, h = 160, col = "purple", title = "Enhancer vs promoter",
       lines = c("Conditional analysis", "BioBank Japan comparison", "AoU joint models",
                 "Per-ancestry estimates")),
  list(x = 243, y = 412, w = 172, h = 160, col = "purple", title = "cis-MR",
       lines = c("Primary: r² 0.1 pruning, IVW", "Instrument-selection panel", "Lead variant: rs77924615",
                 "Circulating and urinary", "Two-instrument MR", "STROBE-MR: F, Q, Steiger")),
  list(x = 462, y = 232, w = 166, h = 160, col = "teal", title = "Recurrence models",
       lines = c("PWP, any-event, SPARE", "5-y risk by genotype", "Confounder adjustment",
                 "eGFR mediation", "Genetic models, modifiers", "Attributable fraction",
                 "Prognosis vs EAU, PRS")),
  list(x = 462, y = 412, w = 166, h = 160, col = "teal", title = "Mechanism, biology",
       lines = c("UTI as mediator", "Recurrent UTI", "rUTI GWAS look-up", "Uromodulin fingerprint",
                 "Negative control", "Serum, 24-h urine", "Rare UMOD variants")),
  list(x = 80, y = 634, w = 520, h = 60, col = "gray", centre = TRUE,
       title = "Triangulation",
       lines = "Regulatory mechanism, causal effect and clinical relevance"))

rects <- do.call(rbind, lapply(boxes, function(b)
  data.frame(xmin = b$x, xmax = b$x + b$w, ymin = H - b$y - b$h, ymax = H - b$y, col = b$col)))
txt <- do.call(rbind, lapply(boxes, function(b) {
  cx <- if (isTRUE(b$centre)) b$x + b$w / 2 else b$x + 10
  ty <- if (isTRUE(b$centre)) b$y + (if (length(b$lines)) 19 else b$h / 2) else b$y + 20
  rbind(data.frame(x = cx, y = H - ty, label = b$title, face = "bold", size = 8.5,
                   hjust = if (isTRUE(b$centre)) 0.5 else 0, col = b$col),
        if (length(b$lines)) data.frame(
          x = cx, y = H - (ty + if (isTRUE(b$centre)) 20 else 22) - 17 * (seq_along(b$lines) - 1),
          label = b$lines, face = "plain", size = 7.5, hjust = if (isTRUE(b$centre)) 0.5 else 0,
          col = b$col))
}))
containers <- data.frame(xmin = c(40, 450), xmax = c(430, 640), ymin = H - 588, ymax = H - 195,
                         lx = c(235, 545), ly = H - 213,
                         label = c("Summary-statistic analyses", "All of Us cohort"))
seg <- function(x, y, xend, yend, arrow = FALSE) data.frame(x, y = H - y, xend, yend = H - yend, arrow)
segs <- rbind(seg(340, 86, 340, 114, TRUE),
              seg(340, 160, 340, 178), seg(235, 178, 545, 178),
              seg(235, 178, 235, 193, TRUE), seg(545, 178, 545, 193, TRUE),
              seg(235, 588, 235, 612), seg(545, 588, 545, 612), seg(235, 612, 545, 612),
              seg(340, 612, 340, 632, TRUE))
fill_of <- function(k) sapply(COL[k], `[[`, "fill")
line_of <- function(k) sapply(COL[k], `[[`, "line")
text_of <- function(k) sapply(COL[k], `[[`, "text")
arw <- arrow(length = unit(1.6, "mm"), type = "open")

p <- ggplot() +
  geom_rect(data = containers, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, colour = "grey55", linewidth = 0.3, linetype = "22") +
  geom_text(data = containers, aes(lx, ly, label = label), fontface = "bold", size = 8.5 * PT,
            colour = "grey20") +
  geom_segment(data = segs[!segs$arrow, ], aes(x, y, xend = xend, yend = yend),
               colour = "grey35", linewidth = 0.35) +
  geom_segment(data = segs[segs$arrow, ], aes(x, y, xend = xend, yend = yend),
               colour = "grey35", linewidth = 0.35, arrow = arw) +
  geom_rect(data = rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = fill_of(rects$col), colour = line_of(rects$col), linewidth = 0.3) +
  geom_text(data = txt, aes(x, y, label = label, hjust = hjust), fontface = txt$face,
            size = txt$size * PT, colour = text_of(txt$col), vjust = 0.5) +
  coord_fixed(xlim = c(0, W), ylim = c(0, H), expand = FALSE) +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA))

ggsave("figures/umod_followup_flow.pdf", p, width = 16, height = 16 * H / W, units = "cm",
       device = "pdf")
ggsave("figures/umod_followup_flow.png", p, width = 16, height = 16 * H / W, units = "cm", dpi = 300)
cat("wrote figures/umod_followup_flow.{pdf,png}\n")
