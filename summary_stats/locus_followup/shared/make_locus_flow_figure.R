# PDF/PNG of the generic locus follow-up flow diagram, drawn from DIR_FIGURES/locus_followup/locus_followup_spec.json
# (written by make_locus_flow.py), in the style of umod/11_make_umod_flow_figure.R.
# Writes DIR_FIGURES/locus_followup/locus_followup_flow.pdf and .png (16 cm wide). Run from this folder:
#   python3 make_locus_flow.py && Rscript make_locus_flow_figure.R
source("../config_local.R"); setwd(file.path(DIR_FIGURES, "locus_followup"))
suppressPackageStartupMessages({ library(ggplot2); library(jsonlite) })
sp <- fromJSON("locus_followup_spec.json", simplifyVector = FALSE)
W <- sp$W; H <- sp$H; L0 <- sp$LINE0; ST <- sp$STEP
PT <- 1 / ggplot2::.pt
hex <- function(k, i) paste0("#", sp$COL[[k]][[i]])

rects <- do.call(rbind, lapply(sp$boxes, function(b)
  data.frame(xmin = b$x, xmax = b$x + b$w, ymin = H - b$y - b$h, ymax = H - b$y,
             fill = hex(b$col, 1), line = hex(b$col, 2))))
txt <- do.call(rbind, lapply(sp$boxes, function(b) {
  ctr <- isTRUE(b$centre); lines <- unlist(b$lines)
  cx <- if (ctr) b$x + b$w / 2 else b$x + 10
  ty <- if (ctr) b$y + (if (length(lines)) b$h / 2 - 9 else b$h / 2) else b$y + 20
  rbind(data.frame(x = cx, y = H - ty, label = b$title, face = "bold", size = 8.5, hjust = if (ctr) 0.5 else 0,
                   colour = hex(b$col, 3)),
        if (length(lines)) data.frame(
          x = cx, y = H - (if (ctr) ty + 20 else b$y + L0) - ST * (seq_along(lines) - 1),
          label = lines, face = "plain", size = 7.5, hjust = if (ctr) 0.5 else 0, colour = hex(b$col, 3)))
}))
cont <- do.call(rbind, lapply(sp$containers, function(c)
  data.frame(xmin = c$x, xmax = c$x + c$w, ymin = H - c$y - c$h, ymax = H - c$y, lx = c$lx, ly = H - c$y - 18,
             label = c$label)))
segs <- do.call(rbind, lapply(sp$segs, function(s)
  data.frame(x = s[[1]], y = H - s[[2]], xend = s[[3]], yend = H - s[[4]], arrow = s[[5]])))
arw <- arrow(length = unit(1.6, "mm"), type = "open")

p <- ggplot() +
  geom_rect(data = cont, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, colour = "grey55", linewidth = 0.3, linetype = "22") +
  geom_text(data = cont, aes(lx, ly, label = label), fontface = "bold", size = 8.5 * PT, colour = "grey20") +
  geom_segment(data = segs[!segs$arrow, ], aes(x, y, xend = xend, yend = yend), colour = "grey35", linewidth = 0.35) +
  geom_segment(data = segs[segs$arrow, ], aes(x, y, xend = xend, yend = yend), colour = "grey35", linewidth = 0.35,
               arrow = arw) +
  geom_rect(data = rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = rects$fill, colour = rects$line, linewidth = 0.3) +
  geom_text(data = txt, aes(x, y, label = label, hjust = hjust), fontface = txt$face, size = txt$size * PT,
            colour = txt$colour, vjust = 0.5) +
  coord_fixed(xlim = c(0, W), ylim = c(0, H), expand = FALSE) +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA))

ggsave("locus_followup_flow.pdf", p, width = 16, height = 16 * H / W, units = "cm", device = "pdf")
ggsave("locus_followup_flow.png", p, width = 16, height = 16 * H / W, units = "cm", dpi = 300)
cat("wrote locus_followup_flow.{pdf,png}\n")
