## 35_definition_paired_forest.R: supplementary figure, All of Us paired comparison of the original vs ICD-pair
## model sets (07 section 16): difference in discrimination per model (second minus first), same participants
## and outcome, paired participant-clustered bootstrap 95% CI; the plot of 07 section 16, drawn from its export.
## Reads aou_results/paired/aou_model_set_paired_<original set>_vs_<ICD-pair set>.csv.
## Writes figS_definition_paired_forest{,_eur}.{pdf,png} to report/.
## Run from ukb/ml/: Rscript reporting/35_definition_paired_forest.R   (S4_POP="EUR only" for European ancestry)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
source("reporting/config_local.R")
S4_POP <- Sys.getenv("S4_POP", "all ancestries")
pp <- read.csv(AOU_PAIRED_FILE, stringsAsFactors = FALSE)
pl <- dplyr::filter(pp, population == S4_POP) %>%
  dplyr::mutate(lab = factor(paste0(ifelse(primary, "PRIMARY: ", ""), key)),
                lab = forcats::fct_reorder(lab, delta))
g <- ggplot(pl, aes(delta, lab, colour = primary)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = delta_lo, xmax = delta_hi), width = 0.25, orientation = "y") +
  geom_point(size = 2.4) +
  facet_grid(metric ~ ., scales = "free_y", space = "free_y", labeller = labeller(metric = label_wrap_gen(22))) +
  scale_colour_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "#2166ac"), guide = "none") +
  labs(x = sprintf("Difference in discrimination: %s minus %s", pl$label_b[1], pl$label_a[1]),
       y = NULL, title = paste0("All of Us (", S4_POP, "): the same models, two UK Biobank training sets"),
       subtitle = "Same participants and outcome; paired participant-clustered bootstrap 95% CI (B = 500)") +
  theme_bw(base_size = 11) + theme(strip.text.y = element_text(angle = 0))
stem <- file.path(REPORT_DIR, paste0("figS_definition_paired_forest", if (S4_POP == "all ancestries") "" else "_eur"))
w <- 11; h <- 8
grDevices::pdf(paste0(stem, ".pdf"), width = w, height = h); print(g); invisible(dev.off())
ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 200); print(g); invisible(dev.off())
