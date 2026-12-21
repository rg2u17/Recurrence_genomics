## 28_instability_all_models.R: supplementary figure, instability summary of every model with an instability run,
## both recurrence definitions, UK Biobank held-out test split, from aggregate results only.
## A: MAPE per model; B: % of test intervals moved to another tier by > 20% of refits. Models with fewer than
## 100 test intervals are drawn hollow and flagged (not interpretable).
## Reads cache_<def>/26_instability_overall_<key>[_oob].csv and 26_instability_by_tier_<key>[_oob].csv
## (R/run_instability.R). Writes figS_instability_allmodels.{pdf,png} and figS_instability_allmodels.csv to report/.
## Run from ukb/ml/: Rscript reporting/28_instability_all_models.R
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
source("reporting/config_local.R")
OUT <- REPORT_DIR
pdf_dev <- function(filename, width, height, ...) grDevices::quartz(file = filename, type = "pdf", width = width, height = height)
DEFS <- c(icd_pair = "ICD-pair definition", original = "Original definition")
MIN_N <- 100

lab_key <- function(k) {
  learner <- dplyr::case_when(startsWith(k, "pwp_gt") ~ "PWP gap-time", startsWith(k, "xgb_ag") ~ "XGBoost-AG",
                              startsWith(k, "xgb") ~ "XGBoost", startsWith(k, "rf") ~ "Random forest",
                              startsWith(k, "glm") ~ "Logistic regression", TRUE ~ k)
  prs <- ifelse(grepl("_prs", k), " + PRS", "")
  st  <- sub("^.*from_event([0-9A-Za-z]+)_.*$", "\\1", k)
  st  <- ifelse(grepl("from_event", k), ifelse(st == "Any", "any stone", paste0("stone ", st)), NA)
  kk  <- ifelse(grepl("rec_def", k), sub("^.*rec_def([0-9]).*$", "\\1", k), NA)
  ifelse(is.na(st), paste0(learner, prs, " (recurrent event)"),
         paste0(learner, prs, ", from ", st, ", ≥ ", kk, " further"))
}
grp_key <- function(k) dplyr::case_when(grepl("_ag(_oob)?$", k) ~ "Recurrent-event models",
                                        grepl("eventAny", k) ~ "Pooled any-stone models",
                                        TRUE ~ "Per-stone models")

rows <- list()
for (s in names(DEFS)) {
  cache <- UKB_SETS[[s]]$cache
  for (f in list.files(cache, "^26_instability_overall_.*[.]csv$", full.names = TRUE)) {
    tag <- sub("^26_instability_overall_", "", sub("[.]csv$", "", basename(f)))
    o <- read.csv(f) %>% filter(split == "test")
    t <- read.csv(file.path(cache, sub("overall", "by_tier", basename(f)))) %>% filter(split == "test")
    gt <- function(z) { v <- t$pct_tier_change_gt20[t$tier0 == z]; if (length(v)) v[1] else NA_real_ }
    rows[[length(rows) + 1]] <- tibble(def = DEFS[[s]], tag, key = sub("_oob$", "", tag),
      scheme = ifelse(grepl("_oob$", tag), "out-of-bag", "bootstrap"),
      B = round(o$mean_n_models), n = o$n_intervals, mape = o$mean_mape, width = o$mean_width95,
      moved = o$pct_tier_change_gt20, low = gt("low"), mid = gt("intermediate"), high = gt("high"))
  }
}
D <- bind_rows(rows) %>%
  mutate(model = lab_key(key), group = factor(grp_key(tag), c("Recurrent-event models", "Pooled any-stone models", "Per-stone models")),
         small = n < MIN_N, def = factor(def, DEFS),
         label = paste0(model, ifelse(small, paste0("  [n = ", n, "]"), "")))
write.csv(D %>% select(-label), file.path(OUT, "figS_instability_allmodels.csv"), row.names = FALSE)

ord <- D %>% group_by(label, group) %>% summarise(m = mean(mape), .groups = "drop") %>% arrange(group, desc(m))
D <- D %>% mutate(label = factor(label, unique(ord$label)))
DC <- c(`ICD-pair definition` = "#1f78b4", `Original definition` = "#7f7f7f")
th <- theme_bw(base_size = 10.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "grey93"),
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold"), strip.background = element_rect(fill = "grey95"),
        legend.position = "bottom", plot.title = element_text(face = "bold", size = 11))
pd <- position_dodge(width = 0.6)
p1 <- ggplot(D, aes(mape, label, colour = def)) +
  geom_point(aes(shape = small), position = pd, size = 2.3, stroke = 0.9) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") +
  scale_colour_manual(values = DC, name = NULL) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Mean absolute prediction error (5-year risk)", y = NULL, title = "A  Prediction instability") +
  th + theme(strip.text.y = element_blank())
p2 <- ggplot(D, aes(moved / 100, label, colour = def)) +
  geom_point(aes(shape = small), position = pd, size = 2.3, stroke = 0.9) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") +
  scale_colour_manual(values = DC, name = NULL) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(14)) +
  scale_x_continuous(limits = c(0, 1.03), breaks = seq(0, 1, 0.25), labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
  labs(x = "Test intervals moved to another tier by > 20% of refits", y = NULL, title = "B  Classification instability") +
  th + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
p <- (p1 | p2) + plot_layout(widths = c(1, 1), guides = "collect") +
  plot_annotation(title = "Prediction instability of every model assessed, UK Biobank held-out test split",
                  caption = paste0("Primary PWP model and logistic regressions: 200 bootstrap refits. Random forest and XGBoost: 100 or 200 out-of-bag refits ",
                                   "(a participant's prediction is taken only from refits that did not draw them).\n",
                                   "Hollow points: fewer than ", MIN_N, " test intervals (n shown); not interpretable. ",
                                   "Tiers are each model's own low / intermediate / high cut-offs (sensitivity and specificity ≥ 90%), re-derived in every refit."),
                  theme = theme(plot.title = element_text(face = "bold", size = 13),
                                plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey25"))) &
  theme(legend.position = "bottom")
H <- 2 + 0.27 * nlevels(D$label)
ggsave(file.path(OUT, "figS_instability_allmodels.pdf"), p, width = 13, height = H, device = pdf_dev)
ggsave(file.path(OUT, "figS_instability_allmodels.png"), p, width = 13, height = H, dpi = 300, bg = "white", device = ragg::agg_png)
print(as.data.frame(D %>% select(def, model, n, B, mape, moved) %>% mutate(mape = round(mape, 3), moved = round(moved))), right = FALSE)
