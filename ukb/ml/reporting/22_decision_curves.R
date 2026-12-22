## 22_decision_curves.R: decision curves, ICD-pair definition, from aggregate results only.
## Rows = the endpoint categories of the discrimination figure, each with its model:
##   First stone  : logistic regression, all features (per-event model)
##   Any stone    : logistic regression, all features (any-event model, pooled rows)
##   Recurrent    : PWP gap-time + PRS, 5-y risk of the next stone
## Columns: UK Biobank internal test (reference) | All of Us, model as is | All of Us, recalibrated in All of
## Us (intercept per stone + slope, cross-fitted over 5 participant folds in 07 cell 10i; shows what the
## ranking could do once the risk scale is corrected locally, not an external result).
## Strategies: follow up all / none, core EAU (+ "EAU or >= 2 stones" in the pooled rows) and the model.
## 20% threshold marked. Each panel uses its own reference lines: the recurrent-event row in UK Biobank is
## evaluated on PWP intervals (ml_28 recurrent_dca), so its follow-all line differs.
## Reads outputs_icd_pair/dca_per_event.csv, dca_any_event.csv, recurrent_dca.csv; aou_results/<ICD-pair set>/
## aou_dca export. Writes fig4_dca.{pdf,png}, fig4_dca_at20.csv, fig4_dca_values.csv to report/.
## Run from ukb/ml/: Rscript reporting/22_decision_curves.R
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
source("reporting/config_local.R")
OUT <- REPORT_DIR
A   <- file.path("aou_results", AOU_MODEL_SETS[["icd_pair"]])
U   <- UKB_SETS$icd_pair$out
POP <- "all ancestries"
pdf_dev <- function(filename, width, height, ...) grDevices::quartz(file = filename, type = "pdf", width = width, height = height)

ROW <- c(first = "First stone\n(logistic regression)", any = "Any stone, pooled\n(logistic regression)",
         rec = "Recurrent event\n(PWP gap-time + PRS)")
COL <- c(ukb = "UK Biobank\n(internal test, reference)", aou = "All of Us\n(UK Biobank model as is)",
         aou_rc = "All of Us\n(recalibrated in All of Us)")
STR <- c("Model", "Core EAU", "EAU high risk or ≥ 2 stones", "Follow up all", "Follow up none")

## UK Biobank
std_ukb <- c(`Follow-up all` = "Follow up all", `Follow-up none` = "Follow up none", `EAU high-risk` = "Core EAU",
             `EAU + recurrent-disease >=2` = "EAU high risk or ≥ 2 stones")
pe <- read.csv(file.path(U, "dca_per_event.csv")) %>% filter(facet == "1st event") %>%
  mutate(row = "first", s = ifelse(strategy == "Logistic regression - All features (no PRS)", "Model", std_ukb[strategy]))
ae <- read.csv(file.path(U, "dca_any_event.csv")) %>%
  mutate(row = "any", s = ifelse(strategy == "Logistic regression - All features (no PRS)", "Model", std_ukb[strategy]))
rc <- read.csv(file.path(U, "recurrent_dca.csv")) %>% filter(version == "as is" | is.na(version)) %>%
  rename(threshold = pt) %>%
  mutate(row = "rec", s = case_when(strategy == "PWP gap-time + PRS" ~ "Model",
                                     strategy == "EAU high risk or >= 2 stones" ~ "EAU high risk or ≥ 2 stones",
                                     strategy == "EAU high risk" ~ "Core EAU",
                                     strategy %in% STR ~ strategy))
UKB <- bind_rows(pe, ae, rc) %>% filter(!is.na(s)) %>% transmute(row, col = "ukb", s, threshold, nb)

## All of Us
std_aou <- c(`EAU high risk or >= 2 stones` = "EAU high risk or ≥ 2 stones", `EAU high risk` = "Core EAU")
a <- read.csv(file.path(A, sprintf("aou_dca__%s.csv", AOU_MODEL_SETS[["icd_pair"]]))) %>% filter(population == POP)
pick <- function(panel_, model_, row_) a %>% filter(panel == panel_) %>%
  filter(kind != "model" | strategy == model_) %>%
  mutate(row = row_, s = ifelse(kind == "model", "Model", coalesce(unname(std_aou[strategy]), strategy)))
AOU <- bind_rows(pick("1st stone", "Logistic regression (all; stone-1 model)", "first"),
                 pick("Any starting stone (pooled)", "Logistic regression (all; any-event model)", "any"),
                 pick("Any starting stone (pooled)", "PWP gap-time (all + PRS; 5-y risk)", "rec")) %>%
  mutate(col = ifelse(version == "UKB model as is", "aou", "aou_rc")) %>%
  transmute(row, col, s, threshold, nb)

D <- bind_rows(UKB, AOU) %>% filter(threshold <= 0.5) %>%
  mutate(row = factor(ROW[row], ROW), col = factor(COL[col], COL), s = factor(s, STR))
stopifnot(!anyNA(D$s))
## the recalibrated PWP 5-y risk was not produced in All of Us (count-scale recalibration
## only, 10g); say so in the empty panel
EMPTY <- tidyr::expand_grid(row = factor(ROW, ROW), col = factor(COL, COL)) %>%
  anti_join(D %>% filter(s == "Model") %>% distinct(row, col), by = c("row", "col")) %>%
  mutate(lab = "Not estimated\n(recurrent-event model recalibrated\non the count scale only)")

## net benefit at 20% for the values file and the text
AT20 <- D %>% filter(abs(threshold - 0.2) < 1e-9) %>% select(row, col, s, nb) %>%
  tidyr::pivot_wider(names_from = s, values_from = nb) %>%
  mutate(model_minus_all = Model - `Follow up all`, model_minus_eau = Model - `Core EAU`)
write.csv(AT20 %>% mutate(row = sub("\n", " ", row), col = sub("\n", " ", col)),
          file.path(OUT, "fig4_dca_at20.csv"), row.names = FALSE)
write.csv(D %>% mutate(row = sub("\n", " ", row), col = sub("\n", " ", col)),
          file.path(OUT, "fig4_dca_values.csv"), row.names = FALSE)

## y range per row from the informative strategies (follow-all can run far below 0 at high thresholds)
YL <- D %>% filter(s != "Follow up none") %>% group_by(row) %>%
  summarise(top = max(nb, na.rm = TRUE) * 1.08, .groups = "drop") %>% mutate(bot = -0.25 * top)
D <- D %>% left_join(YL, by = "row") %>% filter(is.finite(nb))
COLS <- c(Model = "#d95f02", `Core EAU` = "grey25", `EAU high risk or ≥ 2 stones` = "grey55",
          `Follow up all` = "#1f78b4", `Follow up none` = "black")
LTY  <- c(Model = "solid", `Core EAU` = "dashed", `EAU high risk or ≥ 2 stones` = "dotdash",
          `Follow up all` = "solid", `Follow up none` = "solid")
LWD  <- c(Model = 1.2, `Core EAU` = 0.9, `EAU high risk or ≥ 2 stones` = 0.8, `Follow up all` = 0.8, `Follow up none` = 0.5)

p <- ggplot(D, aes(threshold, nb, colour = s, linetype = s, linewidth = s)) +
  geom_vline(xintercept = 0.2, linetype = "dotted", colour = "grey40", linewidth = 0.6) +
  geom_line(na.rm = TRUE) +
  geom_blank(data = YL %>% tidyr::pivot_longer(c(top, bot), values_to = "nb") %>%
               tidyr::expand_grid(col = factor(COL, COL)) %>% mutate(threshold = 0.25, s = factor("Model", STR)),
             aes(threshold, nb)) +
  geom_text(data = EMPTY, aes(x = 0.25, y = 0, label = lab), inherit.aes = FALSE, size = 3.2, colour = "grey40",
            fontface = "italic", lineheight = 0.95) +
  facet_grid(row ~ col, scales = "free_y") +
  scale_colour_manual(values = COLS, breaks = STR, name = NULL, drop = FALSE) +
  scale_linetype_manual(values = LTY, breaks = STR, name = NULL, drop = FALSE) +
  scale_linewidth_manual(values = LWD, breaks = STR, name = NULL, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 0.4, 0.1), labels = paste0(seq(0, 40, 10), "%"), expand = c(0.01, 0)) +
  coord_cartesian(xlim = c(0, 0.5)) +
  labs(x = "Threshold probability of recurrence within 5 years", y = "Net benefit",
       title = "Clinical Utility: Decision Curves (ICD-pair definition)") +
  theme_bw(base_size = 12) +
  theme(strip.text = element_text(face = "bold", size = 10.5), strip.background = element_rect(fill = "grey95"),
        panel.grid.minor = element_blank(), panel.spacing.x = unit(1.1, "lines"), legend.position = "top", legend.key.width = unit(2.2, "lines"),
        plot.title = element_text(face = "bold", size = 15)) +
  guides(colour = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1), linewidth = guide_legend(nrow = 1))
## clip each row's y range (coord can't be per-facet): limit via oob squish on the data
p$data <- p$data %>% filter(nb >= bot - 1e-9 | s == "Follow up none")
ggsave(file.path(OUT, "fig4_dca.pdf"), p, width = 13, height = 10, device = pdf_dev)
ggsave(file.path(OUT, "fig4_dca.png"), p, width = 13, height = 10, dpi = 300, bg = "white", device = ragg::agg_png)
print(as.data.frame(AT20 %>% mutate(across(where(is.numeric), ~ round(.x, 4)))), right = FALSE)
