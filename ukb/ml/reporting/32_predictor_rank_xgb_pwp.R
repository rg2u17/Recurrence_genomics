## 32_predictor_rank_xgb_pwp.R: supplementary figure, predictor rankings for XGBoost (one model per starting stone)
## and the PWP gap-time model (one model across all stones), both with the polygenic score, UK Biobank, ICD-pair
## definition.
## A XGBoost + PRS per starting stone (xgb_all_portable_prs_from_event<k>_rec_def1, >= 1 further stone within
##   5 years): rank by share of total gain, from the final boosters in ml_cache_icd_pair/cvres_*.rds (the same
##   boosters as the exported slim bundles). Features never used in a split have no gain and no rank.
## B PWP gap-time + PRS (pwp_gt_all_portable_prs_ag): stratified by stone number with shared coefficients, so
##   there is no per-stone ranking; rank by robust Wald |z|, unstable terms excluded, as 26_top_predictors.R.
## Reads ml_cache_icd_pair/cvres_xgb_all_portable_prs_from_event<k>_rec_def1.rds (model objects only),
## outputs_icd_pair/effect_sizes_pwp_logistic.csv, cache_icd_pair/04_ag_intervals.csv (counts only).
## Writes figS_predictor_rank_xgb_pwp.{pdf,png}, figS_predictor_rank_xgb_pwp_ranks.csv and
## figS_predictor_rank_xgb_pwp_pwp_ranks.csv to report/.
## Run from ukb/ml/: Rscript reporting/32_predictor_rank_xgb_pwp.R
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork); library(xgboost); library(data.table) })
source("reporting/config_local.R")
OUT  <- REPORT_DIR
TOPK <- 5
LAB <- c(age_at_first_stone = "Age at first stone", age_lt_25 = "First stone before 25", sex = "Male",
  waist_circumference = "Waist circumference", hip_circumference = "Hip circumference", bmi = "BMI", whr = "Waist-to-hip ratio",
  diastolic_bp = "Diastolic BP", systolic_bp = "Systolic BP", calcium = "Calcium", adjca = "Adjusted calcium",
  albumin = "Albumin", vitamin_d = "Vitamin D", phosphate = "Phosphate", urate = "Urate", creatinine = "Creatinine",
  cystatin_c = "Cystatin C", urea = "Urea", hdl = "HDL cholesterol", ldl = "LDL cholesterol", triglycerides = "Triglycerides",
  alp = "Alkaline phosphatase", hba1c = "HbA1c", alt = "ALT", ast = "AST", glucose = "Glucose", bilirubin = "Bilirubin",
  metabolic_disorder = "Metabolic disorder", metabolic_syndrome = "Metabolic syndrome", hyperpth = "Hyperparathyroidism",
  immunosuppression = "Immunosuppression", transplant_immunosuppression = "Transplant immunosuppression",
  pkd = "Polycystic kidney disease", msk = "Medullary sponge kidney", bowel_surgery = "Bowel resection", ibd = "IBD",
  malabsorption = "Malabsorption", sarcoidosis = "Sarcoidosis", spinal_injury = "Spinal cord injury", pujo = "PUJ obstruction",
  ureteric_stricture = "Ureteric stricture", vur = "Vesicoureteric reflux", single_kidney = "Single kidney",
  ileal_conduit = "Ileal conduit", eating_disorder = "Eating disorder", diverticulum = "Calyceal diverticulum",
  horshoe_kidney = "Horseshoe kidney", prior_gap_months = "Time since previous stone",
  last_stone_eswl = "Index stone: shockwave lithotripsy", last_stone_pcnl_open = "Index stone: PCNL/open",
  last_stone_urs = "Index stone: ureteroscopy", uti = "Recurrent UTI", PRS_cont = "Polygenic risk score",
  n_eau_components = "Number of EAU criteria", cf = "Cystic fibrosis")
lab <- function(x) ifelse(x %in% names(LAB), LAB[x], x)
STN <- c("1st", "2nd", "3rd", "4th")
COL <- c("Polygenic risk score" = "#C2185B", "Treatment of the index stone" = "#1B6CA8", "Other predictors" = "grey55")
grp_of <- function(t) ifelse(t == "PRS_cont", "Polygenic risk score",
                      ifelse(grepl("^last_stone_", t), "Treatment of the index stone", "Other predictors"))

## ---- A: XGBoost per starting stone -------------------------------------------------
ag <- fread(file.path(UKB_SETS[["icd_pair"]]$cache, "04_ag_intervals.csv"), select = c("participant_id", "from_event_num"))
nreach <- sapply(1:4, function(k) uniqueN(ag$participant_id[ag$from_event_num == k]))
rk <- bind_rows(lapply(1:4, function(k) {
  b <- readRDS(sprintf("ml_cache_icd_pair/cvres_xgb_all_portable_prs_from_event%d_rec_def1.rds", k))$final_fit$model
  i <- as.data.frame(xgb.importance(model = b))
  data.frame(stone = k, term = i$Feature, gain_pct = 100 * i$Gain / sum(i$Gain), rank = seq_len(nrow(i)), n_used = nrow(i))
}))
keep <- rk %>% filter(term %in% term[rank <= TOPK]) %>% mutate(label = lab(term), grp = grp_of(term))
write.csv(keep %>% arrange(term, stone), file.path(OUT, "figS_predictor_rank_xgb_pwp_ranks.csv"), row.names = FALSE)
ends_l <- keep %>% group_by(term) %>% filter(stone == min(stone)) %>% ungroup()
ends_r <- keep %>% group_by(term) %>% filter(stone == max(stone)) %>% ungroup()
ymax <- max(keep$rank)
pA <- ggplot(keep, aes(stone, rank, group = term, colour = grp)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = TOPK + 0.5, fill = "grey93") +
  geom_line(aes(linewidth = grp == "Polygenic risk score"), alpha = 0.9) +
  geom_point(size = 1.8) +
  ggrepel::geom_text_repel(data = ends_l, aes(label = label), nudge_x = -0.18, hjust = 1, direction = "y",
                           size = 2.6, segment.size = 0.2, min.segment.length = 0, show.legend = FALSE) +
  ggrepel::geom_text_repel(data = ends_r, aes(label = sprintf("%s (%.1f%%)", label, gain_pct)), nudge_x = 0.18, hjust = 0,
                           direction = "y", size = 2.6, segment.size = 0.2, min.segment.length = 0, show.legend = FALSE) +
  scale_y_reverse(breaks = c(1, seq(5, ymax, 5)), expand = expansion(add = 0.8)) +
  scale_x_continuous(breaks = 1:4, labels = sprintf("%s stone\n(n = %s)", STN, format(nreach, big.mark = ",", trim = TRUE)),
                     expand = expansion(add = c(1.6, 1.8))) +
  scale_colour_manual(values = COL, name = NULL) +
  scale_linewidth_manual(values = c(`TRUE` = 1.4, `FALSE` = 0.5), guide = "none") +
  labs(x = "Starting stone (participants reaching it)", y = sprintf("Rank by share of gain (shaded = top %d)", TOPK),
       title = sprintf("A  XGBoost + PRS, one model per starting stone: every predictor in the top %d at any stone", TOPK),
       subtitle = "Right-hand labels give the share of total gain at the last stone shown") +
  theme_bw(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank())

## ---- B: PWP gap-time, one model ----------------------------------------------------
e <- read.csv(file.path(UKB_SETS[["icd_pair"]]$out, "effect_sizes_pwp_logistic.csv"), stringsAsFactors = FALSE)
pw <- e[e$tag == "pwp_gt_all_portable_prs_ag" & !e$unstable & is.finite(e$p), ]
pw$z <- qnorm(pmax(pw$p, 1e-300) / 2, lower.tail = FALSE)
pw <- pw[order(-pw$z), ]; pw$rank <- seq_len(nrow(pw))
pw$se <- abs(log(pw$estimate)) / pw$z
pw$lo2 <- exp(log(pw$estimate) - 1.96 * pw$se); pw$hi2 <- exp(log(pw$estimate) + 1.96 * pw$se)
top <- head(pw, 10) %>% mutate(label = sprintf("%d. %s%s", rank, lab(term), ifelse(per_sd, " (per SD)", "")), grp = grp_of(term))
top$label <- factor(top$label, rev(top$label))
write.csv(pw %>% transmute(term, label = lab(term), hr = estimate, lo = lo2, hi = hi2, p, z, rank, per_sd),
          file.path(OUT, "figS_predictor_rank_xgb_pwp_pwp_ranks.csv"), row.names = FALSE)
pB <- ggplot(top, aes(estimate, label, colour = grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo2, xmax = hi2), height = 0.2) + geom_point(size = 2.2) +
  geom_text(aes(x = hi2, label = ifelse(p < 0.001, "p<0.001", sprintf("p=%.3f", p))), hjust = -0.15, size = 2.6, show.legend = FALSE) +
  scale_x_continuous(trans = "log", breaks = c(0.5, 0.75, 1, 1.5, 2, 3), expand = expansion(mult = c(0.05, 0.2))) +
  scale_colour_manual(values = COL, guide = "none") +
  labs(x = "Hazard ratio (95% CI, robust), log scale", y = NULL,
       title = "B  PWP gap-time + PRS, one model across all stones: top 10 predictors by Wald |z|",
       subtitle = "Stratified by stone number with shared coefficients, so it has no per-stone ranking") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())

p <- pA / pB + plot_layout(heights = c(2.2, 1)) +
  plot_annotation(caption = paste(
    "UK Biobank, ICD-pair definition, training split. XGBoost: >= 1 further stone within 5 years of the starting stone; rank by share of total gain",
    "(predictors never used in a split are unranked). PWP: unstable terms (< 10 exposed, separated, collinear by construction) excluded before ranking.",
    sep = "\n"), theme = theme(plot.caption = element_text(hjust = 0, size = 7.5, colour = "grey30")))
w <- 10; h <- 10
grDevices::quartz(file = file.path(OUT, "figS_predictor_rank_xgb_pwp.pdf"), type = "pdf", width = w, height = h); print(p); invisible(dev.off())
ragg::agg_png(file.path(OUT, "figS_predictor_rank_xgb_pwp.png"), width = w, height = h, units = "in", res = 200); print(p); invisible(dev.off())
print(rk %>% filter(term == "PRS_cont") %>% select(stone, rank, n_used, gain_pct), row.names = FALSE)
cat("PWP PRS rank:", pw$rank[pw$term == "PRS_cont"], "of", nrow(pw), "\n")
