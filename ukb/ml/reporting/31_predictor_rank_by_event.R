## 31_predictor_rank_by_event.R: supplementary figure, how predictor rankings change from the 1st to the 4th
## starting stone: per-event logistic regression with the polygenic score (glm_all_portable_prs_from_event<k>_rec_def1,
## >= 1 further stone within 5 years), UK Biobank, both recurrence definitions.
## A rank of every predictor in the top 5 at any starting stone, by Wald |z| within each model (z from the
##   two-sided p-value), as 26_top_predictors.R; terms ml_11 flags as unstable (< 10 exposed, separated,
##   collinear by construction) excluded before ranking.
## B the polygenic score's odds ratio per SD (95% CI) at each starting stone; the CI is rebuilt from the estimate
##   and its p-value (SE = |log OR| / z), because the stored upper limits overflow in ml_11's per-SD rescaling.
## Reads outputs_<def>/effect_sizes_pwp_logistic.csv; cache_<def>/04_ag_intervals.csv (counts of participants
## reaching each stone only). Writes figS_predictor_rank_by_event.{pdf,png} and
## figS_predictor_rank_by_event_ranks.csv to report/.
## Run from ukb/ml/: Rscript reporting/31_predictor_rank_by_event.R
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork); library(data.table) })
source("reporting/config_local.R")
OUT  <- REPORT_DIR
SETS <- c(icd_pair = "UK Biobank: ICD-pair definition", original = "UK Biobank: original definition")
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

rk <- list(); prs <- list(); nreach <- list()
for (s in names(SETS)) {
  e  <- read.csv(file.path(UKB_SETS[[s]]$out, "effect_sizes_pwp_logistic.csv"), stringsAsFactors = FALSE)
  ag <- fread(file.path(UKB_SETS[[s]]$cache, "04_ag_intervals.csv"), select = c("participant_id", "from_event_num"))
  for (k in 1:4) {
    nreach[[paste(s, k)]] <- data.frame(set = s, stone = k, n = uniqueN(ag$participant_id[ag$from_event_num == k]))
    x <- e[e$tag == sprintf("glm_all_portable_prs_from_event%d_rec_def1", k), ]
    if (!nrow(x)) stop("missing per-event model ", k, " for ", s)
    x$z <- qnorm(pmax(x$p, 1e-300) / 2, lower.tail = FALSE)
    pr <- x[x$term == "PRS_cont", ]
    se <- abs(log(pr$estimate)) / pr$z
    prs[[paste(s, k)]] <- data.frame(set = s, stone = k, or = pr$estimate,
                                     lo = exp(log(pr$estimate) - 1.96 * se), hi = exp(log(pr$estimate) + 1.96 * se), p = pr$p)
    x <- x[!x$unstable & is.finite(x$z), ]
    x <- x[order(-x$z), ]
    rk[[paste(s, k)]] <- data.frame(set = s, stone = k, term = x$term, rank = seq_len(nrow(x)), n_terms = nrow(x),
                                    or = x$estimate, p = x$p)
  }
}
rk <- bind_rows(rk); prs <- bind_rows(prs); nreach <- bind_rows(nreach)
keep <- rk %>% group_by(set) %>% filter(term %in% term[rank <= TOPK]) %>% ungroup()
write.csv(keep %>% mutate(label = lab(term)) %>% arrange(set, term, stone),
          file.path(OUT, "figS_predictor_rank_by_event_ranks.csv"), row.names = FALSE)

## colours: the polygenic score in the accent, treatment-of-index-stone terms in one family,
## everything else neutral grey, so the eye goes to the score and the stable treatment block
keep <- keep %>% mutate(grp = case_when(term == "PRS_cont" ~ "Polygenic risk score",
                                        grepl("^last_stone_", term) ~ "Treatment of the index stone",
                                        TRUE ~ "Other predictors"),
                        label = lab(term))
COL <- c("Polygenic risk score" = "#C2185B", "Treatment of the index stone" = "#1B6CA8", "Other predictors" = "grey55")
nlab <- nreach %>% group_by(set) %>% summarise(sub = paste(sprintf("%s: %s", STN[stone], format(n, big.mark = ",")), collapse = " | "))
SETL <- setNames(sprintf("%s\nparticipants reaching each stone: %s", SETS[nlab$set], nlab$sub), nlab$set)
keep$set_l <- factor(SETL[keep$set], SETL[names(SETS)])

ymax <- max(keep$rank)
ends_l <- keep %>% group_by(set_l, term) %>% filter(stone == min(stone)) %>% ungroup()
ends_r <- keep %>% group_by(set_l, term) %>% filter(stone == max(stone)) %>% ungroup()
pA <- ggplot(keep, aes(stone, rank, group = term, colour = grp)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = TOPK + 0.5, fill = "grey93") +
  geom_line(aes(linewidth = grp == "Polygenic risk score"), alpha = 0.9) +
  geom_point(size = 1.8) +
  ggrepel::geom_text_repel(data = ends_l, aes(label = label), nudge_x = -0.18, hjust = 1, direction = "y",
                           size = 2.6, segment.size = 0.2, min.segment.length = 0, show.legend = FALSE) +
  ggrepel::geom_text_repel(data = ends_r, aes(label = label), nudge_x = 0.18, hjust = 0, direction = "y",
                           size = 2.6, segment.size = 0.2, min.segment.length = 0, show.legend = FALSE) +
  facet_wrap(~ set_l, nrow = 1) +
  scale_y_reverse(breaks = c(1, seq(5, ymax, 5)), expand = expansion(add = 0.8)) +
  scale_x_continuous(breaks = 1:4, labels = paste(STN, "stone"), expand = expansion(add = c(1.5, 1.5))) +
  scale_colour_manual(values = COL, name = NULL) +
  scale_linewidth_manual(values = c(`TRUE` = 1.4, `FALSE` = 0.5), guide = "none") +
  labs(x = "Starting stone", y = sprintf("Rank (by Wald |z|; shaded = top %d)", TOPK),
       title = sprintf("A  Rank of every predictor in the top %d at any starting stone", TOPK)) +
  theme_bw(base_size = 9) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(size = 7.5, lineheight = 1.05))

prs$set_l <- factor(SETS[prs$set], SETS)
pB <- ggplot(prs, aes(factor(stone, labels = paste(STN, "stone")), or)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, colour = COL[["Polygenic risk score"]]) +
  geom_point(size = 2.2, colour = COL[["Polygenic risk score"]]) +
  geom_text(aes(y = hi, label = ifelse(p < 0.001, "p<0.001", ifelse(p < 0.01, sprintf("p=%.3f", p), sprintf("p=%.2f", p)))), vjust = -0.6, size = 2.6) +
  facet_wrap(~ set_l, nrow = 1) +
  scale_y_continuous(trans = "log", breaks = c(0.8, 0.9, 1, 1.1, 1.25, 1.5, 1.75), expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = "Starting stone", y = "Odds ratio per SD (95% CI)",
       title = "B  Polygenic risk score: odds ratio per SD at each starting stone") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"))

p <- pA / pB + plot_layout(heights = c(2.3, 1)) +
  plot_annotation(caption = paste(
    "Per-event logistic regression with the polygenic risk score (>= 1 further stone within 5 years), UK Biobank training split.",
    "Ranks are within each model; terms with < 10 exposed participants, separated or collinear by construction are excluded.",
    "Later starting stones have far fewer participants, so every |z| shrinks and ranks become noisy.", sep = "\n"),
    theme = theme(plot.caption = element_text(hjust = 0, size = 7.5, colour = "grey30")))
w <- 11; h <- 9
grDevices::quartz(file = file.path(OUT, "figS_predictor_rank_by_event.pdf"), type = "pdf", width = w, height = h); print(p); invisible(dev.off())
ragg::agg_png(file.path(OUT, "figS_predictor_rank_by_event.png"), width = w, height = h, units = "in", res = 200); print(p); invisible(dev.off())
print(prs[, c("set", "stone", "or", "lo", "hi", "p")], row.names = FALSE, digits = 3)
print(nreach, row.names = FALSE)
