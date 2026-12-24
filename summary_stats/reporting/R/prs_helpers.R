# Shared set-up for the PRS figure and table scripts: packages, inputs, score grid, labels, reference estimates
# and the by-ancestry figure writer. Inputs: aggregate CSVs from aou/ 09_prs_case_control (and 13_spare_split_prs)
# in DIR_AOU_RES; if the core files are absent, the synthetic copies in ../../dummy_data/nb13_sections9_10.
# Sourced by fig06_*.R ... fig11_*.R, fig_recurrence_rate_gap.R, fig_calibration_best_prs.R and tables_prs.R; run those from summary_stats/reporting/.
source("../config.R")
suppressPackageStartupMessages(library(tidyverse))
source("../../aou/lib/prs_splits.R")      # PS_SPLITS, PS_PAPER, PS_QUINT, PS_TOP5, PS_BINARY_MAIN, PS_SUPP
OUT <- file.path(DIR_FIGURES, "prs"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
RES_DIR <- DIR_AOU_RES
SYNTHETIC_DIR <- "../../dummy_data/nb13_sections9_10"

# Inputs
FILES <- c(occ = "four_model_occurrence_aou.csv", occ_rc = "four_model_occurrence_reclass_aou.csv",
           occ_cal = "four_model_occurrence_calib_aou.csv", occ_dca = "four_model_occurrence_dca_aou.csv",
           rec = "four_model_recurrence_aou.csv", rec_rc = "four_model_recurrence_reclass_aou.csv",
           rec_cal = "four_model_recurrence_calib_aou.csv", rec_dca = "four_model_recurrence_dca_aou.csv",
           sp_occ = "prs_splits_occurrence_aou.csv", sp_rec = "prs_splits_recurrence_aou.csv",
           sp_mcf = "prs_splits_recurrence_mcf_aou.csv")
SYNTHETIC <- !all(file.exists(file.path(RES_DIR, FILES)))
DIR <- if (SYNTHETIC) SYNTHETIC_DIR else RES_DIR
if (SYNTHETIC) message("All of Us files not found in ", RES_DIR, ": every number comes from the synthetic outputs in ",
                       SYNTHETIC_DIR, ". Do not report.")
X <- lapply(FILES, function(f) read_csv(file.path(DIR, f), show_col_types = FALSE))
X_RAW <- X                                   # every score, before the grid filter (combination sensitivity)

# the 2 x 3 grid (09_prs_case_control 8b PRS_PAPER_SCORES): C+T with the clump window and p threshold chosen in the
# training set; LDpred2-auto and PRS-CSx = the ancestry-specific scores combined with weights learned in the training set
GRID <- tribble(
  ~source,                          ~dataset,                  ~method,
  "cao_ct_tuned",                   "Cao et al. 2025",         "C+T",
  "ldp_cao_meta__ldpred2",          "Cao et al. 2025",         "LDpred2-auto",
  "prscsx_cao_comb",                "Cao et al. 2025",         "PRS-CSx",
  "newma_ct_tuned",                 "Updated MA",              "C+T",
  "ldp_newma_comb",                 "Updated MA",              "LDpred2-auto",
  "prscsx_newma_comb",              "Updated MA",              "PRS-CSx") %>%
  mutate(dataset = factor(dataset, unique(dataset)), method = factor(method, c("C+T", "LDpred2-auto", "PRS-CSx")),
         score_lab = factor(paste(dataset, method, sep = " | "), paste(dataset, method, sep = " | ")))
# sensitivity: how the ancestry-specific scores are combined (the primary learned combination is the GRID row)
GRID_SENS <- tribble(
  ~source,                          ~dataset,           ~method,        ~variant,
  "ldp_newma_comb",                 "Updated MA",       "LDpred2-auto", "Learned combination (primary)",
  "ldp_newma_xaou_anc__ldpred2",    "Updated MA",       "LDpred2-auto", "Ancestry-matched",
  "ldp_newma_xaou_eur__ldpred2",    "Updated MA",       "LDpred2-auto", "EUR weights only",
  "prscsx_newma_comb",              "Updated MA",       "PRS-CSx",      "Learned combination (primary)",
  "prscsx_newma_anc",               "Updated MA",       "PRS-CSx",      "Ancestry-matched",
  "ext_newma_xaou_prscsx__extcsx",  "Updated MA",       "PRS-CSx",      "Cross-population posterior (--meta)",
  "prscsx_cao_comb",                "Cao et al. 2025",  "PRS-CSx",      "Learned combination (primary)",
  "prscsx_cao_anc",                 "Cao et al. 2025",  "PRS-CSx",      "Ancestry-matched") %>%
  mutate(variant = factor(variant, unique(variant)))
PANEL_LAB <- c(`All ancestries` = "Trans-ancestry", EUR = "EUR", AMR = "AMR", AFR = "AFR", EAS = "EAS", MID = "MID", SAS = "SAS")
PANEL_COL <- c(`Trans-ancestry` = "#000000", EUR = "#0072B2", AMR = "#E69F00", AFR = "#56B4E9", EAS = "#009E73",
               MID = "#CC79A7", SAS = "#D55E00")
X <- lapply(X, function(d) {
  if (!"source" %in% names(d)) return(d)
  d %>% inner_join(GRID, by = "source") %>% mutate(panel = factor(PANEL_LAB[panel], PANEL_LAB))
})
.miss <- setdiff(GRID$source, X$occ$source)
if (length(.miss)) warning("grid scores missing from the occurrence output: ", paste(.miss, collapse = ", "))

# Reference estimates. Occurrence: Cao et al. 2025's published ORs (Fig 4B source data, UKB white British test
# half), their trans-ancestry PRS-CT (EAS&EUR), per SD and quintiles vs Q3. Their PRS-CSx "per SD" OR is not used:
# it is probably per unit of the unstandardised combined score. Recurrence: EAU high risk, PWP HR in the
# null + EAU model (the same for every score: same people and model).
CAO_PUB <- c(ct = "Cao 2025 PRS-CT (EAS&EUR)")
CAO_REF <- tribble(
  ~ref,            ~split,     ~est, ~lo,  ~hi,
  CAO_PUB[["ct"]], "Per SD",   1.35, 1.31, 1.39,
  CAO_PUB[["ct"]], "Q1 vs Q3", 0.62, 0.56, 0.68,
  CAO_PUB[["ct"]], "Q2 vs Q3", 0.85, 0.77, 0.93,
  CAO_PUB[["ct"]], "Q4 vs Q3", 1.15, 1.05, 1.25,
  CAO_PUB[["ct"]], "Q5 vs Q3", 1.47, 1.35, 1.60,
  CAO_PUB[["ct"]], "Top 5% vs Q3", 1.79, 1.60, 2.01)
CAO_COL <- setNames("grey35", unname(CAO_PUB))
EAU_ROW <- "EAU high risk"
EAU_REF <- X$rec %>% filter(model == "Null + EAU", is.finite(HR_EAU_pwp)) %>%
  distinct(panel, est = HR_EAU_pwp, lo = HR_EAU_pwp_lo, hi = HR_EAU_pwp_hi) %>% distinct(panel, .keep_all = TRUE)
# log-scale ticks: round values, chosen outward from 1 so that neighbouring ticks are at least a ninth of the axis
# apart on the log scale (no overlapping labels), ticks on both sides of 1
.LOG_CAND <- c(0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.75, 2, 2.5, 3, 4, 5)
.log_breaks <- function(lims) {
  b <- .LOG_CAND[.LOG_CAND >= lims[1] & .LOG_CAND <= lims[2]]
  if (length(b) < 3) return(b)
  sep <- diff(log10(lims)) / 9
  .walk <- function(v) { k <- v[1]; for (x in v[-1]) if (abs(log10(x / k[length(k)])) >= sep) k <- c(k, x); k }
  sort(unique(c(.walk(c(1, b[b > 1])), .walk(c(1, rev(b[b < 1]))))))
}
.TRANS <- "Trans-ancestry"
# ancestry-specific supplementary versions of the figures: one PDF page per ancestry (quartz on macOS, which keeps
# the ≥ and – glyphs) and one PNG per ancestry, <stem>_<ANC>.png
SUPP_ANC <- c("EUR", "AMR", "AFR")
.save_by_anc <- function(plots, stem, width, height) {
  plots <- Filter(Negate(is.null), plots)
  if (!length(plots)) return(invisible(NULL))
  f <- file.path(OUT, paste0(stem, ".pdf"))
  if (capabilities("aqua")) grDevices::quartz(type = "pdf", file = f, width = width, height = height) else grDevices::pdf(f, width = width, height = height)
  for (p in plots) if (inherits(p, "gtable")) { grid::grid.newpage(); grid::grid.draw(p) } else print(p)
  invisible(dev.off())
  for (pn in names(plots)) ggsave(file.path(OUT, sprintf("%s_%s.png", stem, pn)), plots[[pn]], width = width, height = height, dpi = 300)
  invisible(plots)
}

# Score sources, and the SPARE scores (recurrence GWAS, LDpred2-auto and C+T) on the held-out European test set of
# 13_spare_split_prs: All of Us EUR stone formers not used to train SPARE (fewer people than the rest)
SUM_DS  <- c("Cao et al. 2025", "Updated MA")
SP_DS   <- "SPARE (EUR test set)"
SP_METH <- c(`SPARE LDpred2-auto` = "LDpred2-auto", `SPARE C+T` = "C+T")
.sp_file <- function(f) file.path(RES_DIR, f)
HAVE_SP_SUM <- !SYNTHETIC && all(file.exists(.sp_file(c("spare_split_four_model_eur.csv", "spare_split_prs_splits_eur.csv"))))
SP_FM0  <- if (HAVE_SP_SUM) read_csv(.sp_file("spare_split_four_model_eur.csv"), show_col_types = FALSE)
SP_SPL0 <- if (HAVE_SP_SUM) read_csv(.sp_file("spare_split_prs_splits_eur.csv"), show_col_types = FALSE)
