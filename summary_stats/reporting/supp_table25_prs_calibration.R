# Supplementary Table 25: calibration and explained variance of the PRS models (All of Us test set, five-fold
# cross-validated predictions of the four-model tables).
# Sections: A. best score (Updated MA LDpred2-auto, learned combination) by ancestry and model: Brier score, Brier skill
#           score, E/O, calibration in the large, calibration slope; B. observed vs predicted by decile, best score, all
#           ancestries; C. every score, all ancestries (models with the PRS), with the Nagelkerke R² increment;
#           D. Nagelkerke's R², best score, by ancestry.
# Calibration: point estimates only. R²: CIs for the increments only. Aggregate results; every cell >= 20.
# Inputs: DIR_AOU_RES/four_model_{occurrence,recurrence}_aou.csv, four_model_{occurrence,recurrence}_calib_aou.csv
# (09_prs_case_control section 9b), prs_splits_nagelkerke_r2_aou.csv (section 10m).
# Outputs: DIR_FIGURES/prs/Supplementary_Table_25_PRS_calibration.docx and .csv (section A).
# Run from summary_stats/reporting/: Rscript supp_table25_prs_calibration.R
source("../config.R")
suppressMessages({ library(data.table); library(flextable); library(officer) })
RES <- DIR_AOU_RES
OUTD <- file.path(DIR_FIGURES, "prs"); dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
BEST <- "New MA, AoU left out (LDpred2-auto, learned combination)"
PAN <- c("All ancestries", "EUR", "AMR", "AFR", "EAS")
o <- fread(file.path(RES, "four_model_occurrence_aou.csv")); r <- fread(file.path(RES, "four_model_recurrence_aou.csv"))
oc <- fread(file.path(RES, "four_model_occurrence_calib_aou.csv")); rc <- fread(file.path(RES, "four_model_recurrence_calib_aou.csv"))
nk <- fread(file.path(RES, "prs_splits_nagelkerke_r2_aou.csv"))
nk <- nk[!(outcome == "recurrence" & panel == "EAS")]            # too few stone formers: not estimable, as in the four-model tables
nk[, label := unique(o[, .(score, source)])[match(nk$score, source), score]]
fp <- function(e, l = NA, h = NA) ifelse(is.na(e), "–", ifelse(is.na(l), sprintf("%.2f", 100 * e),
  sprintf("%.2f (%.2f–%.2f)", 100 * e, 100 * pmax(l, 0), 100 * h)))
lab <- function(s) sub("^New MA, AoU left out", "Updated MA", s)
f2 <- function(x) ifelse(is.na(x), "–", sub("^-", "\u2212", formatC(round(x, 2) + 0, format = "f", digits = 2)))
f3 <- function(x) ifelse(is.na(x), "–", sub("^-", "\u2212", formatC(round(x, 3) + 0, format = "f", digits = 3)))
fc <- function(x) formatC(x, format = "d", big.mark = ",")
stopifnot(min(o$cases) >= 20, min(r$events_5y) >= 20)

# ---- A. best score by ancestry --------------------------------------------------------------------------------------
# Brier skill score: 1 - Brier / Brier of the reference model; reference = Null (occurrence),
# Null + EAU (recurrence)
o[, BSS := 1 - Brier / Brier[model == "Null"], by = .(panel, score)]
r[, BSS := 1 - Brier_5y / Brier_5y[model == "Null + EAU"], by = .(panel, score)]
fb <- function(x, m, ref) ifelse(m == ref, "Reference", f3(x))
A_o <- o[score == BEST][, .(section = "Occurrence (logistic; observed = case status)", panel = factor(panel, PAN), model,
                            n = fc(N), events = fc(cases), Brier = f3(Brier), `Brier skill score` = fb(BSS, model, "Null"), `E/O` = f2(E_O), CITL = f3(CITL), `Calibration slope` = f2(cal_slope))]
A_r <- r[score == BEST][, .(section = "Recurrence at 5 years (PWP gap time; observed = Kaplan–Meier)", panel = factor(panel, PAN), model,
                            n = fc(N), events = fc(events_5y), Brier = f3(Brier_5y), `Brier skill score` = fb(BSS, model, "Null + EAU"), `E/O` = f2(E_O_5y), CITL = "–", `Calibration slope` = f2(cal_slope_5y))]
A <- rbind(A_o, A_r)[order(section != A_o$section[1], panel)]
A[, model := factor(model, c("Null", "Null + EAU", "Null + PRS", "Null + EAU + PRS"))]
A <- A[order(section != A_o$section[1], panel, model)][, `:=`(panel = as.character(panel), model = as.character(model))]
setnames(A, c("panel", "model", "n", "events"), c("Ancestry", "Model", "N", "Cases / 5-year recurrences"))
fwrite(A, file.path(OUTD, "Supplementary_Table_25_PRS_calibration.csv"))

# ---- B. deciles, best score, all ancestries ---------------------------------------------------------------------------
pc <- function(x) formatC(100 * x, format = "f", digits = 1)
dec <- function(d, m) d[score == BEST & panel == "All ancestries" & model == m, .(group, txt = paste0(pc(predicted), " / ", pc(observed)))]
B <- Reduce(function(a, b) merge(a, b, by = "group"), list(
  setnames(dec(oc, "Null"), "txt", "Occurrence: null"), setnames(dec(oc, "Null + PRS"), "txt", "Occurrence: null + PRS"),
  setnames(dec(rc, "Null + EAU"), "txt", "Recurrence: null + EAU"), setnames(dec(rc, "Null + EAU + PRS"), "txt", "Recurrence: null + EAU + PRS")))
setnames(B, "group", "Decile of predicted risk")

# ---- C. every score, all ancestries ---------------------------------------------------------------------------------
C_o <- o[panel == "All ancestries" & model == "Null + PRS", .(score = lab(score), o_eo = f2(E_O), o_sl = f2(cal_slope), o_br = f3(Brier), o_bss = f3(BSS))]
C_r <- r[panel == "All ancestries" & model == "Null + EAU + PRS", .(score = lab(score), r_eo = f2(E_O_5y), r_sl = f2(cal_slope_5y), r_br = f3(Brier_5y), r_bss = f3(BSS))]
C <- merge(C_o, C_r, by = "score", all = TRUE, sort = FALSE)
C <- C[!grepl("^AoU occurrence", score)]
nkC_o <- nk[panel == "All ancestries" & outcome == "occurrence" & measure == "Increment: + PRS over Null", .(score = lab(label), o_r2 = fp(r2_nagelkerke, lo, hi))]
nkC_r <- nk[panel == "All ancestries" & outcome == "recurrence" & measure == "Increment: + PRS over Null + EAU", .(score = lab(label), r_r2 = fp(r2_nagelkerke, lo, hi))]
C <- merge(merge(C, nkC_o, by = "score", all.x = TRUE, sort = FALSE), nkC_r, by = "score", all.x = TRUE, sort = FALSE)
C[is.na(o_r2), o_r2 := "–"][is.na(r_r2), r_r2 := "–"]   # AoU-derived weights are in-sample in AoU: not reported
setnames(C, c("Score", "Occurrence E/O", "Occurrence slope", "Occurrence Brier", "Occurrence BSS",
              "Recurrence E/O", "Recurrence slope", "Recurrence Brier", "Recurrence BSS", "Occurrence ΔR²N, %", "Recurrence ΔR²N, %"))
setcolorder(C, c("Score", "Occurrence E/O", "Occurrence slope", "Occurrence Brier", "Occurrence BSS", "Occurrence ΔR²N, %",
                 "Recurrence E/O", "Recurrence slope", "Recurrence Brier", "Recurrence BSS", "Recurrence ΔR²N, %"))

# ---- D. Nagelkerke's R², best score, by ancestry -------------------------------------------------------------------------
MEAS <- c("Null", "Null + PRS", "Increment: + PRS over Null", "Null + EAU", "Null + EAU + PRS",
          "Increment: + PRS over Null + EAU", "Increment: + EAU over Null")
D <- nk[score == "ldp_newma_comb"][, txt := fp(r2_nagelkerke, lo, hi)]
D <- dcast(D, outcome + measure ~ factor(panel, PAN), value.var = "txt", fill = "–")
D[, measure := factor(measure, MEAS)]; setorder(D, outcome, measure)
D[, section := ifelse(outcome == "occurrence", "Occurrence (logistic)", "Recurrence (PWP gap time; n = intervals)")][, outcome := NULL]
D[, measure := sub("^Increment: ", "Increment: ", as.character(measure))]
setnames(D, "measure", "Model / increment"); setcolorder(D, c("section", "Model / increment"))
for (j in PAN) if (j %in% names(D)) D[get(j) == "NA" | is.na(get(j)), (j) := "–"]

# ---- Word -------------------------------------------------------------------------------------------------------------
.ft <- function(d, sec = NULL, foot = NULL, widths = NULL) {
  ft <- flextable(d, col_keys = setdiff(names(d), sec))
  if (!is.null(sec)) {
    gd <- as_grouped_data(as.data.frame(d), groups = sec); ix <- which(!is.na(gd[[sec]]))
    ft <- as_flextable(gd, hide_grouplabel = TRUE) |> bold(i = ix, bold = TRUE) |> bg(i = ix, bg = "#F2F2F2")
  }
  ft <- ft |> font(fontname = "Calibri", part = "all") |> fontsize(size = 8.5, part = "all") |>
    bold(part = "header") |> bg(bg = "#D9E2F3", part = "header") |>
    border_inner(fp_border(color = "#999999", width = 0.5)) |> border_outer(fp_border(color = "#999999", width = 0.5)) |>
    align(j = -1, align = "center", part = "all") |> valign(valign = "center", part = "all") |> padding(padding = 2, part = "all") |>
    align(j = 1, align = "left", part = "all")
  ft <- if (is.null(widths)) set_table_properties(ft, layout = "autofit", width = 1) else width(ft, width = widths)
  if (!is.null(foot)) ft <- add_footer_lines(ft, foot) |> fontsize(size = 8, part = "footer") |> italic(part = "footer")
  ft
}
foot_A <- c("All of Us test set; five-fold cross-validated predictions. Score: Updated MA LDpred2-auto, learned combination of the ancestry-specific scores.",
            "Null model: age, sex, PC1–10 (+ ancestry for all ancestries); recurrence null model uses age at first stone. EAU = core EAU risk stratification.",
            "Brier skill score = 1 − Brier / Brier of the reference model (occurrence: null; recurrence: null + EAU); > 0 = better than the reference.",
            "E/O = expected / observed events (1 = calibrated in the large); CITL = calibration in the large (logit scale, 0 = perfect); calibration slope 1 = ideal, < 1 = predictions too extreme.",
            "Recurrence: any event, 5-year risk; observed risk by Kaplan–Meier; slope from a Cox model on the complementary log-log of predicted risk. N = stone formers (occurrence: participants).",
            "Point estimates only (calibration was not bootstrapped). EAS has too few recurrences for the recurrence models.")
foot_B <- c("Mean predicted / observed risk (%) in each tenth of predicted risk; all ancestries, Updated MA LDpred2-auto (learned combination).",
            "Recurrence: 5-year risk, any event (deciles formed over intervals); observed by Kaplan–Meier.")
foot_C <- c("All ancestries. Occurrence: null + PRS; recurrence: null + EAU + PRS (5-year, any event). Definitions as in section A.",
            "BSS = Brier skill score against null (occurrence) or null + EAU (recurrence). ΔR²N = increase in Nagelkerke's R² (%) on adding the score (occurrence: over null; recurrence: over null + EAU); 95% CI for the best score only.",
            "– = R² not available: the score (or its occurrence version) is not in the test-set score file used for R² (09_prs_case_control section 10m).")
foot_D <- c("Nagelkerke's R² (%), Updated MA LDpred2-auto (learned combination), models fitted in the whole test-set panel; the score's weights were learned outside it.",
            "Recurrence: Cox–Nagelkerke R² for the PWP gap-time model (strata = event number; n = intervals). EAS recurrence: too few stone formers.",
            "95% CIs (increments only) from 200 participant-level bootstrap replicates; model R² are point estimates, because bootstrap R² of a whole model is biased upwards.")
fts <- list(
  `Supplementary Table 25A. Calibration of the occurrence and recurrence models, best score, by ancestry` = .ft(A, "section", foot_A),
  `Supplementary Table 25B. Observed against predicted risk by decile, best score, all ancestries` = .ft(B, NULL, foot_B),
  `Supplementary Table 25C. Calibration and explained variance of every score, all ancestries` = .ft(C, NULL, foot_C, widths = c(2.3, rep(0.74, 10))),
  `Supplementary Table 25D. Nagelkerke's R² (%), best score, by ancestry` = .ft(D, "section", foot_D))
doc <- read_docx()
for (k in seq_along(fts)) {
  doc <- body_add_fpar(doc, fpar(ftext(names(fts)[k], fp_text(font.family = "Calibri", font.size = 11, bold = TRUE)))) |>
    body_add_flextable(fts[[k]]) |> body_add_par("")
  if (k < length(fts)) doc <- body_add_break(doc)
}
doc <- body_end_section_landscape(doc)
TGT <- file.path(OUTD, "Supplementary_Table_25_PRS_calibration.docx")
print(doc, target = TGT)
cat("wrote", basename(TGT), "and Supplementary_Table_25_PRS_calibration.csv\n")
print(A, nrows = 100); print(B); print(C); print(D)
