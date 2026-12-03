# Supplementary Table 9, step 1: the values. Occurrence and recurrence effect sizes and discrimination of each score in
# the 2 x 3 grid, All of Us test set, trans-ancestry; SPARE scores on the held-out EUR test set of 13_spare_split_prs.
# Inputs (DIR_AOU_RES): four_model_{occurrence,recurrence}_aou.csv, prs_splits_{occurrence,recurrence}_aou.csv
# (09_prs_case_control 9b, 10b), prs_train_selection_aou.csv (8b), spare_split_four_model_eur.csv and
# spare_split_prs_splits_eur.csv (13_spare_split_prs). Output: DIR_FIGURES/prs/supp_table9_values.json, read by
# supp_table9_docx.js. Run from summary_stats/reporting/: Rscript supp_table9_values.R
source("../config.R")
suppressMessages({library(data.table); library(jsonlite)})
R <- DIR_AOU_RES
OUT <- file.path(DIR_FIGURES, "prs"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
o <- fread(file.path(R, "four_model_occurrence_aou.csv"))[panel == "All ancestries"]
r <- fread(file.path(R, "four_model_recurrence_aou.csv"))[panel == "All ancestries"]
so <- fread(file.path(R, "prs_splits_occurrence_aou.csv"))[panel == "All ancestries" & split == "Top 5% vs Q3"]
sr <- fread(file.path(R, "prs_splits_recurrence_aou.csv"))[panel == "All ancestries" & split == "Top 5% vs Q3"]
G <- data.table(src = c("cao_ct_tuned","prscsx_cao_comb","ldp_cao_meta__ldpred2","newma_ct_tuned","prscsx_newma_comb","ldp_newma_comb"),
                ds = rep(c("Cao et al. 2025","Updated MA"), each = 3), m = rep(c("C+T","PRS-CSx","LDpred2-auto"), 2))
sup <- c("0"="⁰","1"="¹","2"="²","3"="³","4"="⁴","5"="⁵","6"="⁶","7"="⁷","8"="⁸","9"="⁹","-"="⁻")
fp <- function(p) { if (is.na(p)) return("–"); if (p < 1e-300) return("< 10⁻³⁰⁰"); if (p >= 0.001) return(formatC(signif(p, 2), format = "fg"))
  e <- floor(log10(p)); m <- p / 10^e; if (round(m, 1) >= 10) { m <- m / 10; e <- e + 1 }
  sprintf("%.1f × 10%s", m, paste(sup[strsplit(as.character(e), "")[[1]]], collapse = "")) }
ci <- function(e, l, h, k = 2) sprintf(paste0("%.", k, "f (%.", k, "f–%.", k, "f)"), e, l, h)
occ <- lapply(seq_len(nrow(G)), function(i) { s <- G$src[i]; x <- o[source == s & model == "Null + PRS"]; t5 <- so[source == s]
  list(c = c(G$ds[i], G$m[i], ci(x$OR_PRS, x$OR_PRS_lo, x$OR_PRS_hi), fp(x$P_PRS), ci(t5$OR, t5$OR_lo, t5$OR_hi),
             ci(x$AUC, x$AUC_lo, x$AUC_hi, 3), ci(x$dAUC, x$dAUC_lo, x$dAUC_hi, 3), fp(x$p_delong)), key = x$dAUC) })
ko <- which.max(vapply(occ, function(z) z$key, numeric(1))); occ[[ko]]$b <- TRUE
n0 <- o[model == "Null"][1]
rec <- lapply(seq_len(nrow(G)), function(i) { s <- G$src[i]; a <- r[source == s & model == "Null + EAU + PRS"]; p <- r[source == s & model == "Null + PRS"]; t5 <- sr[source == s]
  list(c = c(G$ds[i], G$m[i], ci(a$HR_PRS_pwp, a$HR_PRS_pwp_lo, a$HR_PRS_pwp_hi), fp(a$P_PRS_pwp), ci(t5$HR_pwp, t5$HR_pwp_lo, t5$HR_pwp_hi),
             ci(p$C_pwp, p$C_pwp_lo, p$C_pwp_hi, 3), ci(a$C_pwp, a$C_pwp_lo, a$C_pwp_hi, 3), ci(a$tdAUC_5y, a$tdAUC_5y_lo, a$tdAUC_5y_hi, 3)), key = a$C_pwp) })
kr <- which.max(vapply(rec, function(z) z$key, numeric(1))); rec[[kr]]$b <- TRUE
rn <- r[model == "Null"][1]; re <- r[model == "Null + EAU"][1]

# SPARE scores on the held-out EUR test set, with their own reference models (C+T first, then LDpred2-auto)
sf <- fread(file.path(R, "spare_split_four_model_eur.csv"))
ss <- fread(file.path(R, "spare_split_prs_splits_eur.csv"))[split == "Top 5% vs Q3"]
sn <- sf[model == "Null"][1]; se <- sf[model == "Null + EAU"][1]
spare <- lapply(c(`C+T` = "SPARE C+T", `LDpred2-auto` = "SPARE LDpred2-auto"), function(s) {
  a <- sf[score == s & model == "Null + EAU + PRS"]; p <- sf[score == s & model == "Null + PRS"]; t5 <- ss[score == s]
  c(ci(a$HR_PRS_pwp, a$HR_PRS_pwp_lo, a$HR_PRS_pwp_hi), formatC(signif(a$P_PRS_pwp, 2), format = "fg"),
    ci(t5$HR_pwp, t5$HR_pwp_lo, t5$HR_pwp_hi), ci(p$C_pwp, p$C_pwp_lo, p$C_pwp_hi, 3), ci(a$C_pwp, a$C_pwp_lo, a$C_pwp_hi, 3),
    ci(a$tdAUC_5y, a$tdAUC_5y_lo, a$tdAUC_5y_hi, 3)) })

# C+T cells chosen in the training set, for the notes
sel <- fread(file.path(R, "prs_train_selection_aou.csv"))
.p10 <- function(m, e) sprintf("p < %s × 10%s", m, paste(sup[strsplit(paste0("-", e), "")[[1]]], collapse = ""))
.cell <- function(x) ifelse(grepl("__ct", x),
  sprintf("%s kb, %s", sub("^.*__ct(\\d+)_p.*$", "\\1", x), .p10(sub("^.*_p(\\d+)e-(\\d+)$", "\\1", x), sub("^.*_p(\\d+)e-(\\d+)$", "\\2", x))),
  .p10(sub("^ext_cao_ct_p(\\d)e(\\d)__extct$", "\\1", x), sub("^ext_cao_ct_p(\\d)e(\\d)__extct$", "\\2", x)))
.chosen <- function(s) {
  co <- .cell(sel[score == s & selected_occurrence == TRUE, cell]); cr <- .cell(sel[score == s & selected_recurrence == TRUE, cell])
  if (co == cr) paste0(co, ", both outcomes") else paste0(co, " for occurrence and ", cr, " for recurrence") }

out <- list(
  occ_n = format(n0$N, big.mark = ","), occ_cases = format(n0$cases, big.mark = ","), occ_controls = format(n0$controls, big.mark = ","),
  rec_n = format(rn$N, big.mark = ","), rec_events = format(rn$events_all, big.mark = ","),
  occ_null = ci(n0$AUC, n0$AUC_lo, n0$AUC_hi, 3), rec_null_c = ci(rn$C_pwp, rn$C_pwp_lo, rn$C_pwp_hi, 3),
  eau_hr = ci(re$HR_EAU_pwp, re$HR_EAU_pwp_lo, re$HR_EAU_pwp_hi), eau_c = ci(re$C_pwp, re$C_pwp_lo, re$C_pwp_hi, 3),
  eau_td = ci(re$tdAUC_5y, re$tdAUC_5y_lo, re$tdAUC_5y_hi, 3),
  occ = lapply(occ, function(z) z[c("c", "b")]), rec = lapply(rec, function(z) z[c("c", "b")]),
  spare_n = format(sn$N, big.mark = ","), spare_events = format(sn$events_all, big.mark = ","),
  spare_ref = c(ci(sn$C_pwp, sn$C_pwp_lo, sn$C_pwp_hi, 3), ci(se$C_pwp, se$C_pwp_lo, se$C_pwp_hi, 3), sprintf("%.3f", se$tdAUC_5y)),
  spare = unname(lapply(names(spare), function(m) c(m, spare[[m]]))),
  ct_newma = .chosen("newma_ct_tuned"), ct_cao = .chosen("cao_ct_tuned"))
# check: the null models are the same for every score
stopifnot(length(unique(round(o[model == "Null", AUC], 6))) == 1, length(unique(round(r[model == "Null", C_pwp], 6))) == 1)
write_json(out, file.path(OUT, "supp_table9_values.json"), auto_unbox = TRUE, pretty = TRUE, null = "null")
