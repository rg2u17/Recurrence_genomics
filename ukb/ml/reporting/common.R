## common.R: readers, formatters, labels, colours and the shared decision-curve plot used by every
## reporting script. Sourced by each script (run from the ml/ working directory); reads aggregate tables only.
source("reporting/config_local.R")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(kableExtra)
})

DEFS        <- c(icd_pair = "ICD-pair", original = "Original")
PRIMARY_KEY <- "pwp_gt_all_portable_prs_ag"

## ---- readers ----
rd <- function(p) if (!is.null(p) && file.exists(p)) read.csv(p, check.names = FALSE) else NULL
cache <- function(s, f) rd(file.path(UKB_SETS[[s]]$cache, f))
outp  <- function(s, f) rd(file.path(UKB_SETS[[s]]$out, f))
# All of Us export: aou_results/<set>/<base>{_eur}__<set>.csv
aou   <- function(s, base, eur = FALSE, dir = "aou_results")
  rd(file.path(dir, AOU_MODEL_SETS[[s]],
               paste0(base, if (eur) "_eur" else "", "__", AOU_MODEL_SETS[[s]], ".csv")))
# bind one table across both definitions, adding a `definition` column
both  <- function(fun) bind_rows(lapply(names(UKB_SETS), function(s) {
  d <- fun(s); if (is.null(d) || !nrow(d)) return(NULL); mutate(d, definition = DEFS[[s]], .before = 1) }))

## ---- formatters ----
f3 <- function(x) ifelse(is.na(x), "—", formatC(x, format = "f", digits = 3))
ci <- function(v, lo, hi, d = 3) ifelse(is.na(v), "—",
  sprintf(paste0("%.", d, "f (%.", d, "f–%.", d, "f)"), v, lo, hi))
pv <- function(p) ifelse(is.na(p), "—", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
sg <- function(x, d = 3) ifelse(is.na(x), "—", sprintf(paste0("%+.", d, "f"), x))
tab <- function(d, cap = NULL, align = NULL, escape = TRUE)
  kbl(d, format = "html", caption = cap, align = align, booktabs = TRUE, escape = escape) %>%
  kable_styling(bootstrap_options = c("striped", "condensed", "hover"),
                full_width = FALSE, position = "left")

## ---- outputs: tables as HTML, figures as PDF in REPORT_DIR ----
save_tab <- function(k, name) {
  kableExtra::save_kable(k, file.path(REPORT_DIR, paste0(name, ".html")), self_contained = FALSE)
  invisible(k)
}
save_fig <- function(p, name, width = 9, height = 4.5) {
  ggsave(file.path(REPORT_DIR, paste0(name, ".pdf")), p, width = width, height = height)
  invisible(p)
}

## ---- labels ----
ord <- c("1" = "1st", "2" = "2nd", "3" = "3rd", "4" = "4th", "Any" = "any")
model_name <- function(m) dplyr::recode(m, glm = "Logistic", rf = "Random forest",
  xgb = "XGBoost", pwp_gt = "PWP gap-time", pwp_tt = "PWP total-time",
  xgb_ag = "XGBoost-Cox", rsf = "Random survival forest", frailty = "Shared frailty",
  deepsurv = "DeepSurv", deephit = "DeepHit", cpiu_rf = "RF (CPIU)", cpiu_xgb = "XGBoost (CPIU)",
  lasso = "LASSO Cox", EAU = "EAU high risk")
ml_lab <- function(model, label) paste0(model_name(model),
  ifelse(grepl("prs", label), " + PRS", ifelse(grepl("clinical", label), " (clinical)", "")))
outcome_label <- function(o) vapply(o, function(x) {
  if (x == "ag") return("Recurrent events (C at 5 y)")
  fe <- sub(".*event([0-9]|Any)_.*", "\\1", x); kk <- sub(".*rec_def([0-9]).*", "\\1", x)
  if (fe == "Any") sprintf("Any-event model → ≥%s further", kk) else sprintf("%s stone → ≥%s further", ord[[fe]], kk)
}, character(1), USE.NAMES = FALSE)
# key -> readable label, e.g. "XGBoost + PRS · 4th stone → ≥3 further"
key_label <- function(k) vapply(k, function(x) {
  m   <- sub("_(all|clinical|eau|umap).*$", "", x)
  prs <- grepl("_prs(_|$)", x)
  cl  <- grepl("_clinical_", x)
  oc  <- if (grepl("_ag$", x)) "recurrent events" else outcome_label(sub(".*_(from_event)", "\\1", x))
  if (grepl("eau_components", x)) return(sprintf("%s, EAU components only · %s", model_name(m), oc))
  if (grepl("umap_global", x))    return(sprintf("%s, UMAP embedding · %s", model_name(m), oc))
  if (grepl("^lasso_ag$", x))     return("LASSO Cox · recurrent events")
  sprintf("%s%s · %s", model_name(m), if (prs) " + PRS" else if (cl) " (clinical)" else "", oc)
}, character(1), USE.NAMES = FALSE)

# UK Biobank SD of PRS_cont, from the frozen cut-point file of the ICD-pair bundles
prs_sd <- local({ p <- rd(file.path(UKB_SETS$icd_pair$out, "models_slim", "prs_cutpoints.csv"))
  as.numeric(sub(".*sd=([0-9.eE-]+).*", "\\1", p$basis[p$column == "PRS_cont"])) })

main_rec  <- c("pwp_gt", "pwp_tt", "xgb_ag")            # pre-specified recurrent-event models
panel_ord <- c("Any event (pooled)", "1st stone", "2nd stone", "3rd stone", "4th stone")

## ---- theme and colours ----
theme_set(theme_minimal(base_size = 11) +
          theme(panel.grid.minor = element_blank(), plot.title.position = "plot",
                legend.position = "bottom", strip.text = element_text(face = "bold")))
COL  <- c(UKB = "#2f5d8a", AoU = "#c0703a", EUR = "#8a5a9e", grey = "#8c8f94")
DCOL <- c(`ICD-pair` = "#2a7f62", Original = "#7a5195")
CMP  <- c(`Follow up all` = "#9aa0a6", `Follow up none` = "#202124",
          `EAU high risk` = "#c62828", `EAU high risk or ≥2 stones` = "#ef6c00")
CMP_LT <- c(`Follow up all` = 2, `Follow up none` = 1, `EAU high risk` = 1, `EAU high risk or ≥2 stones` = 4)
MODEL_PAL <- c("#1565c0", "#00897b", "#6a1b9a")

## ---- decision-curve panel plot (UK Biobank and All of Us) ----
# d needs: panel, threshold, nb, kind (comparator/model), strat, rank (1-3 for models)
dca_plot <- function(d, title, sub = NULL, xmax = 0.4) {
  d <- d %>% filter(threshold <= xmax + 1e-9) %>%
    mutate(series = ifelse(kind == "comparator", strat, paste0("Model ", rank)))
  yhi <- max(d$nb[d$series == "Follow up all"], na.rm = TRUE) * 1.3
  lab <- d %>% filter(kind == "model") %>% distinct(panel, series, strat) %>% arrange(panel, series) %>%
    group_by(panel) %>% summarise(txt = paste(sprintf("%s: %s", series, strat), collapse = "\n"), .groups = "drop")
  # models first, comparators on top, so follow-up-all/EAU stay visible where a model tracks them
  ggplot(d, aes(threshold, nb, colour = series, linetype = series)) +
    geom_hline(yintercept = 0, colour = "grey85") +
    geom_line(data = filter(d, kind == "model"), linewidth = 0.7, na.rm = TRUE) +
    geom_line(data = filter(d, kind == "comparator"), linewidth = 0.7, na.rm = TRUE) +
    geom_text(data = lab, aes(x = xmax, y = yhi, label = txt), inherit.aes = FALSE,
              hjust = 1, vjust = 1, size = 2.4, lineheight = 0.95, colour = "grey25") +
    facet_wrap(~ panel, ncol = 3) +
    scale_colour_manual(values = c(CMP, `Model 1` = MODEL_PAL[1], `Model 2` = MODEL_PAL[2], `Model 3` = MODEL_PAL[3]), name = NULL) +
    scale_linetype_manual(values = c(CMP_LT, `Model 1` = 1, `Model 2` = 1, `Model 3` = 1), name = NULL) +
    scale_x_continuous(labels = function(x) paste0(round(100 * x), "%")) +
    coord_cartesian(ylim = c(-0.03, yhi)) +
    guides(colour = guide_legend(nrow = 2)) +
    labs(x = "Threshold probability", y = "Net benefit", title = title, subtitle = sub)
}
