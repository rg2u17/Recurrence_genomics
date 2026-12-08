# mr_instrument_summary.R: summary of the primary cis-MR instrument sets and the recurrence estimates (AoU EUR
# SPARE), one column per exposure (urinary raw, urinary indexed to creatinine, circulating). Reads results only:
#   results/umod_cis_mr_panel_ukb{_uumod,_uucr,}.csv   instrument sets and estimates by method (UK Biobank LD; Rmd step 8)
#   results/umod_mr_power.csv                          R2, F for the set, detectable effect at 80% power (../shared/mr_power.R)
#   results/umod_mr_wald.csv                           rs77924615 Wald ratio (step 6)
#   data_public/ukb_ld_polyfun_region/ukb_ld_umod_region.{pvar,ld.bin}   r2 of each instrument with rs77924615 (step 3)
# Output: results/umod_mr_instrument_summary.csv (object `mr_sum`). Sourced by the Rmd chunk mr_instrument_summary,
# or run standalone from this folder: Rscript mr_instrument_summary.R
suppressMessages(library(data.table))
if (!exists("DIR_UMOD")) { source("../config_local.R"); setwd(DIR_UMOD) }
LEAD_BP <- 20381010L
REC <- "Recurrence, AoU EUR (SPARE)"
EXP <- list(
  raw  = list(panel = "results/umod_cis_mr_panel_ukb_uumod.csv", wald = "Urine uromodulin (Joseph 2022)",
              power = "Urine uromodulin (Joseph 2022)", label = "Urinary, raw"),
  idx  = list(panel = "results/umod_cis_mr_panel_ukb_uucr.csv", wald = "Urine uromodulin/creatinine (Joseph 2022)",
              power = "Urine uromodulin/creatinine (Joseph 2022)", label = "Urinary, indexed to creatinine"),
  circ = list(panel = "results/umod_cis_mr_panel_ukb.csv", wald = "Circulating uromodulin (UK Biobank)",
              power = "Circulating uromodulin (UK Biobank)", label = "Circulating (plasma)"))

stem <- "data_public/ukb_ld_polyfun_region/ukb_ld_umod_region"
pv <- fread(paste0(stem, ".pvar"), skip = "#CHROM"); setnames(pv, 1:5, c("chr", "bp", "id", "ref", "alt"))
M <- matrix(readBin(paste0(stem, ".ld.bin"), "numeric", n = nrow(pv)^2, size = 4), nrow(pv))
lead <- which(pv$bp == LEAD_BP)[1]
idx_of <- function(tk) ifelse(grepl("^rs", tk), match(tk, pv$id), match(suppressWarnings(as.integer(tk)), pv$bp))
lab_of <- function(tk) ifelse(grepl("^rs", tk), tk, sprintf("chr16:%s", formatC(as.integer(tk), format = "d", big.mark = ",")))
toks <- function(v) trimws(strsplit(v, ",")[[1]])
ci <- function(r, l, h) sprintf("%.2f (%.2f–%.2f)", r, l, h)
fp <- function(p) ifelse(p >= 0.01, sprintf("%.2f", p), sprintf("%.3f", p))
rng <- function(x) if (!length(x)) "–" else if (length(x) == 1 || diff(range(round(x, 2))) == 0) sprintf("%.2f", x[1]) else
  sprintf("%.2f–%.2f", min(x), max(x))

wald <- fread("results/umod_mr_wald.csv")
pw <- fread("results/umod_mr_power.csv")
col <- lapply(EXP, function(e) {
  p <- fread(e$panel)[outcome == REC]
  pr <- p[primary %in% TRUE]
  tk <- toks(pr$variants); ii <- idx_of(tk)
  if (anyNA(ii)) stop("instrument missing from the UK Biobank LD panel: ", paste(tk[is.na(ii)], collapse = " "))
  r2 <- M[lead, ii]^2
  other <- p[!(primary %in% TRUE) & is.finite(ratio)]
  incl <- p[is.finite(ratio) & grepl("rs77924615", variants)]
  clr <- sub("CLR CI ", "", p[grepl("^CLR", method), het]); clr <- gsub("-", "–", clr)
  w <- wald[exposure == e$wald & outcome == REC]
  pwr <- pw[exposure == e$power & outcome == REC]
  c(candidates = as.character(pr$n_sig),
    n_instr = as.character(pr$n_var),
    strongest = lab_of(tk[1]),
    r2_strongest = sprintf("%.2f", r2[1]),
    proxy_in = if (any(r2 >= 0.5)) sprintf("Yes (max r² %.2f)", max(r2)) else sprintf("No (max r² %.2f)", max(r2)),
    r2_others = sprintf("%.2f", max(r2[-1])),
    R2 = sprintf("%.1f%%", 100 * pwr$R2),
    F_min = sprintf("%.0f", pr$f_min),
    F_set = sprintf("%.0f", pwr$F_set),
    hr_primary = sprintf("%s; p = %s", ci(pr$ratio, pr$lo, pr$hi), fp(pr$p)),
    q_p = sub("Q p = ", "", pr$het),
    other = rng(other$ratio),
    clr = clr,
    incl = rng(incl$ratio),
    wald = sprintf("%s; p = %s", ci(w$ratio, w$lo, w$hi), fp(w$p)),
    detectable = sprintf("≥ %.2f", pwr$detectable_above))
})
ITEMS <- c(candidates = "Candidate variants (genome-wide significant, ±250 kb, in all datasets)",
           n_instr = "Instruments after pruning (r² ≤ 0.1)",
           strongest = "Strongest instrument",
           r2_strongest = "r² of strongest instrument with rs77924615",
           proxy_in = "rs77924615 or a proxy (r² ≥ 0.5) in the set",
           r2_others = "Highest r² of any other instrument with rs77924615",
           R2 = "Variance in the exposure explained (R²)",
           F_min = "F, weakest instrument",
           F_set = "F, instrument set",
           hr_primary = "Primary estimate (random-effects IVW)",
           q_p = "Heterogeneity between instruments (Q p)",
           other = "Range across the other methods",
           clr = "Weak-instrument-robust CLR confidence set",
           incl = "Sets that include rs77924615 (pruning r² ≤ 0.5, ≤ 0.8; conditional)",
           wald = "rs77924615 alone (Wald ratio)",
           detectable = "Detectable HR at 80% power (primary set)")
mr_sum <- data.table(section = ifelse(names(ITEMS) %in% c("candidates", "n_instr", "strongest", "r2_strongest", "proxy_in",
                                                          "r2_others", "R2", "F_min", "F_set"),
                                      "Instrument set", "Recurrence, AoU European ancestry (HR per SD lower uromodulin)"),
                     item = unname(ITEMS))
for (k in names(EXP)) mr_sum[[EXP[[k]]$label]] <- unname(col[[k]][names(ITEMS)])
fwrite(mr_sum, "results/umod_mr_instrument_summary.csv")
if (!interactive() && sys.nframe() == 0) print(mr_sum[, -1], right = FALSE)
