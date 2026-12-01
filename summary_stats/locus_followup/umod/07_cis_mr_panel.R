# cis-MR methods panel (Gkatzionis, Burgess & Newcombe, Genet Epidemiol 2023;47:3-25), EUR only.
# Exposure: circulating uromodulin (UKB-PPP); instruments chosen from the exposure GWAS, not the stone GWAS.
# EXPOSURE=uumod or uucr: urinary uromodulin, raw or indexed to creatinine (Joseph et al. 2022;
# inverse-normal transformed before the GWAS, so per SD of rank-normalised urinary uromodulin).
# Outcomes: AoU EUR SPARE recurrence and four EUR occurrence GWAS.
# Methods: top exposure variant (Wald); stepwise LD-pruning at r2 0.01-0.8 + correlated IVW;
# COJO-style conditional selection + correlated IVW and CLR; PC-GMM at 99% / 99.9%.
# Primary MR estimate: LD-pruning at r2 <= 0.1 + random-effects IVW with correlated variants; every other row
# is a sensitivity analysis.
# Sourced by the Rmd after its `readers` and `ld` chunks, or run standalone from this folder:
#   Rscript 07_cis_mr_panel.R               LD from the 1000G EUR dosages in `dos` (n = 525)
#   LD_SOURCE=ukb LD_DIR=data_public/ukb_ld_polyfun_region Rscript 07_cis_mr_panel.R
#                                           UK Biobank LD from the public PolyFun matrices (03_prep_ukb_ld_polyfun.py);
#                                           the LD the Rmd uses
#   EXPOSURE=uumod ... (or uucr)            urinary uromodulin as the exposure; writes ..._<ld>_uumod.csv
# Outputs: $DIR_UMOD/results/umod_cis_mr_panel_<ld>[_<exposure>].csv. Per SD LOWER uromodulin throughout (bx entered as -bx).
suppressPackageStartupMessages({library(data.table); library(MendelianRandomization)})

if (!exists("TRAITS")) {   # standalone: evaluate the Rmd chunks that build TRAITS, g and dos
  source("../config_local.R"); CODE_DIR <- getwd(); setwd(DIR_UMOD)
  src <- readLines(file.path(CODE_DIR, "08_rs77924615_followup.Rmd"))
  run_chunk <- function(lbl) {
    s <- grep(sprintf("^```\\{r %s[,}]", lbl), src); e <- which(src == "```"); e <- e[e > s][1]
    eval(parse(text = src[(s + 1):(e - 1)]), envir = globalenv())
  }
  for (l in c("readers", "ld")) run_chunk(l)
}

X <- Y <- R <- NULL   # set per outcome by setup_outcome() (<<- stays in this environment when sourced into one)
PANEL_OUT <- c("rec_aou_eur", "occ_mvp_eur", "occ_ukb_wgs", "occ_aou_eur", "occ_finngen")
P_SEL <- 5e-8
EXPOSURE <- Sys.getenv("EXPOSURE", "umod_plasma")
NX <- c(umod_plasma = 47745, uumod = 29315, uucr = 29315)[[EXPOSURE]]
SIGNALS <- c(rs77924615 = LEAD_BP, PROMOTER_BP)

# LD reference: ref_tab (key, bp, alt) and ld_R(keys), the correlation matrix of ALT dosages
LD_SOURCE <- Sys.getenv("LD_SOURCE", "1000g")
LD_DIR <- Sys.getenv("LD_DIR", "data_ours")
if (LD_SOURCE == "ukb") {
  pv <- fread(file.path(LD_DIR, "ukb_ld_umod_region.pvar"), skip = "#CHROM")
  setnames(pv, 1:5, c("chr", "bp", "id", "ref", "alt"))
  M <- matrix(readBin(file.path(LD_DIR, "ukb_ld_umod_region.ld.bin"), "numeric", n = nrow(pv)^2, size = 4),
              nrow(pv), nrow(pv))
  ref_tab <- pv[, .(key = key(bp, ref, alt), bp, alt)]
  ok <- !ref_tab$key %in% ref_tab$key[duplicated(ref_tab$key)] & is.finite(diag(M))
  ref_tab <- ref_tab[ok]; M <- M[ok, ok]
  LD_N <- max(fread(file.path(LD_DIR, "ukb_ld_umod_region.afreq"))$OBS_CT) / 2
  ld_R <- function(keys) { i <- match(keys, ref_tab$key); M[i, i, drop = FALSE] }
} else {
  ref_tab <- g[, .(key, bp, alt)]
  LD_N <- ncol(dos)
  ld_R <- function(keys) cor(t(dos[match(keys, g$key), , drop = FALSE]))
}

harm <- function(nm) {   # align to the LD reference ALT allele
  d <- merge(ref_tab, TRAITS[[nm]]$d[, .(key, ea, beta, se, N)], by = "key")
  d[, .(key, bp, b = ifelse(ea == alt, beta, -beta), se, N)]
}
X0 <- harm(EXPOSURE)
NY <- sapply(PANEL_OUT, function(o) if (o == "rec_aou_eur") SPARE_N[["EUR"]] else median(harm(o)$N, na.rm = TRUE))
Z_SEL <- qnorm(1 - P_SEL / 2)   # rank and select on |z|: circulating-uromodulin z reaches ~100, so p underflows to 0

label_bp <- function(bp) { n <- names(SIGNALS)[match(bp, SIGNALS)]; ifelse(is.na(n), as.character(bp), n) }

# joint (mutually conditional) effects from marginal statistics, as in the mr_two_instrument chunk
jt <- function(i) {
  Ri <- solve(R[i, i, drop = FALSE]); z <- X$b[i] / X$se[i]
  data.table(bj = X$se[i] * as.vector(Ri %*% z), sej = X$se[i] * sqrt(diag(Ri)))
}

# stepwise LD-pruning on marginal exposure p (paper section 3.3)
prune <- function(r2max, cand = which(abs(X$z) > Z_SEL)) {
  cand <- cand[order(-abs(X$z[cand]))]; sel <- integer()
  while (length(cand)) { s <- cand[1]; sel <- c(sel, s); cand <- cand[-1]; cand <- cand[R[s, cand]^2 <= r2max] }
  sel
}
# COJO-style conditional selection (paper section 3.4): add the variant with the smallest conditional p
# (< P_SEL, r2 <= r2max with every selected variant), then drop selected variants whose joint p > P_SEL
cond_select <- function(r2max = 0.5) {
  sel <- which.max(abs(X$z))
  for (it in 1:50) {   # capped in case a variant is added and dropped in turn
    cand <- setdiff(which(abs(X$z) > qnorm(0.975)), sel)
    cand <- cand[apply(R[cand, sel, drop = FALSE]^2, 1, max) <= r2max]
    if (!length(cand)) break
    zc <- vapply(cand, function(j) { k <- jt(c(sel, j))[.N]; abs(k$bj / k$sej) }, 0)
    if (max(zc) <= Z_SEL) break
    sel <- c(sel, cand[which.max(zc)])
    zj <- with(jt(sel), abs(bj / sej))
    if (any(zj <= Z_SEL)) sel <- sel[-which.min(zj)]
  }
  sort(sel)
}

# per outcome: variants in the exposure, the outcome and the LD reference
setup_outcome <- function(o) {
  y <- harm(o)
  X <<- X0[key %in% y$key][order(bp)][, z := b / se]
  Y <<- y[match(X$key, key)]
  R <<- ld_R(X$key)
}
inp <- function(i, o) {
  y <- Y
  if (length(i) == 1) return(mr_input(bx = -X$b[i], bxse = X$se[i], by = y$b[i], byse = y$se[i]))
  mr_input(bx = -X$b[i], bxse = X$se[i], by = y$b[i], byse = y$se[i], correlation = R[i, i])
}
est_ivw <- function(i, o, method, setting) {
  f <- if (length(i) == 1) mr_ivw(inp(i, o), weights = "delta", model = "fixed") else mr_ivw(inp(i, o), model = "random")
  data.table(method, setting, n_var = length(i), theta = f@Estimate, se = f@StdError, p = f@Pvalue,
             het = if (length(i) > 1) sprintf("Q p = %.2g", f@Heter.Stat[2]) else "",
             kappa = if (length(i) > 1) kappa(R[i, i], exact = TRUE) else 1,
             f_min = min(X$z[i]^2), f_med = median(X$z[i]^2),
             variants = paste(label_bp(X$bp[i]), collapse = ", "))
}

SETS <- list()
panel <- rbindlist(lapply(PANEL_OUT, function(o) {
  setup_outcome(o)
  sets <- list(top = which.max(abs(X$z)))
  for (r2 in c(0.01, 0.1, 0.3, 0.5, 0.8)) sets[[sprintf("prune_r2_%s", r2)]] <- prune(r2)
  sets$cond <- cond_select(0.5)
  pc_set <- prune(0.8)   # PC-GMM: significant variants, no pair with r2 > 0.8 (small LD panel)
  SETS[[o]] <<- lapply(c(sets, list(pcgmm = pc_set)), function(i) X$bp[i])
  rows <- list(est_ivw(sets$top, o, if (EXPOSURE == "umod_plasma") "Top circulating uromodulin variant"
                                  else "Top urinary uromodulin variant", "Wald ratio"))
  for (r2 in c(0.01, 0.1, 0.3, 0.5, 0.8))
    rows[[length(rows) + 1]] <- est_ivw(sets[[sprintf("prune_r2_%s", r2)]], o, "LD-pruning", sprintf("r2 <= %s", r2))
  rows[[length(rows) + 1]] <- est_ivw(sets$cond, o, "Conditional (COJO-style)", "r2 <= 0.5")
  for (th in c(0.99, 0.999)) {
    # PC-GMM's overdispersion search (uniroot) can fail with the 525-person 1000G LD; record it and go on
    f <- tryCatch(mr_pcgmm(inp(pc_set, o), nx = NX, ny = NY[[o]], thres = th, robust = TRUE), error = function(e) e)
    fn <- tryCatch(mr_pcgmm(inp(pc_set, o), nx = NX, ny = NY[[o]], thres = th, robust = FALSE), error = function(e) e)
    if (inherits(f, "error") || inherits(fn, "error")) {
      rows[[length(rows) + 1]] <- data.table(method = "PC-GMM (robust)", setting = sprintf("%g%% variance", 100 * th),
        n_var = length(pc_set), theta = NA_real_, se = NA_real_, p = NA_real_,
        het = paste("failed:", conditionMessage(if (inherits(f, "error")) f else fn)),
        kappa = kappa(R[pc_set, pc_set], exact = TRUE), f_min = min(X$z[pc_set]^2), f_med = median(X$z[pc_set]^2),
        variants = sprintf("%d significant variants", length(pc_set)))
      next
    }
    rows[[length(rows) + 1]] <- data.table(method = "PC-GMM (robust)", setting = sprintf("%g%% variance, %d PCs", 100 * th, f@PCs),
      n_var = length(pc_set), theta = f@Estimate, se = f@StdError, p = f@Pvalue,
      het = sprintf("overdispersion %.2g; non-robust Q p = %.2g", f@Overdispersion, fn@Heter.Stat[2]),
      kappa = kappa(R[pc_set, pc_set], exact = TRUE), f_min = min(X$z[pc_set]^2), f_med = median(X$z[pc_set]^2),
      variants = sprintf("%d significant variants", length(pc_set)))
  }
  cl <- mr_clr(inp(sets$cond, o), nx = NX, ny = NY[[o]], CIMin = -2, CIMax = 2, CIStep = 0.001)
  rows[[length(rows) + 1]] <- data.table(method = "CLR test (conditional set)", setting = "CI only", n_var = length(sets$cond),
    theta = NA_real_, se = NA_real_, p = NA_real_,
    het = sprintf("CLR CI %s", paste(sprintf("%.2f-%.2f", exp(cl@CLRlower), exp(cl@CLRupper)), collapse = "; ")),
    kappa = kappa(R[sets$cond, sets$cond], exact = TRUE), f_min = min(X$z[sets$cond]^2), f_med = median(X$z[sets$cond]^2),
    variants = paste(label_bp(X$bp[sets$cond]), collapse = ", "))
  rbindlist(rows)[, `:=`(outcome = TRAITS[[o]]$label, n_avail = nrow(X), n_sig = sum(abs(X$z) > Z_SEL))]
}))
panel[, `:=`(ratio = exp(theta), lo = exp(theta - qnorm(0.975) * se), hi = exp(theta + qnorm(0.975) * se))]
setcolorder(panel, c("outcome", "method", "setting", "n_var", "ratio", "lo", "hi", "p", "het", "kappa", "variants"))
panel[, `:=`(primary = method == "LD-pruning" & setting == "r2 <= 0.1", ld = LD_SOURCE, ld_n = LD_N,
             exposure = TRAITS[[EXPOSURE]]$label)]
fwrite(panel, sprintf("results/umod_cis_mr_panel_%s%s.csv", LD_SOURCE,
                      if (EXPOSURE == "umod_plasma") "" else paste0("_", EXPOSURE)))
