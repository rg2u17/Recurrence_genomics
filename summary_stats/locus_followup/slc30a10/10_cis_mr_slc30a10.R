# cis-MR at SLC30A10 (rs4846607 +/- 250 kb, GRCh38), methods panel of Gkatzionis, Burgess & Newcombe
# (Genet Epidemiol 2023;47:3-25), mirroring ../umod/07_cis_mr_panel.R. EUR only.
# Co-primary exposures:
#   calcium    serum calcium, UK Biobank field 30680 (Loya et al. 2025, GCST90468065; N 394,642)
#   manganese  whole-blood manganese, HUNT + MoBa + PIVUS meta (Moksnes et al. 2024; N up to 6,564)
# Instruments are chosen from the exposure GWAS (genome-wide significant, within the window), never from
# the stone GWAS. Estimates are per SD HIGHER exposure (both GWAS are on standardised scales).
# Outcomes: AoU EUR SPARE recurrence (log HR) and the EUR occurrence GWAS (log OR).
# Methods: top exposure variant (Wald); stepwise LD pruning at r2 0.01-0.8 + correlated random-effects IVW;
# COJO-style conditional selection + correlated IVW and CLR. PRIMARY (as for UMOD): pruning at
# r2 <= 0.1 + random-effects IVW with correlated variants.
# Also: rs4846607 alone (Wald) against every outcome incl. the AoU pooled SPARE (no LD needed), and an
# approximate Steiger test for the top variant.
# Inputs (DIR_SLC): data_ours/ region files, data_public/GCST90468065.region.tsv, manganese.region.std.tsv; LD from
# data_public/kg_eur_region.gt.tsv (01_kg_eur_region.sh) or data_public/ukb_ld/ (LD_SOURCE=ukb).
# Outputs: DIR_SLC/results/slc30a10_cis_mr_<exposure>_<ld>.csv, slc30a10_lead_wald_<exposure>.csv. Run from this folder:
#   EXPOSURE=calcium Rscript 10_cis_mr_slc30a10.R                   LD from 1000G high-coverage EUR
#   EXPOSURE=manganese LD_SOURCE=ukb Rscript 10_cis_mr_slc30a10.R   UK Biobank LD (05_prep_ukb_ld_polyfun.py)
source("../config_local.R"); CODE_DIR <- getwd(); setwd(DIR_SLC)
suppressPackageStartupMessages({ library(data.table); library(MendelianRandomization) })
LEAD <- 219919846L; WIN <- 250000L
EXPOSURE <- Sys.getenv("EXPOSURE", "calcium")
LD_SOURCE <- Sys.getenv("LD_SOURCE", "1000g")
key <- function(bp, a, b) paste(bp, pmin(a, b), pmax(a, b), sep = ":")
inwin <- function(d) d[abs(bp - LEAD) <= WIN]

# ---- readers: key, bp, ea, beta (per ea), se, eaf, N ------------------------------------------
rd_occ <- function(f) { d <- fread(f); inwin(d[, .(key = key(POSITION, EA, NEA), bp = POSITION, ea = EA, beta = BETA, se = SE, eaf = EAF, N)]) }
EXPO <- list(
  calcium = function() { d <- fread("data_public/GCST90468065.region.tsv")
    inwin(d[, .(key = key(base_pair_location, effect_allele, other_allele), bp = base_pair_location, ea = effect_allele,
                beta, se = standard_error, eaf = effect_allele_frequency, N = n)]) },
  manganese = function() { d <- fread("data_public/manganese.region.std.tsv")
    inwin(d[, .(key = key(bp, ea, oa), bp, ea, beta, se, eaf, N)]) })
NX <- c(calcium = 394642, manganese = 6564)[[EXPOSURE]]
XLAB <- c(calcium = "Serum calcium (UKB; Loya 2025)", manganese = "Whole-blood manganese (Moksnes 2024)")[[EXPOSURE]]
OUT <- list(
  rec_aou_eur = list(label = "Recurrence, AoU EUR SPARE", N = 9000,
    d = function() { d <- fread("data_ours/aou_spare_EUR.region.tsv")      # log_HR_approx refers to REF (A2)
      inwin(d[, .(key = key(BP, A1, A2), bp = BP, ea = A1, beta = -log_HR_approx, se = log_HR_approx_SE, eaf = NA_real_, N = 9000)]) }),
  occ_mvp_eur = list(label = "Occurrence, MVP EUR", d = function() rd_occ("data_ours/occ_mvp_eur.region.tsv")),
  occ_ukb_wgs = list(label = "Occurrence, UKB WGS EUR", d = function() rd_occ("data_ours/occ_ukb_wgs_eur.region.tsv")),
  occ_finngen = list(label = "Occurrence, FinnGen R12", d = function() rd_occ("data_ours/occ_finngen_r12.region.tsv")),
  occ_aou_eur = list(label = "Occurrence, AoU EUR", d = function() rd_occ("data_ours/occ_aou_eur.region.tsv")))
POOLED <- function() { d <- fread("data_ours/aou_spare_pooled_export.region.tsv")   # pooled SPARE export, effects on ALT
  d[, .(key = key(position, ref, alt), bp = position, ea = alt, beta, se, eaf, N)] }

# ---- LD reference: ref_tab (key, bp, alt) and ld_R(keys) ---------------------------------------
if (LD_SOURCE == "ukb") {
  pv <- fread("data_public/ukb_ld/ukb_ld_slc30a10_region.pvar", skip = "#CHROM"); setnames(pv, 1:5, c("chr", "bp", "id", "ref", "alt"))
  M <- matrix(readBin("data_public/ukb_ld/ukb_ld_slc30a10_region.ld.bin", "numeric", n = nrow(pv)^2, size = 4), nrow(pv), nrow(pv))
  ref_tab <- pv[, .(key = key(bp, ref, alt), bp, alt)]
  ok <- !ref_tab$key %in% ref_tab$key[duplicated(ref_tab$key)] & is.finite(diag(M)); ref_tab <- ref_tab[ok]; M <- M[ok, ok]
  LD_N <- max(fread("data_public/ukb_ld/ukb_ld_slc30a10_region.afreq")$OBS_CT) / 2
  ld_R <- function(keys) { i <- match(keys, ref_tab$key); M[i, i, drop = FALSE] }
} else {
  kg <- fread("data_public/kg_eur_region.gt.tsv", header = FALSE, sep = "\t")
  kg <- kg[abs(V1 - LEAD) <= WIN]
  hap <- as.matrix(kg[, -(1:3)])
  dos <- t(apply(hap, 1, function(g) as.integer(substr(g, 1, 1)) + as.integer(substr(g, 3, 3))))
  ref_tab <- kg[, .(key = key(V1, V2, V3), bp = V1, alt = V3)]
  ok <- !duplicated(ref_tab$key) & !ref_tab$key %in% ref_tab$key[duplicated(ref_tab$key)] & apply(dos, 1, var) > 0
  ref_tab <- ref_tab[ok]; dos <- dos[ok, , drop = FALSE]; LD_N <- ncol(dos)
  ld_R <- function(keys) cor(t(dos[match(keys, ref_tab$key), , drop = FALSE]))
}
harm <- function(d) { d <- merge(ref_tab, d[, .(key, ea, beta, se, N)], by = "key"); d[, .(key, bp, b = ifelse(ea == alt, beta, -beta), se, N)] }

X0 <- harm(EXPO[[EXPOSURE]]())
P_SEL <- 5e-8; Z_SEL <- qnorm(1 - P_SEL / 2)
X <- Y <- R <- NULL
jt <- function(i) { Ri <- solve(R[i, i, drop = FALSE]); z <- X$b[i] / X$se[i]; data.table(bj = X$se[i] * as.vector(Ri %*% z), sej = X$se[i] * sqrt(diag(Ri))) }
prune <- function(r2max, cand = which(abs(X$z) > Z_SEL)) {
  cand <- cand[order(-abs(X$z[cand]))]; sel <- integer()
  while (length(cand)) { s <- cand[1]; sel <- c(sel, s); cand <- cand[-1]; cand <- cand[R[s, cand]^2 <= r2max] }
  sel }
cond_select <- function(r2max = 0.5) {
  sel <- which.max(abs(X$z))
  for (it in 1:50) {
    cand <- setdiff(which(abs(X$z) > qnorm(0.975)), sel)
    cand <- cand[apply(R[cand, sel, drop = FALSE]^2, 1, max) <= r2max]
    if (!length(cand)) break
    zc <- vapply(cand, function(j) { k <- jt(c(sel, j))[.N]; abs(k$bj / k$sej) }, 0)
    if (max(zc) <= Z_SEL) break
    sel <- c(sel, cand[which.max(zc)]); zj <- with(jt(sel), abs(bj / sej))
    if (any(zj <= Z_SEL)) sel <- sel[-which.min(zj)]
  }
  sort(sel) }
inp <- function(i) {
  if (length(i) == 1) return(mr_input(bx = X$b[i], bxse = X$se[i], by = Y$b[i], byse = Y$se[i]))
  mr_input(bx = X$b[i], bxse = X$se[i], by = Y$b[i], byse = Y$se[i], correlation = R[i, i]) }
lab <- function(i) paste(fifelse(X$bp[i] == LEAD, "rs4846607", as.character(X$bp[i])), collapse = ", ")
est <- function(i, method, setting) {
  f <- tryCatch(if (length(i) == 1) mr_ivw(inp(i), weights = "delta", model = "fixed") else mr_ivw(inp(i), model = "random"),
                error = function(e) e)
  if (inherits(f, "error"))   # near-singular LD among selected variants (small 1000G panel): record and go on
    return(data.table(method, setting, n_var = length(i), theta = NA_real_, se = NA_real_, p = NA_real_,
                      het = paste("failed:", conditionMessage(f)), f_min = min(X$z[i]^2), f_med = median(X$z[i]^2), variants = lab(i)))
  data.table(method, setting, n_var = length(i), theta = f@Estimate, se = f@StdError, p = f@Pvalue,
             het = if (length(i) > 1) sprintf("Q p = %.2g", f@Heter.Stat[2]) else "",
             f_min = min(X$z[i]^2), f_med = median(X$z[i]^2), variants = lab(i)) }

panel <- rbindlist(lapply(names(OUT), function(o) {
  y <- harm(OUT[[o]]$d())
  X <<- X0[key %in% y$key][order(bp)][, z := b / se]; Y <<- y[match(X$key, key)]; R <<- ld_R(X$key)
  if (!any(abs(X$z) > Z_SEL)) return(data.table(method = "none", setting = "no genome-wide significant exposure variant"))
  rows <- list(est(which.max(abs(X$z)), "Top exposure variant", "Wald ratio"))
  for (r2 in c(0.01, 0.1, 0.3, 0.5, 0.8)) rows[[length(rows) + 1]] <- est(prune(r2), "LD-pruning", sprintf("r2 <= %s", r2))
  cs <- cond_select(0.5); rows[[length(rows) + 1]] <- est(cs, "Conditional (COJO-style)", "r2 <= 0.5")
  ny <- if (o == "rec_aou_eur") 9000 else median(Y$N, na.rm = TRUE)
  cl <- tryCatch(mr_clr(inp(cs), nx = NX, ny = ny, CIMin = -3, CIMax = 3, CIStep = 0.001), error = function(e) NULL)
  if (!is.null(cl)) rows[[length(rows) + 1]] <- data.table(method = "CLR test (conditional set)", setting = "CI only", n_var = length(cs),
      theta = NA_real_, se = NA_real_, p = NA_real_, het = sprintf("CLR CI %s", paste(sprintf("%.2f-%.2f", exp(cl@CLRlower), exp(cl@CLRupper)), collapse = "; ")),
      f_min = min(X$z[cs]^2), f_med = median(X$z[cs]^2), variants = lab(cs))
  rbindlist(rows, fill = TRUE)[, `:=`(outcome = OUT[[o]]$label, n_avail = nrow(X), n_sig = sum(abs(X$z) > Z_SEL))]
}), fill = TRUE)
panel[, `:=`(ratio = exp(theta), lo = exp(theta - qnorm(0.975) * se), hi = exp(theta + qnorm(0.975) * se),
             primary = method == "LD-pruning" & setting == "r2 <= 0.1", exposure = XLAB, ld = LD_SOURCE, ld_n = LD_N)]
setcolorder(panel, c("exposure", "outcome", "method", "setting", "n_var", "ratio", "lo", "hi", "p", "het", "f_min", "variants"))
fwrite(panel, sprintf("results/slc30a10_cis_mr_%s_%s.csv", EXPOSURE, LD_SOURCE))

# ---- rs4846607 alone (no LD needed), incl. the pooled SPARE; and approximate Steiger ----------
xl <- EXPO[[EXPOSURE]]()[bp == LEAD & ea %in% c("A", "G")][1]
bxA <- if (xl$ea == "A") xl$beta else -xl$beta
ys <- c(lapply(OUT, function(o) o$d()), list(rec_aou_pooled = POOLED()))
labs <- c(sapply(OUT, `[[`, "label"), rec_aou_pooled = "Recurrence, AoU pooled SPARE (primary recurrence GWAS)")
wald <- rbindlist(lapply(names(ys), function(o) {
  y <- ys[[o]][bp == LEAD & ea %in% c("A", "G")][1]; if (!nrow(y) || is.na(y$beta)) return(NULL)
  byA <- if (y$ea == "A") y$beta else -y$beta
  th <- byA / bxA; se1 <- y$se / abs(bxA); se2 <- sqrt(y$se^2 / bxA^2 + byA^2 * xl$se^2 / bxA^4)
  # Steiger: R2 exposure (standardised trait) vs liability R2 outcome (logistic, or Cox for recurrence)
  f <- if (is.na(xl$eaf)) 0.4 else xl$eaf; r2x <- 2 * f * (1 - f) * bxA^2
  v <- if (grepl("^rec", o)) pi^2 / 6 else pi^2 / 3; r2y <- 2 * f * (1 - f) * byA^2 / (2 * f * (1 - f) * byA^2 + v)
  ny <- if (o == "rec_aou_eur") 9000 else if (o == "rec_aou_pooled") 14906 else median(ys[[o]]$N, na.rm = TRUE)
  z_st <- (atanh(sqrt(r2x)) - atanh(sqrt(r2y))) / sqrt(1 / (NX - 3) + 1 / (ny - 3))
  data.table(exposure = XLAB, outcome = labs[[o]], bx_A = bxA, bx_se = xl$se, F = (bxA / xl$se)^2, by_A = byA, by_se = y$se,
             ratio = exp(th), lo = exp(th - 1.96 * se2), hi = exp(th + 1.96 * se2), p = 2 * pnorm(-abs(th / se2)),
             r2_exposure = r2x, r2_outcome_liability = r2y, steiger_z = z_st, steiger_p = pnorm(-z_st))
}))
fwrite(wald, sprintf("results/slc30a10_lead_wald_%s.csv", EXPOSURE))
cat("\n== ", XLAB, " | LD ", LD_SOURCE, " (n ", LD_N, ")\n", sep = "")
print(panel[, .(outcome, method, setting, n_var, ratio = round(ratio, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), het,
                f_min = round(f_min), variants = substr(variants, 1, 60))])
cat("\n== rs4846607 alone (per SD higher exposure)\n")
print(wald[, .(outcome, F = round(F), ratio = round(ratio, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), steiger_z = round(steiger_z, 1))])
