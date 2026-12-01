# =============================================================================
# mr_power.R -- post hoc power of the primary cis-MR analyses (UMOD and SLC30A10)
# -----------------------------------------------------------------------------
# For each exposure x outcome pair of the primary analysis (UK Biobank LD, LD-pruned r2 <= 0.1, IVW):
#   R2   variance in the exposure explained by the instrument set, allowing for the correlation between
#        instruments: R2 = z' R^-1 z / N_x (z = exposure z-scores aligned to the LD reference allele,
#        R = UK Biobank LD among the instruments, N_x = exposure GWAS sample size)
#   occurrence (logistic): smallest detectable |log OR| per SD = (z_a + z_b) / sqrt(N K (1 - K) R2)
#        (Burgess 2014 Int J Epidemiol 43:922; Brion et al. 2013 Int J Epidemiol 42:1497)
#   recurrence (Cox / recurrent events): smallest detectable |log HR| per SD = (z_a + z_b) / sqrt(D R2),
#        D = number of recurrences (Schoenfeld-type approximation)
#   alpha 0.05 two-sided, power 80%. Effects are reported in both directions (OR above 1 and below 1).
#   Cross-check: 2.80 x the standard error of the observed primary estimate (allows for heterogeneity
#   and the uncertainty in the variant-exposure associations, which the formula ignores).
# Inputs: the primary cis-MR result files and region data below DIR_UMOD and DIR_SLC (umod/ and slc30a10/ steps).
# Outputs: DIR_UMOD/results/umod_mr_power.csv, DIR_SLC/results/slc30a10_mr_power.csv
# Run from this folder: Rscript mr_power.R
# =============================================================================
source("../config_local.R")
suppressMessages(library(data.table))
ZAB <- qnorm(0.975) + qnorm(0.80)                                      # 2.80
key <- function(bp, a, b) paste(bp, pmin(a, b), pmax(a, b), sep = ":")
# Outcome sizes (European ancestry; STROBE-MR item 4b). Recurrence D = recurrences in the AoU EUR SPARE scan.
OUTN <- list(`Occurrence, UKB WGS EUR` = c(case = 11344, ctrl = 468977), `Occurrence, MVP EUR` = c(case = 33224, ctrl = 401930),
             `Occurrence, FinnGen R12` = c(case = 12999, ctrl = 486185), `Occurrence, AoU EUR` = c(case = 21145, ctrl = 279706),
             `Recurrence, AoU EUR (SPARE)` = c(events = 5380, n = 10503), `Recurrence, AoU EUR SPARE` = c(events = 5380, n = 10503))

ld_load <- function(stem) {
  pv <- fread(paste0(stem, ".pvar"), skip = "#CHROM"); setnames(pv, 1:5, c("chr", "bp", "id", "ref", "alt"))
  M <- matrix(readBin(paste0(stem, ".ld.bin"), "numeric", n = nrow(pv)^2, size = 4), nrow(pv))
  pv[, `:=`(key = key(bp, ref, alt), i = .I)]
  list(pv = pv, M = M)
}
# exposure: data.table(key, bp, ea, z); tokens -> R2 of the set
r2_set <- function(tokens, X, LD, NX, rsmap) {
  bp <- suppressWarnings(as.integer(tokens)); bp[is.na(bp)] <- rsmap[tokens[is.na(bp)]]
  bp_ <- bp; x <- X[match(bp_, X$bp)]
  if (anyNA(x$key)) stop("instrument missing from exposure: ", paste(tokens[is.na(x$key)], collapse = " "))
  r <- LD$pv[match(x$key, key)]
  if (anyNA(r$i)) stop("instrument missing from LD reference")
  z <- ifelse(x$ea == r$alt, x$z, -x$z)
  R <- LD$M[r$i, r$i, drop = FALSE]
  as.numeric(t(z) %*% solve(R, z)) / NX
}
power_rows <- function(files, X_of, LD, NX_of, rsmap) {
  rbindlist(lapply(files, function(f) {
    d <- fread(f)[primary %in% TRUE]
    ex <- if ("exposure" %in% names(d)) d$exposure[1] else basename(f)
    rbindlist(lapply(seq_len(nrow(d)), function(k) {
      row <- d[k]; tk <- trimws(strsplit(row$variants, ",")[[1]])
      R2 <- r2_set(tk, X_of(ex), LD, NX_of(ex), rsmap); o <- OUTN[[row$outcome]]
      rec <- "events" %in% names(o)
      info <- if (rec) o[["events"]] * R2 else { N <- sum(o); K <- o[["case"]] / N; N * K * (1 - K) * R2 }
      dl <- ZAB / sqrt(info)
      data.table(exposure = ex, outcome = row$outcome, scale = if (rec) "HR" else "OR", n_instruments = length(tk),
                 R2 = R2, F_set = R2 * (NX_of(ex) - length(tk) - 1) / ((1 - R2) * length(tk)),
                 sample = if (rec) sprintf("%d recurrences in %d stone formers", o[["events"]], o[["n"]])
                          else sprintf("%d cases, %d controls", o[["case"]], o[["ctrl"]]),
                 detectable_above = exp(dl), detectable_below = exp(-dl),
                 crosscheck_above = exp(ZAB * row$se), crosscheck_below = exp(-ZAB * row$se),
                 observed = row$ratio, observed_lo = row$lo, observed_hi = row$hi)
    }))
  }))
}
show <- function(p) print(p[, .(exposure = substr(exposure, 1, 28), outcome = substr(outcome, 1, 26), n_instruments, R2 = signif(R2, 3), F_set = round(F_set),
                                detectable = sprintf("%s >= %.2f or <= %.2f", scale, detectable_above, detectable_below),
                                crosscheck = sprintf(">= %.2f / <= %.2f", crosscheck_above, crosscheck_below),
                                observed = sprintf("%.2f (%.2f-%.2f)", observed, observed_lo, observed_hi))])
options(width = 250)

# ---- UMOD --------------------------------------------------------------------------------------
U <- paste0(DIR_UMOD, "/")
ssf <- function(f, header = TRUE) {
  d <- fread(f, header = header); if (!header) { if (d$V1[1] == "chromosome") d <- d[-1]; setnames(d, 1:8, c("chromosome", "base_pair_location",
    "effect_allele", "other_allele", "beta", "standard_error", "effect_allele_frequency", "p_value")) }
  d <- d[, .(bp = as.integer(base_pair_location), ea = effect_allele, oa = other_allele, z = as.numeric(beta) / as.numeric(standard_error))]
  d[, key := key(bp, ea, oa)][is.finite(z)][!duplicated(key)]
}
UX <- list(uumod = ssf(paste0(U, "data_public/joseph2022_uumod.region.tsv")), uucr = ssf(paste0(U, "data_public/joseph2022_uucr.region.tsv")),
           plasma = ssf(paste0(U, "data_public/GCST90471009.region.tsv"), header = FALSE))
u_of <- function(ex) if (grepl("creatinine", ex)) "uucr" else if (grepl("^Urine", ex)) "uumod" else "plasma"
ULD <- ld_load(paste0(U, "data_public/ukb_ld_polyfun_region/ukb_ld_umod_region"))
j <- fread(paste0(U, "data_public/joseph2022_uumod.region.tsv"))
urs <- c(setNames(j$base_pair_location, j$rsid), rs12917707 = 20356368L, rs77924615 = 20381010L)
pu <- power_rows(Sys.glob(paste0(U, "results/umod_cis_mr_panel_ukb*.csv")), function(ex) UX[[u_of(ex)]], ULD,
                 function(ex) c(uumod = 29315, uucr = 29315, plasma = 47745)[[u_of(ex)]], urs)
fwrite(pu, paste0(U, "results/umod_mr_power.csv")); cat("\n== UMOD (per SD of exposure)\n"); show(pu)

# ---- SLC30A10 ----------------------------------------------------------------------------------
S <- paste0(DIR_SLC, "/")
ca <- ssf(paste0(S, "data_public/GCST90468065.region.tsv"))
mn <- fread(paste0(S, "data_public/manganese.region.std.tsv"))[, .(bp, ea, oa, z = beta / se)][, key := key(bp, ea, oa)][!duplicated(key)]
SLD <- ld_load(paste0(S, "data_public/ukb_ld/ukb_ld_slc30a10_region"))
ps <- power_rows(Sys.glob(paste0(S, "results/slc30a10_cis_mr_*_ukb.csv")), function(ex) if (grepl("calcium", ex, ignore.case = TRUE)) ca else mn, SLD,
                 function(ex) if (grepl("calcium", ex, ignore.case = TRUE)) 394642 else 6564, integer())
fwrite(ps, paste0(S, "results/slc30a10_mr_power.csv")); cat("\n== SLC30A10 (per SD of exposure)\n"); show(ps)
