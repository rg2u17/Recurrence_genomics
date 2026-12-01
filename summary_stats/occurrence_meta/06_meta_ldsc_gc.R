# =============================================================================
# 06_meta_ldsc_gc.R -- the 13-cohort meta with LDSC-intercept correction instead of lambda GC
# -----------------------------------------------------------------------------
# Same cohorts and harmonised inputs as 04_mrmega_lambda_gc.sh / 05_ivw_lambda_gc.R, except:
#   * each cohort's SE is scaled by sqrt(LDSC intercept) (only if the intercept > 1), from
#     ldsc/intercepts.csv (03_ldsc_intercepts.R), instead of sqrt(lambda);
#   * MR-MEGA (sensitivity S2) runs without --gc / --gco (the inputs are already corrected; --gco
#     divides the output by its own median, which removes polygenic signal);
#   * IVW as 05 (fixed effect, K >= 2 for the reported set).
# Then compares the lambda-GC and LDSC versions of both methods: variants tested, lambda, genome-wide
# significant variants and loci (greedy 500 kb clumping on p), and IVW loci MR-MEGA cannot test.
# Outputs (DIR_META): ldsc_gc/inputs/*.txt.gz, ldsc_gc/mrmega_ldscgc.{result,log}, ldsc_gc/ivw_ldscgc.txt.gz,
#          ldsc_gc/comparison.csv, ldsc_gc/loci_<analysis>.csv
# Run from this folder: Rscript 06_meta_ldsc_gc.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
setDTthreads(8)
MRMEGA <- normalizePath(MRMEGA)
dir.create("ldsc_gc/inputs", recursive = TRUE, showWarnings = FALSE)
lam <- function(z2) median(z2, na.rm = TRUE) / qchisq(0.5, 1)
ic <- fread("ldsc/intercepts.csv")
files <- sprintf("harmonised/%s.txt.gz", ic$cohort)
stopifnot(all(file.exists(files)))

# ---- 1. corrected inputs -----------------------------------------------------------------------
for (i in seq_len(nrow(ic))) {
  out <- sprintf("ldsc_gc/inputs/%s.txt.gz", ic$cohort[i])
  if (file.exists(out)) next
  d <- fread(files[i]); k <- max(1, ic$intercept[i])
  d[, SE := SE * sqrt(k)]
  fwrite(d, out, sep = "\t")
  cat(sprintf("%-12s intercept %.3f (lambda %.3f) -> SE x %.4f\n", ic$cohort[i], ic$intercept[i], ic$lambda[i], sqrt(k)))
}

# ---- 2. MR-MEGA, no GC (paths without spaces: MR-MEGA splits its list on whitespace) -------------
if (!file.exists("ldsc_gc/mrmega_ldscgc.result")) {
  tmp <- "/tmp/new_meta_inputs_ldscgc"; dir.create(tmp, showWarnings = FALSE)
  for (f in list.files("ldsc_gc/inputs", full.names = TRUE)) file.symlink(normalizePath(f), file.path(tmp, basename(f)))
  writeLines(list.files(tmp, full.names = TRUE), "ldsc_gc/input_list.in")
  rc <- system2(MRMEGA, c("-i", "ldsc_gc/input_list.in", "--qt", "--pc", "3", "-o", "ldsc_gc/mrmega_ldscgc"))
  stopifnot(rc == 0)
}

# ---- 3. IVW ---------------------------------------------------------------------------------------
ivw_run <- function(dir) {
  fs <- list.files(dir, pattern = "\\.txt\\.gz$", full.names = TRUE)
  fs <- fs[!grepl("rsid_map", fs)]
  long <- rbindlist(lapply(fs, function(f) {
    d <- fread(f, select = c("MARKERNAME", "EA", "BETA", "SE", "CHROMOSOME", "POSITION"))
    d[, A := tstrsplit(MARKERNAME, ":", fixed = TRUE)[[3]]]
    d[, .(MARKERNAME, CHROMOSOME, POSITION, b = ifelse(EA == A, BETA, -BETA), w = 1 / SE^2)]
  }))
  long[, .(CHROMOSOME = CHROMOSOME[1], POSITION = POSITION[1], BETA = sum(b * w) / sum(w),
           SE = sqrt(1 / sum(w)), K = .N), by = MARKERNAME][, P := 2 * pnorm(-abs(BETA / SE))][]
}
if (!file.exists("ldsc_gc/ivw_ldscgc.txt.gz")) {
  iv_new <- ivw_run("ldsc_gc/inputs"); fwrite(iv_new, "ldsc_gc/ivw_ldscgc.txt.gz", sep = "\t")
} else iv_new <- fread("ldsc_gc/ivw_ldscgc.txt.gz")
iv_old <- fread("ivw/ivw_sensitivity.txt.gz", select = c("MARKERNAME", "CHROMOSOME", "POSITION", "K", "P"))

# ---- 4. compare -------------------------------------------------------------------------------------
read_mm <- function(f) {
  m <- fread(f, select = c("MarkerName", "Chromosome", "Position", "Ncohort", "chisq_association", "ndf_association"))
  # p recomputed from chi-square (this MR-MEGA build returns NaN p for large chi-square)
  m[, .(MARKERNAME = MarkerName, CHROMOSOME = Chromosome, POSITION = Position, K = Ncohort,
        P = pchisq(chisq_association, ndf_association, lower.tail = FALSE))]
}
clump <- function(d, win = 5e5) {      # greedy distance clumping of p < 5e-8
  s <- d[P < 5e-8][order(P)]; keep <- logical(nrow(s))
  for (ch in unique(s$CHROMOSOME)) {
    idx <- which(s$CHROMOSOME == ch); taken <- numeric(0)
    for (j in idx) if (!length(taken) || all(abs(s$POSITION[j] - taken) > win)) { keep[j] <- TRUE; taken <- c(taken, s$POSITION[j]) }
  }
  s[keep]
}
mm_old <- read_mm("mrmega/mrmega_primary.result")
mm_new <- read_mm("ldsc_gc/mrmega_ldscgc.result")
sets <- list(`MR-MEGA, lambda GC in + out (current primary)` = mm_old[is.finite(P)],
             `MR-MEGA, LDSC intercept, no output GC`        = mm_new[is.finite(P)],
             `IVW, lambda GC (current sensitivity)`          = iv_old[K >= 2],
             `IVW, LDSC intercept`                           = iv_new[K >= 2])
loci <- lapply(sets, clump)
for (n in names(loci)) fwrite(loci[[n]], sprintf("ldsc_gc/loci_%s.csv", gsub("[^A-Za-z]+", "_", n)))
cmp <- rbindlist(lapply(names(sets), function(n) data.table(
  analysis = n, variants_tested = nrow(sets[[n]]),
  lambda = lam(qchisq(sets[[n]]$P, 1, lower.tail = FALSE)),
  gw_variants = sum(sets[[n]]$P < 5e-8), gw_loci_500kb = nrow(loci[[n]]))))
# IVW (LDSC) lead variants that MR-MEGA (LDSC) could not test at all
untested <- loci[[4]][!MARKERNAME %in% sets[[2]]$MARKERNAME]
cmp[, note := ""]
cmp[4, note := sprintf("%d of these loci have a lead variant MR-MEGA did not test (too few cohorts)", nrow(untested))]
fwrite(cmp, "ldsc_gc/comparison.csv"); print(cmp)
cat(sprintf("\nMR-MEGA untested (SmallCohortCount etc.): %s of %s markers\n",
            format(sum(!is.finite(mm_new$P)), big.mark = ","), format(nrow(mm_new), big.mark = ",")))
