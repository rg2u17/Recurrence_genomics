# =============================================================================
# 08_leaveout_metas.R -- leave-target-out IVW meta-analyses (sensitivity S4/S5 and PRS weights)
# -----------------------------------------------------------------------------
# For each target (AoU, UKB) the cohorts of the meta-analysis except the target's own are combined
# by fixed-effect IVW. Genomic control:
#   GC = "ldsc" (default, as the primary meta): each cohort's SE x sqrt(LDSC intercept) from
#        ldsc/intercepts.csv, then each output file's own LDSC intercept (LD scores of its ancestry;
#        EUR for the all-ancestry and SAS files) applied the same way if > 1.
#        Output -> leaveout_ldsc/<target>/ (+ meta_intercepts.csv). Used by 09_sensitivity_occurrence.R
#        (S4, S5) and by the PRS weights (prs_weights/).
#   GC = "lambda" (sensitivity): SE x sqrt(lambda) per cohort -> leaveout/<target>/. Used by the
#        leave-AoU-out MR-MEGA (20_mrmega_leaveout_aou.sh, 21_fuma_leaveout_aou.R).
#   all-ancestry  -> C+T source (columns: SNP CHR POS EA NEA BETA SE P N)
#   per ancestry  -> EUR (LDpred2-auto, PRS-CSx), EAS / AFR / AMR (PRS-CSx; plus SAS for UKB)
# Variants: present in >= 2 cohorts for the all-ancestry file; any cohort for the per-ancestry files
# (some ancestries have a single cohort). GRCh38. SNP = the allele-order-free marker (chr:pos:A:B);
# rsID added from FinnGen R12 (PRS-CSx needs rsIDs). CKB is included when harmonised/ckb_eas.txt.gz exists.
# Output (DIR_META): leaveout_ldsc/<target>/ or leaveout/<target>/: {all,eur,eas,afr,amr[,sas]}_ivw.txt.gz, cohorts.txt
# Run from this folder: GC=ldsc Rscript 08_leaveout_metas.R; GC=lambda Rscript 08_leaveout_metas.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
setDTthreads(8)
lam <- function(b, s) median((b / s)^2, na.rm = TRUE) / qchisq(0.5, 1)
ANC <- c(finngen_r12 = "eur", ukb_wgs_eur = "eur", bbj_eas = "eas", ckb_eas = "eas",
         aou_afr = "afr", aou_amr = "amr", aou_eas = "eas", aou_eur = "eur", aou_sas = "sas", aou_mid = "mid",
         mvp_eur = "eur", mvp_afr = "afr", mvp_his = "amr")
TARGETS <- list(aou = "^aou_", ukb = "^ukb_")          # cohorts removed for each target
have <- sub("\\.txt\\.gz$", "", setdiff(list.files("harmonised", pattern = "\\.txt\\.gz$"), "rsid_map.txt.gz"))
stopifnot(all(have %in% names(ANC)))
rs <- fread("harmonised/rsid_map.txt.gz")
GC <- Sys.getenv("GC", "ldsc")
stopifnot(GC %in% c("ldsc", "lambda"))
OUT_ROOT <- if (GC == "ldsc") "leaveout_ldsc" else "leaveout"
if (GC == "ldsc") {
  suppressMessages(library(bigsnpr))
  INT <- setNames(fread("ldsc/intercepts.csv")$intercept, fread("ldsc/intercepts.csv")$cohort)
  stopifnot(all(have %in% names(INT)))
  LDREF <- c(all = "eur", eur = "eur", eas = "eas", afr = "afr", amr = "amr", sas = "eur")
  LD <- lapply(setNames(nm = unique(LDREF)), function(a) fread(sprintf("ldsc/ld_%s.tsv.gz", a), select = c("SNP", "L2")))
  # LDSC intercept of a meta-analysis output (HapMap3 SNPs by rsID, MHC out, chi2 < 80)
  meta_int <- function(m, ref) {
    d <- merge(m[!is.na(rsid) & !(CHR == 6 & POS > 25e6 & POS < 34e6), .(rsid, chi2 = (BETA / SE)^2)],
               LD[[ref]], by.x = "rsid", by.y = "SNP")[!duplicated(rsid)][chi2 < 80]
    set.seed(1); f <- snp_ldsc(d$L2, nrow(LD[[ref]]), d$chi2, sample_size = 1, blocks = 200)
    c(int = f[["int"]], se = f[["int_se"]], mean_chi2 = mean(d$chi2))
  }
  MI <- list()
}

load_cohort <- function(k) {
  d <- fread(sprintf("harmonised/%s.txt.gz", k))
  l <- if (GC == "ldsc") INT[[k]] else lam(d$BETA, d$SE)
  if (l > 1) d[, SE := SE * sqrt(l)]
  d[, A := tstrsplit(MARKERNAME, ":", fixed = TRUE)[[3]]]
  d[, .(MARKERNAME, CHR = CHROMOSOME, POS = POSITION, b = ifelse(EA == A, BETA, -BETA), w = 1 / SE^2, N, cohort = k)]
}
# meta-level correction (GC = "ldsc" only): the output's own intercept, if > 1
correct <- function(m, tg, an) {
  if (GC != "ldsc") return(m)
  mi <- meta_int(m, LDREF[[an]])
  MI[[length(MI) + 1]] <<- data.table(target = tg, file = an, ld_ref = LDREF[[an]], intercept = mi[["int"]],
                                      intercept_se = mi[["se"]], mean_chi2 = mi[["mean_chi2"]], applied = mi[["int"]] > 1)
  if (mi[["int"]] > 1) m[, `:=`(SE = SE * sqrt(mi[["int"]]), P = 2 * pnorm(-abs(BETA / (SE * sqrt(mi[["int"]])))))]
  cat(sprintf("    meta-level intercept (%s LD): %.3f (SE %.3f)%s\n", toupper(LDREF[[an]]), mi[["int"]], mi[["se"]],
              if (mi[["int"]] > 1) " -> applied" else " -> not applied (<= 1)"))
  m
}
ivw <- function(long, min_k) {
  m <- long[, .(CHR = CHR[1], POS = POS[1], BETA = sum(b * w) / sum(w), SE = sqrt(1 / sum(w)), N = sum(N), K = .N),
            by = MARKERNAME][K >= min_k]
  m[, P := 2 * pnorm(-abs(BETA / SE))]
  m[, c("EA", "NEA") := tstrsplit(MARKERNAME, ":", fixed = TRUE)[3:4]]   # BETA refers to EA
  m <- merge(m, rs, by = "MARKERNAME", all.x = TRUE)
  m[order(CHR, POS), .(SNP = MARKERNAME, rsid, CHR, POS, EA, NEA, BETA, SE, P, N, K)]
}

for (tg in names(TARGETS)) {
  keep <- have[!grepl(TARGETS[[tg]], have)]
  out <- file.path(OUT_ROOT, tg); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  writeLines(keep, file.path(out, "cohorts.txt"))
  cat(sprintf("\n==== target %s: %d cohorts (%s)\n", toupper(tg), length(keep), paste(keep, collapse = ", ")))
  long <- rbindlist(lapply(keep, load_cohort))
  a <- correct(ivw(long, 2), tg, "all")
  fwrite(a, file.path(out, "all_ivw.txt.gz"), sep = "\t")
  cat(sprintf("  all-ancestry: %s variants | %d at p < 5e-8 | lambda %.3f\n",
              format(nrow(a), big.mark = ","), sum(a$P < 5e-8), lam(a$BETA, a$SE)))
  for (an in setdiff(unique(ANC[keep]), "mid")) {
    ks <- keep[ANC[keep] == an]
    p <- correct(ivw(long[cohort %in% ks], 1), tg, an)
    fwrite(p, file.path(out, sprintf("%s_ivw.txt.gz", an)), sep = "\t")
    cat(sprintf("  %s (%s): %s variants | %d at p < 5e-8 | N max %s\n", toupper(an), paste(ks, collapse = "+"),
                format(nrow(p), big.mark = ","), sum(p$P < 5e-8), format(max(p$N), big.mark = ",")))
  }
  rm(long, a); invisible(gc())
}
if (GC == "ldsc") { fwrite(rbindlist(MI), file.path(OUT_ROOT, "meta_intercepts.csv")); cat("\nwrote", file.path(OUT_ROOT, "meta_intercepts.csv"), "\n") }
