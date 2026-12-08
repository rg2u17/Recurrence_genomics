## run_kim_jackknife_ukb.R: check of the inference for Kim's C: the reported leave-one-out jackknife SE
## and the analytic U-statistic SE (ml_30) against resampling SEs, UK Biobank test split, primary model
## and EAU, whole follow-up and 5 y. SEs compared (participant = unit throughout):
##   analytic        ml_30 kim_cindex (Hoeffding projection)
##   bootstrap       participant bootstrap, B = 500
##   jk_loo          leave-one-out jackknife, var = (n-1)/n * sum (t_-i - mean)^2
##   jk_grouped10    Spain et al. non-overlapping grouped jackknife, G = 10 groups of
##                   ~10%: var = (G-1)/G * sum (t_-g - mean)^2
##   jk_delete_d     random delete-d (d = 10%, R = 200), Shao & Wu scaling:
##                   var = (n-d)/(d*R) * sum (t_r - mean)^2
##   spain_literal_grouped  (R-1)/R * sum over the R = 200 random delete-d replicates
##                   (the paper's formula applied to its randomised design)
##   spain_literal_loo      sqrt(sum (d - jk_i)^2 / n) / sqrt(n) (the paper's LOO formula)
## Writes kim_se_check.csv to cfg$OUT_DIR (aggregate only).
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_kim_jackknife_ukb.R   (from ukb/ml/)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_30_kim_cindex.R")
load_ml_packages()
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv"
                else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))
pk <- "pwp_gt_all_portable_prs_ag"
s  <- .ag_scores(registry[[pk]], clean_df, ag_df, "test")
ev <- as.data.frame(s$df); ev$participant_id <- as.character(ev$participant_id)
eau_lp <- .eau_reference_lp(s$train_pids, ev, clean_df, ag_df)
first <- function(x) { o <- order(ev$participant_id, ev$tstart); f <- !duplicated(ev$participant_id[o])
  stats::setNames(x[o][f], ev$participant_id[o][f]) }
sc <- first(s$pred); ea <- first(eau_lp)
ok <- is.finite(ev$tstart) & is.finite(ev$tstop) & ev$tstop > ev$tstart
ev <- ev[ok, ]; rows_of <- split(seq_len(nrow(ev)), ev$participant_id); ids <- names(rows_of)
n <- length(ids)

stat <- function(sel, tau) {                 # sel: participant ids (may repeat)
  r <- unlist(rows_of[sel], use.names = FALSE)
  newid <- rep(seq_along(sel), lengths(rows_of[sel]))
  pp <- kim_prep(newid, ev$tstart[r], ev$tstop[r], ev$event[r], tau = tau)
  src <- sel[as.integer(pp$pid)]
  k <- kim_cindex(pp, cbind(primary = unname(sc[src])), unname(ea[src]))
  c(C_model = k$C_kim_model, C_eau = k$C_kim_eau, delta = k$delta_kim)
}
out <- list()
for (tau in c(Inf, 5)) {
  t0 <- Sys.time(); set.seed(cfg$SEED)
  full_pp <- kim_prep(ev$participant_id, ev$tstart, ev$tstop, ev$event, tau = tau)
  k0 <- kim_cindex(full_pp, cbind(primary = unname(sc[full_pp$pid])), unname(ea[full_pp$pid]))
  est <- c(C_model = k0$C_kim_model, C_eau = k0$C_kim_eau, delta = k0$delta_kim)
  se_an <- c((k0$C_kim_model_hi - k0$C_kim_model) / 1.96, (k0$C_kim_eau_hi - k0$C_kim_eau) / 1.96,
             (k0$delta_kim_hi - k0$delta_kim) / 1.96)
  bt  <- t(vapply(1:500, function(b) stat(sample(ids, n, replace = TRUE), tau), numeric(3)))
  loo <- t(vapply(ids, function(i) stat(setdiff(ids, i), tau), numeric(3)))
  perm <- sample(ids); grp <- cut(seq_len(n), 10, labels = FALSE)
  g10 <- t(vapply(1:10, function(g) stat(perm[grp != g], tau), numeric(3)))
  d <- round(0.1 * n)
  rdd <- t(vapply(1:200, function(r) stat(setdiff(ids, sample(ids, d)), tau), numeric(3)))
  vj  <- function(m, f) apply(m, 2, function(x) f(x))
  se <- rbind(
    analytic              = se_an,
    bootstrap             = apply(bt, 2, stats::sd),
    jk_loo                = vj(loo, function(x) sqrt((n - 1) / n * sum((x - mean(x))^2))),
    jk_grouped10          = vj(g10, function(x) sqrt(9 / 10 * sum((x - mean(x))^2))),
    jk_delete_d           = vj(rdd, function(x) sqrt((n - d) / (d * 200) * sum((x - mean(x))^2))),
    spain_literal_grouped = vj(rdd, function(x) sqrt(199 / 200 * sum((x - mean(x))^2))),
    spain_literal_loo     = sapply(1:3, function(j) sqrt(sum((est[j] - loo[, j])^2) / n) / sqrt(n)))
  out[[length(out) + 1]] <- data.frame(
    tau = if (is.finite(tau)) "5 y" else "whole follow-up", method = rownames(se),
    se_C_model = se[, 1], se_C_eau = se[, 2], se_delta = se[, 3],
    est_C_model = est[1], est_C_eau = est[2], est_delta = est[3], n_participants = n, row.names = NULL)
  cat(sprintf("tau %s done in %.1f min\n", out[[length(out)]]$tau[1],
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
res <- do.call(rbind, out)
print(res, digits = 3)
data.table::fwrite(res, file.path(cfg$OUT_DIR, "kim_se_check.csv"))
cat("done:", cfg$OUT_DIR, "\n")
