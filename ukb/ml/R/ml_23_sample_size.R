## ml_23_sample_size.R: TRIPOD item 8 sample-size adequacy (Riley et al. criteria) via
## pmsampsize (development) and pmvalsampsize (validation), for the binary targets
## actual_k1/k2/k3. Input: cfg$CACHE_DIR/04_outcomes.csv. Outputs:
## sample_size_development.csv (and sample_size_validation.csv) in cfg$OUT_DIR.
## The cohort is fixed, so this is an adequacy check, not a design calculation.

# Largest predictor count whose required sample size is still <= n available.
.max_supportable <- function(prev, n_avail, auc = 0.62) {
  grid <- c(60, 52, 45, 40, 35, 30, 25, 20, 15, 12, 10, 8, 6, 5, 4, 3, 2)
  for (p in grid) {
    r <- tryCatch(pmsampsize::pmsampsize(type = "b", cstatistic = auc,
                    parameters = p, prevalence = prev), error = function(e) NULL)
    if (is.null(r)) next
    need <- suppressWarnings(as.numeric(r$results_table[nrow(r$results_table), "Samp_size"]))
    if (is.finite(need) && need <= n_avail) return(p)
  }
  NA_integer_
}

sample_size_justification <- function(n_predictors = 52L,
                                      targets = c(k1 = "actual_k1", k2 = "actual_k2",
                                                  k3 = "actual_k3"),
                                      outcomes_csv = file.path(cfg$CACHE_DIR, "04_outcomes.csv"),
                                      val_n = NULL, val_prev = NULL) {
  if (!requireNamespace("pmsampsize", quietly = TRUE)) {
    vlog("pmsampsize not installed -- skipping sample-size justification", level = "warn")
    return(invisible(NULL))
  }
  o <- data.table::fread(outcomes_csv)
  rows <- list()
  for (nm in names(targets)) {
    y <- o[[targets[[nm]]]]
    n_obs <- sum(!is.na(y)); n_ev <- sum(y == 1L, na.rm = TRUE); prev <- n_ev / n_obs
    # pmsampsize derives the anticipated Cox-Snell R2 from the observed AUC
    auc <- 0.62                                    # observed across cells
    r2  <- tryCatch(pmsampsize::pmsampsize(type = "b", cstatistic = auc,
                                           parameters = n_predictors, prevalence = prev)$results_table,
                    error = function(e) NULL)
    if (is.null(r2)) next
    need <- suppressWarnings(as.numeric(r2[nrow(r2), "Samp_size"]))
    epp  <- suppressWarnings(as.numeric(r2[nrow(r2), "EPP"]))
    rows[[nm]] <- data.frame(
      target = targets[[nm]], n_available = n_obs, events = n_ev,
      prevalence = round(prev, 4), predictors = n_predictors,
      n_required = need, epp_required = epp,
      epp_available = round(n_ev / n_predictors, 1),
      adequate = n_obs >= need,
      # largest predictor count the available n supports
      max_predictors = .max_supportable(prev, n_obs, auc))
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) return(invisible(NULL))
  utils::write.csv(out, file.path(cfg$OUT_DIR, "sample_size_development.csv"),
                   row.names = FALSE)

  # ---- validation cohort (pmvalsampsize) ----
  vout <- NULL
  if (!is.null(val_n) && !is.null(val_prev) &&
      requireNamespace("pmvalsampsize", quietly = TRUE)) {
    vout <- tryCatch({
      # `lpcstat` gives pmvalsampsize the linear-predictor distribution it requires
      r <- pmvalsampsize::pmvalsampsize(type = "b", prevalence = val_prev,
                                        cstatistic = 0.62, lpcstat = 0.62,
                                        oeciwidth = 0.2, csciwidth = 0.2,
                                        cstatciwidth = 0.1)
      data.frame(val_n_available = val_n, val_prevalence = val_prev,
                 val_n_required = as.numeric(r$sample_size),
                 adequate = val_n >= as.numeric(r$sample_size))
    }, error = function(e) { vlog("pmvalsampsize failed: ", conditionMessage(e), level = "warn"); NULL })
    if (!is.null(vout))
      utils::write.csv(vout, file.path(cfg$OUT_DIR, "sample_size_validation.csv"),
                       row.names = FALSE)
  }
  vlog("sample size: ", sum(out$adequate), " of ", nrow(out),
       " development target(s) meet the Riley criteria", level = "ok")
  list(development = out, validation = vout)
}
