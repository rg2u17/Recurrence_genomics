## ml_06_merge.R: joins diet, serum, genetics, outcomes and comorbidities for the
## stone-former cohort, picks the PRS p-threshold (best AUC for >=1 event at 5 y,
## or cfg$PRS_FIXED_THRESHOLD) and builds PRS_cont plus six dichotomisations.
## Outputs: cfg$CACHE_DIR/06_merged.csv (one row per participant), 06_best_prs.txt.

# 6 dichotomisation display labels + collision-safe clean names.
prs_dich_names <- c("Optimal cutpoint (≥)", "Optimal cutpoint (≤)",
                    "Top decile", "Bottom decile",
                    "Top quartile", "Bottom quartile")
clean_dich_name <- function(x) {
  base <- gsub("[^A-Za-z0-9]+", "_", x)
  suff <- dplyr::case_when(grepl("≥", x) ~ "ge",
                           grepl("≤", x) ~ "le", TRUE ~ "")
  paste0(base, suff)
}
dich_clean <- stats::setNames(clean_dich_name(prs_dich_names), prs_dich_names)

.read_cache <- function(n) {
  p <- file.path(cfg$CACHE_DIR, n)
  if (!file.exists(p)) stop("missing cache: ", n, " — run its stage first.")
  data.table::fread(p) |> tibble::as_tibble() |>
    dplyr::mutate(participant_id = as.character(participant_id))
}

build_merge <- function() {
  diet  <- .read_cache("01_diet.csv")
  serum <- .read_cache("02_serum.csv")
  gen   <- .read_cache("03_genetics.csv")
  out   <- .read_cache("04_outcomes.csv")
  pmhx  <- .read_cache("05_pmhx.csv")

  # Best threshold is chosen on the UKB (training-source) PRS only.
  prs_ukb_cols <- grep("^PRS_p.*_ukb$", names(gen), value = TRUE)
  if (!length(prs_ukb_cols)) {
    # no UKB PRS — fall back to whatever PRS columns exist (single cohort)
    prs_ukb_cols <- grep("^PRS_p", names(gen), value = TRUE)
    if (!length(prs_ukb_cols)) stop("no PRS columns in genetics cache (03).")
  }

  # Direction is fixed (cases score higher), so an inverted score gives AUC < 0.5.
  auc1 <- function(score, y) {
    ok <- is.finite(score) & !is.na(y)
    if (sum(ok) < 10 || length(unique(y[ok])) < 2) return(NA_real_)
    as.numeric(pROC::auc(pROC::roc(y[ok], score[ok], levels = c(0, 1),
                                   direction = "<", quiet = TRUE)))
  }
  coh <- gen |>
    dplyr::inner_join(dplyr::select(out, participant_id, actual_k1),
                      by = "participant_id")
  aucs <- vapply(prs_ukb_cols, function(cn) auc1(coh[[cn]], coh$actual_k1), numeric(1))
  best_ukb <- if (all(is.na(aucs))) prs_ukb_cols[1] else names(which.max(aucs))
  # cfg$PRS_FIXED_THRESHOLD (set in both definition configs) overrides the best-AUC pick.
  if (!is.null(cfg$PRS_FIXED_THRESHOLD)) {
    best_ukb <- paste0("PRS_p", cfg$PRS_FIXED_THRESHOLD, "_ukb")
    if (!best_ukb %in% prs_ukb_cols) stop("merge: cfg$PRS_FIXED_THRESHOLD column ", best_ukb, " not in the genetics cache.")
    vlog("merge: PRS threshold FIXED at p", cfg$PRS_FIXED_THRESHOLD, " (best-AUC pick would be ",
         names(which.max(aucs)), ")", level = "warn")
  }
  best_thr <- sub("_ukb$", "", sub("^PRS_p", "", best_ukb))
  best_aou <- paste0("PRS_p", best_thr, "_aou")
  if (!best_aou %in% names(gen)) {        # AoU PRS absent -> test reuses UKB
    vlog("merge: AoU PRS column ", best_aou, " absent — test rows reuse UKB PRS.",
         level = "warn")
    best_aou <- best_ukb
  }
  vlog("merge: best PRS threshold = p", best_thr,
       " (UKB train AUC = ", round(suppressWarnings(max(aucs, na.rm = TRUE)), 4),
       "); test source = ", best_aou)
  # Orientation guards: stops if the training PRS has AUC < 0.5 in the risk
  # direction, or if the training and test PRS do not correlate positively.
  if (!is.na(aucs[[best_ukb]]) && aucs[[best_ukb]] < 0.5)
    stop("merge: training PRS ", best_ukb, " has AUC ", round(aucs[[best_ukb]], 4),
         " < 0.5 in the risk direction: the score is sign-inverted (cfg$PRS_NEGATE_PREFIXES).")
  if (!identical(best_aou, best_ukb)) {
    r_tt <- stats::cor(gen[[best_ukb]], gen[[best_aou]], use = "complete.obs")
    vlog("merge: cor(train ", best_ukb, ", test ", best_aou, ") = ", round(r_tt, 3),
         level = if (r_tt > 0) "ok" else "warn")
    if (!is.finite(r_tt) || r_tt <= 0)
      stop("merge: training and test PRS are not positively correlated (r = ",
           round(r_tt, 3), "); one of them is sign-inverted (cfg$PRS_NEGATE_PREFIXES).")
  }
  writeLines(c(paste0("train_ukb=", best_ukb), paste0("test_aou=", best_aou)),
             file.path(cfg$CACHE_DIR, "06_best_prs.txt"))

  # Cut-offs are derived on the UKB (training) PRS and applied to both score sources.
  cpd <- coh |> dplyr::filter(!is.na(actual_k1) & is.finite(.data[[best_ukb]]))
  .cp <- function(dir) tryCatch(
    cutpointr::cutpointr(cpd, x = !!rlang::sym(best_ukb), class = actual_k1,
                         pos_class = 1L, direction = dir,
                         method = cutpointr::maximize_metric,
                         metric = cutpointr::youden, silent = TRUE)$optimal_cutpoint,
    error = function(e) stats::median(cpd[[best_ukb]], na.rm = TRUE))
  cp_ge <- .cp(">="); cp_le <- .cp("<=")
  pv <- gen[[best_ukb]]
  qd_top <- stats::quantile(pv, 0.90, na.rm = TRUE, names = FALSE)
  qd_bot <- stats::quantile(pv, 0.10, na.rm = TRUE, names = FALSE)
  qq_top <- stats::quantile(pv, 0.75, na.rm = TRUE, names = FALSE)
  qq_bot <- stats::quantile(pv, 0.25, na.rm = TRUE, names = FALSE)

  # Build the 7 PRS feature columns from a given source PRS column. `suffix`
  # is "" for the canonical (UKB-default) columns or "_aou" for the test source.
  make_prs <- function(df, src, suffix = "") {
    s <- df[[src]]
    stats::setNames(
      list(s,
           as.integer(s >= cp_ge), as.integer(s <= cp_le),
           as.integer(s >= qd_top), as.integer(s <= qd_bot),
           as.integer(s >= qq_top), as.integer(s <= qq_bot)),
      paste0(c("PRS_cont", "Optimal_cutpoint_ge", "Optimal_cutpoint_le",
               "Top_decile", "Bottom_decile", "Top_quartile", "Bottom_quartile"),
             suffix))
  }

  merged <- out |>
    dplyr::left_join(pmhx,  by = "participant_id") |>
    dplyr::left_join(diet,  by = "participant_id") |>
    dplyr::left_join(serum, by = "participant_id") |>
    dplyr::left_join(gen,   by = "participant_id")
  merged <- merged |>
    dplyr::bind_cols(tibble::as_tibble(make_prs(merged, best_ukb, "")),    # canonical = UKB
                     tibble::as_tibble(make_prs(merged, best_aou, "_aou"))) |>
    dplyr::distinct(participant_id, .keep_all = TRUE)

  vlog("merge: ", nrow(merged), " participants x ", ncol(merged), " columns")
  merged
}
