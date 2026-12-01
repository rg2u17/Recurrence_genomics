## ml_03_genomics.R: the KSD polygenic score at each p-threshold for both
## discovery sources, scored in UK Biobank: UKB/meta-analysis (_ukb, training)
## and AoU-discovered (_aou, held-out test). Genetic PCs are not used as features.
## Output: cfg$CACHE_DIR/03_genetics.csv (key = participant_id).

build_genomics <- function() {
  ## ---- PRS (4 thresholds x 2 discovery cohorts) ----
  # ml_06 derives PRS_cont and its dichotomisations from the _ukb set; ml_09 swaps
  # the _aou set onto the held-out test rows.
  # Profiles whose prefix is in cfg$PRS_NEGATE_PREFIXES are negated on loading, so
  # every PRS column reads higher = higher genetic risk.
  load_one_prs <- function(thr, prefix, suffix) {
    p <- prs_input_path(thr, prefix)
    if (!file.exists(p)) { vlog("PRS missing: ", basename(p), level = "warn"); return(NULL) }
    sgn <- if (prefix %in% cfg$PRS_NEGATE_PREFIXES) -1 else 1
    data.table::fread(p) |> tibble::as_tibble() |>
      dplyr::transmute(participant_id = as.character(IID),
                       !!paste0("PRS_p", thr, suffix) := sgn * SCORE)
  }
  load_cohort <- function(prefix, suffix) {
    l <- Filter(Negate(is.null),
                lapply(prs_thresholds_for(prefix), load_one_prs, prefix = prefix, suffix = suffix))
    if (length(l))
      Reduce(function(a, b) dplyr::full_join(a, b, by = "participant_id"), l)
    else NULL
  }
  prs_ukb <- load_cohort(cfg$PRS_PREFIX_UKB, "_ukb")
  prs_aou <- load_cohort(cfg$PRS_PREFIX_AOU, "_aou")
  for (pf in intersect(c(cfg$PRS_PREFIX_UKB, cfg$PRS_PREFIX_AOU), cfg$PRS_NEGATE_PREFIXES))
    vlog("genomics: ", pf, "* SCORE negated on loading (sign-inverted profiles; config.R)",
         level = "warn")
  # Recurrent-event PRS: used only when REC_score.<thr>.profile files are present.
  prs_rec <- if (isTRUE(cfg$USE_REC_PRS)) load_cohort(cfg$PRS_PREFIX_REC, "_rec") else NULL
  if (is.null(prs_rec))
    vlog("genomics: recurrent-event PRS (", cfg$PRS_PREFIX_REC %||% "REC_score.",
         "*.profile) not present - continuing without it (expected until the ",
         "recurrence GWAS is run)")
  else
    vlog("genomics: recurrent-event PRS loaded (", ncol(prs_rec) - 1L,
         " threshold column(s))", level = "ok")
  if (is.null(prs_ukb))
    vlog("genomics: UKB PRS (", cfg$PRS_PREFIX_UKB, "*.profile) NOT found — ",
         "training PRS will be missing!", level = "warn")
  if (is.null(prs_aou))
    vlog("genomics: AoU PRS (", cfg$PRS_PREFIX_AOU, "*.profile) NOT found — ",
         "test rows will fall back to the UKB PRS.", level = "warn")
  prs <- Reduce(function(a, b) if (is.null(a)) b else if (is.null(b)) a else
                  dplyr::full_join(a, b, by = "participant_id"),
                list(prs_ukb, prs_aou, prs_rec))
  if (is.null(prs)) prs <- tibble::tibble(participant_id = character(0))

  out <- prs

  out |>
    dplyr::filter(!is.na(participant_id)) |>
    dplyr::distinct(participant_id, .keep_all = TRUE)
}

# PRS column prefix (columns are resolved dynamically downstream).
genomics_prs_prefix <- "PRS_p"
