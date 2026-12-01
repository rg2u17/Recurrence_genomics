## ml_05_pmhx.R: the 21 EAU comorbidity flags, recurrent UTI and age at first stone,
## from pmhx_cleaned_1..4.rds and age_at_first_stone_df.rds (hand-offs of the grid
## analysis, ukb/recurrence_models). NA flags -> 0.
## Outputs: cfg$CACHE_DIR/05_pmhx.csv (key = participant_id), 05_pmhx_timevarying.csv.

# The 21 EAU high-risk component flags (as in the grid analysis). Recurrent UTI is
# a separate covariate (`uti_col`), outside the EAU block.
eau_cond_cols <- c(
  "metabolic_disorder", "metabolic_syndrome", "hyperpth",
  "immunosuppression", "transplant_immunosuppression",
  "pkd", "msk", "bowel_surgery", "ibd", "malabsorption",
  "sarcoidosis", "spinal_injury", "cf", "pujo", "diverticulum",
  "ureteric_stricture", "vur", "single_kidney",
  "ileal_conduit", "eating_disorder", "horshoe_kidney")

uti_col <- "uti"          # standalone covariate, deliberately outside eau_cond_cols

# Comorbidity flags re-ascertained at each starting event (pmhx_cleaned_k = state
# at the k-th stone), joined by (participant_id, from_event). Missing per-event
# files fall back to the baseline frame, with a warning.
build_pmhx_tv <- function() {
  keep <- c(eau_cond_cols, uti_col)
  out <- list(); missing <- integer(0)
  for (k in 1:4) {
    nm <- if (k == 1L) "pmhx" else paste0("pmhx", k)
    f  <- tryCatch(input_file(nm), error = function(e) NA_character_)
    if (is.na(f) || !file.exists(f)) { missing <- c(missing, k); next }
    d <- readRDS(f) |> tibble::as_tibble() |>
      dplyr::mutate(participant_id = as.character(participant_id))
    out[[length(out) + 1L]] <- d |>
      dplyr::select(participant_id, dplyr::any_of(keep)) |>
      dplyr::mutate(from_event = k)
  }
  if (!length(out)) { vlog("pmhx_tv: no per-event frames found", level = "warn"); return(NULL) }
  tv <- dplyr::bind_rows(out)
  if (length(missing)) {
    base1 <- dplyr::filter(tv, from_event == 1L)
    if (nrow(base1))
      tv <- dplyr::bind_rows(tv, dplyr::bind_rows(lapply(missing, function(k)
        dplyr::mutate(base1, from_event = k))))
    vlog("pmhx_tv: per-event frames missing for starting event(s) ",
         paste(missing, collapse = ", "), " -- baseline flags reused there, so ",
         "comorbidity is treated as FIXED for those transitions", level = "warn")
  }
  tv <- dplyr::distinct(tv, participant_id, from_event, .keep_all = TRUE)
  data.table::fwrite(tv, file.path(cfg$CACHE_DIR, "05_pmhx_timevarying.csv"))
  vlog("pmhx_tv: ", nrow(tv), " participant-transition rows across ",
       dplyr::n_distinct(tv$from_event), " starting events", level = "ok")
  tv
}

build_pmhx <- function() {
  vlog("pmhx: reading EAU comorbidity flags + age-at-first-stone (from grid_search RDS) ...")
  pmhx_path <- input_file("pmhx"); age_path <- input_file("age")
  if (!file.exists(pmhx_path))
    stop("Missing pmhx_cleaned_1.rds. Re-knit the grid analysis (ukb/recurrence_models) ",
         "(it saves pmhx_cleaned_1.rds + age_at_first_stone_df.rds), then re-run ",
         "bootstrap_inputs().")
  if (!file.exists(age_path))
    stop("Missing age_at_first_stone_df.rds — see note above.")

  pmhx <- readRDS(pmhx_path) |> tibble::as_tibble() |>
    dplyr::mutate(participant_id = as.character(participant_id))
  age  <- readRDS(age_path)  |> tibble::as_tibble() |>
    dplyr::mutate(participant_id = as.character(participant_id))

  # uti_col is selected explicitly: it is outside eau_cond_cols but must reach
  # the static frame that build_feature_groups() reads.
  want    <- c(eau_cond_cols, uti_col)
  present <- intersect(want, names(pmhx))
  if (length(present) < length(want))
    vlog("pmhx: missing condition cols: ",
         paste(setdiff(want, present), collapse = ", "), level = "warn")

  flags <- pmhx |>
    dplyr::select(participant_id, dplyr::all_of(present)) |>
    dplyr::mutate(dplyr::across(-participant_id,
                                ~ as.integer(replace(., is.na(.), 0L) >= 1)))

  age_f <- age |>
    dplyr::transmute(participant_id,
                     age_at_first_stone = as.numeric(age_at_first_stone),
                     age_lt_25 = as.integer(age_at_first_stone < 25))

  flags |>
    dplyr::full_join(age_f, by = "participant_id") |>
    dplyr::distinct(participant_id, .keep_all = TRUE)
}
