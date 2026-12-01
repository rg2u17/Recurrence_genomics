## ml_04_outcomes.R: reshapes the recurrence hand-offs of the grid analysis
## (ukb/recurrence_models) into binary 5-year targets actual_k1/k2/k3, eau_high,
## prior_gap_months, the intervention at each stone and counting-process (tstart, tstop] intervals.
## Outputs: cfg$CACHE_DIR/04_outcomes.csv, 04_ag_intervals.csv, 04_outcomes_grid.csv.

.load_recurrence_inputs <- function() {
  tl <- read_ukb(input_file("transitions")) |>
    dplyr::mutate(participant_id = as.character(participant_id))
  dd <- read_ukb(input_file("dates")) |>
    dplyr::mutate(participant_id = as.character(participant_id),
                  index_date = as.Date(index_date))
  ev <- read_ukb(input_file("events")) |>
    dplyr::mutate(participant_id = as.character(participant_id),
                  event_date = as.Date(event_date))
  for (c in c("from_date","to_date","last_date"))
    if (c %in% names(tl)) tl[[c]] <- as.Date(tl[[c]])
  list(tl = tl, dd = dd, ev = ev)
}

## ---- intervention at the stone that opens each prediction -----------------
## Each interval / per-event row carries the intervention of the stone it starts
## from (the most definitive in that episode), as three 0/1 columns against colic.
last_stone_cols <- c("last_stone_eswl", "last_stone_urs", "last_stone_pcnl_open")

.event_presentation <- function() {
  # Read from event_presentation_ukb.csv, else the $m6 element of
  # event_covariates_ukb.rds; checked against event_dates_long below.
  f  <- input_file("presentation"); fr <- input_file("event_cov")
  p <- if (file.exists(f)) data.table::fread(f, data.table = FALSE)
       else if (file.exists(fr)) as.data.frame(readRDS(fr)$m6)
       else stop("Missing both event_presentation_ukb.csv and event_covariates_ukb.rds. Re-run ",
                 "the grid analysis (ukb/recurrence_models), then ",
                 "bootstrap_inputs().")
  if (is.null(p) || !nrow(p)) stop("event_covariates_ukb.rds has no $m6 element")
  p <- p |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     event_num = as.integer(event_num), event_date = as.Date(event_date),
                     presentation = as.character(presentation))
  bad <- setdiff(unique(p$presentation), c("Colic", "ESWL", "URS", "PCNL/open"))
  if (length(bad)) stop("event_presentation: unexpected level(s) ", paste(bad, collapse = ", "))
  # Must be the same episodes as the event dates the outcomes are built from.
  ev <- read_ukb(input_file("events")) |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     event_num = as.integer(event_num), event_date = as.Date(event_date))
  chk <- dplyr::left_join(ev, p, by = c("participant_id", "event_num"), suffix = c("", ".p"))
  n_miss <- sum(is.na(chk$presentation)); n_date <- sum(chk$event_date != chk$event_date.p, na.rm = TRUE)
  if (n_miss || n_date)
    stop(sprintf("event_presentation does not match event_dates_long: %d event(s) missing, %d with a different date. ",
                 n_miss, n_date), "Copy both from the same run of the grid analysis (ukb/recurrence_models).")
  vlog("event_presentation: ", nrow(p), " stone events | ",
       paste(sprintf("%s %.1f%%", names(table(p$presentation)),
                     100 * as.numeric(prop.table(table(p$presentation)))), collapse = ", "),
       level = "ok")
  p |> dplyr::transmute(participant_id, event_num,
                        last_stone_eswl      = as.integer(presentation == "ESWL"),
                        last_stone_urs       = as.integer(presentation == "URS"),
                        last_stone_pcnl_open = as.integer(presentation == "PCNL/open"))
}
.attach_last_stone <- function(d, event_col) {
  p <- .event_presentation()
  d |>
    dplyr::mutate(.pid = as.character(participant_id), .k = as.integer(.data[[event_col]])) |>
    dplyr::select(-dplyr::any_of(last_stone_cols)) |>
    dplyr::left_join(p, by = c(".pid" = "participant_id", ".k" = "event_num")) |>
    dplyr::select(-.pid, -.k)
}


## ---- within-horizon event counts -------------------------------------------
## Counts only events in (start_date, start_date + FOLLOW_UP_YRS] from the
## uncapped per-event date table; `subsequent_events` is a lifetime count and is
## not used as a label.
.horizon_counts <- function(start_df, id_col = "participant_id",
                            start_col = "start_date",
                            horizon = cfg$FOLLOW_UP_YRS) {
  ev <- data.table::fread(input_file("events")) |>
    tibble::as_tibble() |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     event_date = as.Date(event_date))
  keys <- start_df |>
    dplyr::transmute(participant_id = as.character(.data[[id_col]]),
                     .start = as.Date(.data[[start_col]])) |>
    dplyr::distinct()
  ev |>
    dplyr::inner_join(keys, by = "participant_id",
                      relationship = "many-to-many") |>
    dplyr::filter(event_date > .start,
                  as.numeric(event_date - .start) / 365.25 <= horizon) |>
    dplyr::count(participant_id, .start, name = "subsequent_events_horizon")
}

.attach_horizon <- function(d, start_col) {
  hc <- .horizon_counts(d, start_col = start_col)
  d |>
    dplyr::mutate(.pid = as.character(participant_id),
                  .start = as.Date(.data[[start_col]])) |>
    dplyr::left_join(hc, by = c(".pid" = "participant_id", ".start" = ".start")) |>
    dplyr::mutate(subsequent_events_horizon =
                    dplyr::coalesce(subsequent_events_horizon, 0L)) |>
    dplyr::select(-.pid, -.start)
}

build_outcomes <- function() {
  vlog("outcomes: loading recurrence/transition/date inputs ...")
  x <- .load_recurrence_inputs(); tl <- x$tl; dd <- x$dd
  vlog("outcomes: ", dplyr::n_distinct(tl$participant_id),
       " participants in transitions; deriving binary targets + EAU/timing flags")
  idx <- tl |>
    dplyr::filter(from_event_num == 1) |>
    dplyr::distinct(participant_id, .keep_all = TRUE) |>
    dplyr::left_join(dd |> dplyr::select(participant_id, n_recurrences),
                     by = "participant_id") |>
    dplyr::mutate(
      follow_up_from_start_years =
        as.numeric(as.Date(last_date) - as.Date(from_date)) / 365.25,
      subsequent_events = pmax(n_recurrences - (from_event_num - 1L), 0L),
      start_date = as.Date(from_date),
      eau_high = as.integer(eau_risk == "high_risk")
    ) |>
    .attach_horizon("start_date")
  # Within-horizon, censoring-aware labels with IPCW weights (ml_04b_timing_censoring.R).
  idx <- attach_labels_ipcw(idx)
  idx <- .attach_last_stone(idx, "from_event_num")          # the index stone's intervention
  out <- idx |>
    dplyr::transmute(participant_id, n_recurrences, subsequent_events,
                     subsequent_events_horizon, follow_up_from_start_years,
                     start_date, died_within_horizon,
                     actual_k1, actual_k2, actual_k3, ipcw_k1, ipcw_k2, ipcw_k3,
                     eau_high,
                     # months since the previous stone, continuous; NA at the index event
                     prior_gap_months = as.numeric(prior_gap_months),
                     dplyr::across(dplyr::all_of(last_stone_cols)))
  vlog("outcomes: ", nrow(out), " participants | positives k1=",
       sum(out$actual_k1, na.rm = TRUE), " k2=", sum(out$actual_k2, na.rm = TRUE),
       " k3=", sum(out$actual_k3, na.rm = TRUE), " | EAU-high=",
       sum(out$eau_high, na.rm = TRUE), level = "ok")
  out
}

build_ag_intervals <- function() {
  vlog("ag-intervals: building counting-process (start,stop] intervals ...")
  x <- .load_recurrence_inputs(); tl <- x$tl; dd <- x$dd; ev <- x$ev
  pid_last <- tl |>
    dplyr::group_by(participant_id) |>
    dplyr::summarise(last_date = max(as.Date(last_date), na.rm = TRUE),
                     .groups = "drop")
  pid_index <- dd |> dplyr::transmute(participant_id, index_date_b = as.Date(index_date))
  # follow-up ends at death (unless cfg$DEATH_HANDLING == "ignore"); for the
  # recurrent-event models death is always a censoring event
  if (!identical(cfg$DEATH_HANDLING %||% "censor", "ignore")) {
    pid_last <- pid_last |>
      dplyr::left_join(read_death_dates(), by = "participant_id") |>
      dplyr::mutate(last_date = dplyr::if_else(!is.na(death_date) & death_date < last_date,
                                               death_date, last_date)) |>
      dplyr::select(-death_date)
  }
  ev |>
    dplyr::arrange(participant_id, event_num) |>
    dplyr::group_by(participant_id) |>
    dplyr::mutate(next_date = dplyr::lead(event_date)) |>
    dplyr::ungroup() |>
    dplyr::left_join(pid_last,  by = "participant_id") |>
    dplyr::left_join(pid_index, by = "participant_id") |>
    dplyr::mutate(
      from_date = event_date,
      stop_date = dplyr::if_else(!is.na(next_date), next_date, last_date),
      tstart    = as.numeric(from_date - index_date_b) / 365.25,
      tstop     = as.numeric(stop_date - index_date_b) / 365.25,
      event     = as.integer(!is.na(next_date)),
      from_event_num = event_num) |>
    dplyr::filter(is.finite(tstart), is.finite(tstop), tstop > tstart) -> agi
  # Safeguard: no interval may run past death (a record dated after death would
  # otherwise extend it). Cut at death as censored; drop intervals starting after.
  if (!identical(cfg$DEATH_HANDLING %||% "censor", "ignore")) {
    agi <- agi |>
      dplyr::left_join(read_death_dates(), by = "participant_id") |>
      dplyr::mutate(.td = as.numeric(death_date - index_date_b) / 365.25,
                    event = dplyr::if_else(!is.na(.td) & tstop > .td, 0L, event),
                    tstop = dplyr::if_else(!is.na(.td) & tstop > .td, .td, tstop)) |>
      dplyr::filter(tstop > tstart)
  }
  agi <- agi |> dplyr::transmute(participant_id, from_event_num, tstart, tstop, event) |>
    .attach_last_stone("from_event_num")     # intervention at the stone that opens the interval
  vlog("ag-intervals: ", nrow(agi), " intervals across ",
       dplyr::n_distinct(agi$participant_id), " participants | events=",
       sum(agi$event), level = "ok")
  agi
}

## ---- per-event grid outcomes ---------------------------------------------
## One row per (participant, starting event from_event = 1..4): >= k further
## events within 5 years of that starting event, with eau_high, prior_gap_months
## and years_since_index re-ascertained at the starting event. A participant
## contributes to from_event only if they reached it.
build_outcomes_grid <- function() {
  vlog("outcomes-grid: building per-(participant, starting-event) targets ...")
  x <- .load_recurrence_inputs(); tl <- x$tl; dd <- x$dd
  ndd <- dd |> dplyr::select(participant_id, index_date, n_recurrences)
  # Labels: within-horizon, censoring-aware, with IPCW weights estimated
  # separately for each starting event (ml_04b_timing_censoring.R).
  out <- purrr::map_dfr(1:4, function(from_event) {
    d <- tl |>
      dplyr::filter(from_event_num == from_event) |>
      dplyr::distinct(participant_id, .keep_all = TRUE) |>
      dplyr::left_join(ndd, by = "participant_id") |>
      dplyr::mutate(
        from_event = from_event,
        start_date = as.Date(from_date),
        follow_up_from_start_years = as.numeric(as.Date(last_date) - start_date) / 365.25,
        years_since_index = as.numeric(start_date - as.Date(index_date)) / 365.25,
        subsequent_events = pmax(n_recurrences - (from_event - 1L), 0L),
        eau_high = as.integer(eau_risk == "high_risk"),
        prior_gap_months = as.numeric(prior_gap_months))
    if (!nrow(d)) return(NULL)
    d <- .attach_horizon(d, "start_date")
    d <- attach_labels_ipcw(d)
    d <- .attach_last_stone(d, "from_event")
    d |> dplyr::transmute(participant_id, from_event, start_date, subsequent_events,
                          subsequent_events_horizon,
                          follow_up_from_start_years, years_since_index, died_within_horizon,
                          actual_k1, actual_k2, actual_k3, ipcw_k1, ipcw_k2, ipcw_k3,
                          eau_high, prior_gap_months, dplyr::across(dplyr::all_of(last_stone_cols)))
  })
  vlog("outcomes-grid: ", nrow(out), " rows; from_event counts = ",
       paste(sprintf("from_event%d:%d", sort(unique(out$from_event)),
                     as.integer(table(out$from_event)[as.character(sort(unique(out$from_event)))])),
             collapse = " "), level = "ok")
  out
}
