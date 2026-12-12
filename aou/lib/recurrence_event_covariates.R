# =============================================================================
# recurrence_event_covariates.R -- re-ascertain, at EVERY stone event (the index
# stone and each recurrence), (1) the presentation / intervention and (2) EAU
# high-risk status. Sourced from ~/ by 02_recurrence_phenotype (All of Us; the event
# covariates cell, which writes event_covariates_aou.csv) and by the UK Biobank
# recurrence-model analysis. Defines functions only; writes nothing itself.
# -----------------------------------------------------------------------------
# reascertain_presentation(codes, window_days)
#     Coded stone events -> one row per EPISODE (= stone event), with the episode
#     rules of the recurrence phenotype: anchored episodes (a code more than
#     window_days after the episode's FIRST code opens a new one), the episode dated
#     by its first code, and the most definitive intervention in the episode as its
#     presentation (ties: the earliest code). window_days = 182.5 is the 6-month
#     phenotype.
# reascertain_eau_risk(events, flags_at, dob, criteria)
#     EAU high-risk status AS OF each event date: any criterion coded before the
#     event (the cohort's own builder decides "before"), or young onset. No cap on
#     the number of events.
# event_interval_covariates(intervals, presentation, eau)
#     Attach both to counting-process / PWP-GT intervals: each interval gets the
#     values of the event that OPENS it (from_event_num), i.e. what is known when
#     the interval starts.
# Requires data.table.
# =============================================================================
suppressMessages(library(data.table))

# Most definitive intervention wins within an episode.
INTERVENTION_PRIORITY <- c("Open surgery" = 5L, "Open" = 4L, "PCNL" = 3L,
                           "URS" = 2L, "ESWL" = 1L, "SWL" = 1L)
# Analysis groups (colic is the reference level).
PRESENTATION_GROUP <- c("Open surgery" = "PCNL/open", "Open" = "PCNL/open", "PCNL" = "PCNL/open",
                        "URS" = "URS", "ESWL" = "ESWL", "SWL" = "ESWL")

# Anchored episode numbers for one participant's sorted code dates.
.assign_episodes <- function(d, window) {
  ep <- integer(length(d)); if (!length(d)) return(ep)
  anchor <- d[1]; k <- 1L
  for (i in seq_along(d)) {
    if (as.numeric(d[i] - anchor) > window) { k <- k + 1L; anchor <- d[i] }
    ep[i] <- k
  }
  ep
}

reascertain_presentation <- function(codes, window_days = 182.5, id = "participant_id", date = "date",
                                     presentation = "presentation", drop = "Kidney_stone") {
  d <- data.table(participant_id = as.character(codes[[id]]), date = as.Date(codes[[date]]),
                  pres = as.character(codes[[presentation]]))
  d <- d[!is.na(participant_id) & !is.na(date)]
  # stone codes without a symptom are not events (UKB has none: pass drop = NULL)
  if (length(drop)) d <- d[is.na(pres) | !pres %in% drop]
  setorder(d, participant_id, date)
  d[, episode := .assign_episodes(date, window_days), by = participant_id]
  d[, pri := fcoalesce(unname(INTERVENTION_PRIORITY[pres]), 0L)]
  ev <- d[, .(event_date = min(date), event_last_code = max(date),
              presentation_raw = if (max(pri) > 0L) pres[which.max(pri)] else "Colic",
              n_codes = .N,
              # distinct DAYS with an intervention code = treatment sessions
              n_intervention_days = uniqueN(date[pri > 0L])),
          by = .(participant_id, event_num = episode)]
  ev[, presentation := fcoalesce(unname(PRESENTATION_GROUP[presentation_raw]), "Colic")]
  ev[, intervention := as.integer(presentation != "Colic")]
  setorder(ev, participant_id, event_num)
  ev[, `:=`(prev_event_presentation = shift(presentation),
            interventions_before   = cumsum(intervention) - intervention), by = participant_id]
  gaps <- ev[, .(g = as.numeric(diff(event_date))), by = participant_id]$g
  stopifnot(!length(gaps) || min(gaps) > window_days)      # the phenotype's defining rule
  ev[]
}

# flags_at(ref): the cohort's EAU criterion builder. ref has participant_id + as_of_date;
# it returns participant_id (+ as_of_date when batch = "all") and one 0/1 column per
# criterion. Participants it does not return had no criterion coded (all 0).
#   batch = "by_event": called once per event number with ONE date per participant
#                       (UKB build_pmhx_cleaned)
#   batch = "all":      called once with every (participant, date) pair; the result must
#                       carry as_of_date (AoU build_pmhx_cleaned)
# age_rule: "event" (age < young_onset_age at the event date: what the existing
# build_high_risk_df() does in both cohorts) or "first_stone" (age at the INDEX stone,
# the EAU guideline's "early onset"); the default is "event".
reascertain_eau_risk <- function(events, flags_at, dob, criteria, batch = c("by_event", "all"),
                                 young_onset_age = 25, age_rule = c("event", "first_stone"),
                                 max_event = Inf, verbose = TRUE, min_cell = 20L) {
  batch <- match.arg(batch); age_rule <- match.arg(age_rule)
  ev <- as.data.table(events)[, .(participant_id = as.character(participant_id),
                                  event_num = as.integer(event_num), event_date = as.Date(event_date))]
  ev <- ev[event_num <= max_event]
  returned <- character(0)      # a criterion no call ever returns is reported once, below
  .norm <- function(f) {
    f <- as.data.table(f); f[, participant_id := as.character(participant_id)]
    returned <<- union(returned, intersect(criteria, names(f)))
    for (m in setdiff(criteria, names(f))) set(f, j = m, value = 0L)
    for (m in criteria) set(f, j = m, value = as.integer(fcoalesce(as.numeric(f[[m]]), 0) >= 1))
    f
  }
  if (batch == "all") {
    fl <- .norm(flags_at(ev[, .(participant_id, as_of_date = event_date)]))
    fl[, as_of_date := as.Date(as_of_date)]
    out <- merge(ev, fl[, c("participant_id", "as_of_date", criteria), with = FALSE],
                 by.x = c("participant_id", "event_date"), by.y = c("participant_id", "as_of_date"), all.x = TRUE)
  } else {
    out <- rbindlist(lapply(sort(unique(ev$event_num)), function(k) {
      e <- ev[event_num == k]
      if (verbose) cat(sprintf("  EAU as of event %d: %s participants\n", k,
                               if (nrow(e) < min_cell) paste0("<", min_cell) else format(nrow(e), big.mark = ",")))
      fl <- .norm(flags_at(e[, .(participant_id, as_of_date = event_date)]))
      stopifnot(!anyDuplicated(fl$participant_id))
      merge(e, fl[, c("participant_id", criteria), with = FALSE], by = "participant_id", all.x = TRUE)
    }))
  }
  if (length(setdiff(criteria, returned)))
    warning("criteria never returned by flags_at (all 0 -- check the column names): ",
            paste(setdiff(criteria, returned), collapse = ", "), call. = FALSE)
  for (m in criteria) set(out, which(is.na(out[[m]])), m, 0L)
  dd <- as.data.table(dob)[, .(participant_id = as.character(participant_id), dob = as.Date(dob))]
  out <- merge(out, unique(dd, by = "participant_id"), by = "participant_id", all.x = TRUE)
  setorder(out, participant_id, event_num)
  out[, age_at_event := as.numeric(event_date - dob) / 365.25]
  out[, age_at_first_stone := age_at_event[event_num == min(event_num)][1], by = participant_id]
  age_used <- if (age_rule == "event") out$age_at_event else out$age_at_first_stone
  out[, young_onset := as.integer(!is.na(age_used) & age_used < young_onset_age)]
  out[, eau_n_criteria := rowSums(.SD), .SDcols = criteria]
  out[, eau_criteria := apply(.SD, 1, function(r) paste(criteria[r == 1], collapse = ";")), .SDcols = criteria]
  out[, eau_high := as.integer(eau_n_criteria >= 1 | young_onset == 1)]
  out[, eau_risk := fifelse(eau_high == 1L, "high_risk", "low_risk")]
  out[, dob := NULL]
  setcolorder(out, c("participant_id", "event_num", "event_date", "eau_high", "eau_risk", "eau_n_criteria",
                     "eau_criteria", "young_onset", "age_at_event", "age_at_first_stone"))
  if (verbose) {
    s <- out[, .(participants = uniqueN(participant_id), pct_eau_high = round(100 * mean(eau_high), 1)),
             by = .(event = pmin(event_num, 6L))][order(event)]
    # counts under min_cell are not shown (AoU disclosure rule), nor their percentages
    print(s[, .(event = fifelse(event == 6L, "6+", as.character(event)),
                participants = fifelse(participants < min_cell, paste0("<", min_cell), format(participants)),
                pct_eau_high = fifelse(participants < min_cell, NA_real_, pct_eau_high))])
  }
  out[]
}

# Each interval gets the presentation and EAU status of the event that OPENS it
# (from_event_num): prev_presentation, interventions_to_date (that event
# included), eau_high_event. Intervals whose opening event is missing keep NA.
event_interval_covariates <- function(intervals, presentation = NULL, eau = NULL, id = "participant_id",
                                      from = "from_event_num") {
  iv <- as.data.table(intervals)
  iv[, `:=`(.id = as.character(get(id)), .k = as.integer(get(from)))]
  if (!is.null(presentation)) {
    p <- as.data.table(presentation)[, .(.id = as.character(participant_id), .k = as.integer(event_num),
                                         prev_presentation = factor(presentation, levels = c("Colic", "ESWL", "URS", "PCNL/open")),
                                         intervention_at_start = intervention,
                                         interventions_to_date = interventions_before + intervention)]
    iv <- merge(iv, p, by = c(".id", ".k"), all.x = TRUE, sort = FALSE)
  }
  if (!is.null(eau)) {
    e <- as.data.table(eau)[, .(.id = as.character(participant_id), .k = as.integer(event_num),
                                eau_high_event = eau_high, eau_n_criteria_event = eau_n_criteria)]
    iv <- merge(iv, e, by = c(".id", ".k"), all.x = TRUE, sort = FALSE)
  }
  iv[, c(".id", ".k") := NULL]
  iv[]
}
