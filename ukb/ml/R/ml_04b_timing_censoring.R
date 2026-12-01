## ml_04b_timing_censoring.R: predictor timing relative to time zero and
## censoring-aware outcome labels with inverse-probability-of-censoring weights (IPCW).
## Inputs: cfg$RAW_PARTICIPANT, cfg$RAW_DEATH, the event/date hand-offs.
## Output: cfg$CACHE_DIR/04b_visit_dates.csv; label and weight columns for ml_04.
##
## cfg$PREDICTOR_TIMING: "pre_t0" keeps an Instance-0 measurement only if the
##   assessment visit was on or before the stone a prediction starts from (else NA,
##   imputed); "incident_only" drops rows whose time zero precedes the visit; "all"
##   applies no timing rule. The visit date is bracketed from year/month of birth
##   and age at recruitment; an ambiguous visit is treated as after time zero.
## Labels: ">= k further events within H years" is unknown for anyone followed < H
##   years without k events. Labelled rows carry IPCW weights (cases 1/G(T_k-),
##   controls 1/G(H), unlabelled 0; G = reverse Kaplan-Meier of censoring per
##   starting event and k). Metrics, Platt recalibration and decision curves use the
##   weights; learners are fitted unweighted.
## cfg$DEATH_HANDLING: "censor" (follow-up ends at death), "competing" (death before
##   the k-th event is an observed non-event), "ignore" (deaths not used).

.parse_month <- function(x) {
  m <- suppressWarnings(as.integer(x))
  if (all(is.na(m[!is.na(x) & nzchar(as.character(x))]))) m <- match(tolower(substr(x, 1, 3)), tolower(month.abb))
  m
}

## participant_id, visit_lo, visit_hi (Date): the Instance-0 assessment window.
build_visit_dates <- function() {
  p <- data.table::fread(cfg$RAW_PARTICIPANT,
                         select = c("Participant ID", "Year of birth", "Month of birth",
                                    "Age at recruitment"), data.table = FALSE)
  names(p) <- c("participant_id", "yob", "mob", "age_rec")
  p$mob <- .parse_month(p$mob)
  ok  <- is.finite(p$yob) & is.finite(p$mob) & is.finite(p$age_rec)
  b0  <- as.Date(ifelse(ok, sprintf("%d-%02d-01", as.integer(p$yob), p$mob), NA))
  b1  <- seq_end_of_month(b0)
  out <- tibble::tibble(
    participant_id = as.character(p$participant_id),
    visit_lo = .add_years(b0, p$age_rec),
    visit_hi = .add_years(b1, p$age_rec + 1))
  vlog("timing: assessment-visit window for ", sum(ok), " participants (median width ",
       round(stats::median(as.numeric(out$visit_hi - out$visit_lo), na.rm = TRUE)), " days)",
       level = "ok")
  out
}
seq_end_of_month <- function(d) {
  nx <- as.Date(ifelse(is.na(d), NA, format(d, "%Y-%m-28"))) + 4
  as.Date(ifelse(is.na(nx), NA, format(nx, "%Y-%m-01"))) - 1
}
.add_years <- function(d, y) {
  lt <- as.POSIXlt(d); lt$year <- lt$year + as.integer(y); as.Date(lt)
}

## participant_id, death_date (earliest record). Empty frame if no extract.
read_death_dates <- function() {
  if (is.null(cfg$RAW_DEATH) || !file.exists(cfg$RAW_DEATH)) {
    vlog("death: no extract at cfg$RAW_DEATH -- deaths cannot be handled", level = "warn")
    return(tibble::tibble(participant_id = character(0), death_date = as.Date(character(0))))
  }
  d <- data.table::fread(cfg$RAW_DEATH, data.table = FALSE)
  idc <- grep("^Participant ID$|^participant_id$|^eid$", names(d), value = TRUE)[1]
  dtc <- grep("^Date of death", names(d), value = TRUE)[1]
  d |> dplyr::transmute(participant_id = as.character(.data[[idc]]),
                        death_date = as.Date(.data[[dtc]])) |>
    dplyr::filter(!is.na(death_date)) |>
    dplyr::group_by(participant_id) |>
    dplyr::summarise(death_date = min(death_date), .groups = "drop")
}

.timing_env <- new.env(parent = emptyenv())
.visit_cached <- function() {
  if (is.null(.timing_env$v)) {
    f <- file.path(cfg$CACHE_DIR, "04b_visit_dates.csv")
    .timing_env$v <- if (file.exists(f))
      data.table::fread(f, data.table = FALSE) |>
        dplyr::mutate(participant_id = as.character(participant_id),
                      visit_lo = as.Date(visit_lo), visit_hi = as.Date(visit_hi))
    else read_or_build("04b_visit_dates.csv", build_visit_dates) |>
        dplyr::mutate(visit_lo = as.Date(visit_lo), visit_hi = as.Date(visit_hi))
  }
  .timing_env$v
}

## Apply the timing rule to a prepared frame whose rows each have a time zero.
## `t0` is a Date vector aligned with the rows of `df`.
apply_predictor_timing <- function(df, t0, rule = cfg$PREDICTOR_TIMING %||% "pre_t0",
                                   measured = c(serum_feature_cols, anthro_feature_cols)) {
  if (identical(rule, "all") || !nrow(df)) return(df)
  v <- .visit_cached()
  vh <- v$visit_hi[match(as.character(df$participant_id), v$participant_id)]
  before <- !is.na(vh) & !is.na(t0) & vh <= as.Date(t0)
  if (identical(rule, "incident_only")) {
    vlog("timing[incident_only]: keeping ", sum(before), " of ", nrow(df),
         " rows whose assessment visit precedes time zero", level = "ok")
    return(df[before, , drop = FALSE])
  }
  cols <- intersect(measured, names(df))
  for (cn in cols) df[[cn]][!before] <- NA
  vlog("timing[pre_t0]: ", sum(!before), " of ", nrow(df), " rows (",
       round(100 * mean(!before), 1), "%) measured after time zero or undated -> ",
       length(cols), " measured columns set to missing", level = "ok")
  df
}

## ---- censoring ---------------------------------------------------------------
## Years from each start to its k-th subsequent event (NA if fewer than k ever).
.kth_event_times <- function(start_df) {           # k = 1..3
  ev <- data.table::fread(input_file("events"), data.table = FALSE) |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     event_date = as.Date(event_date))
  keys <- start_df |>
    dplyr::transmute(participant_id = as.character(participant_id),
                     .start = as.Date(start_date)) |>
    dplyr::distinct()
  .nth <- function(x, k) if (length(x) >= k) x[k] else NA_real_
  kt <- ev |>
    dplyr::inner_join(keys, by = "participant_id", relationship = "many-to-many") |>
    dplyr::filter(event_date > .start) |>
    dplyr::mutate(.yrs = as.numeric(event_date - .start) / 365.25) |>
    dplyr::arrange(participant_id, .start, .yrs) |>
    dplyr::group_by(participant_id, .start) |>
    dplyr::summarise(t_k1 = .nth(.yrs, 1L), t_k2 = .nth(.yrs, 2L), t_k3 = .nth(.yrs, 3L),
                     .groups = "drop")
  keys |> dplyr::left_join(kt, by = c("participant_id", ".start"))
}

## Label + IPCW weight for ">= k events within H years" on one stratum of rows.
##   tk     years to the k-th subsequent event (NA = never observed)
##   admin  years to the end of administrative follow-up
##   death  years to death (NA/Inf = alive at the end of follow-up)
.label_ipcw <- function(tk, admin, death, H = cfg$FOLLOW_UP_YRS,
                        handling = cfg$DEATH_HANDLING %||% "censor",
                        wmax = cfg$IPCW_MAX %||% 20) {
  n <- length(tk)
  tk    <- ifelse(is.na(tk), Inf, tk)
  death <- ifelse(is.na(death), Inf, death)
  cens  <- if (identical(handling, "censor")) pmin(admin, death) else admin
  dcomp <- if (identical(handling, "competing")) death else rep(Inf, n)
  ev_t  <- pmin(tk, dcomp)                          # first observable "terminal" time
  X     <- pmin(ev_t, cens)
  cflag <- as.integer(cens < ev_t)                  # censored first (ties -> event)
  case  <- tk <= H & tk <= cens & tk <= dcomp
  ctrl  <- !case & ((cens >= H & dcomp >= H) |      # followed to H without k events
                    (dcomp < H & dcomp <= cens))    # competing: died first, before H
  label <- ifelse(case, 1L, ifelse(ctrl, 0L, NA_integer_))
  t_status <- ifelse(case, tk, ifelse(ctrl, pmin(H, dcomp), NA_real_))
  # reverse Kaplan-Meier of censoring, evaluated just before the status time
  ok <- is.finite(X) & X >= 0
  w <- rep(0, n)
  if (sum(ok) >= 10L && any(cflag[ok] == 1L)) {
    km <- survival::survfit(survival::Surv(X[ok], cflag[ok]) ~ 1)
    G  <- stats::stepfun(km$time, c(1, km$surv))
    lab <- !is.na(label)
    g  <- G(pmax(t_status[lab] - 1e-8, 0))
    w[lab] <- 1 / pmax(g, 1 / wmax)
  } else {
    w[!is.na(label)] <- 1                            # no censoring: unit weights
  }
  list(label = label, w = w)
}

## Adds actual_k1..3 (re-derived) and ipcw_k1..3 to a frame with participant_id,
## start_date, last_date; optional `strata` column (e.g. from_event) gets its own G.
attach_labels_ipcw <- function(d, strata = NULL, kmax = 3L) {
  handling <- cfg$DEATH_HANDLING %||% "censor"
  dd <- read_death_dates()
  kt <- .kth_event_times(d)
  d <- d |>
    dplyr::mutate(participant_id = as.character(participant_id),
                  start_date = as.Date(start_date)) |>
    dplyr::left_join(kt, by = c("participant_id", "start_date" = ".start")) |>
    dplyr::left_join(dd, by = "participant_id") |>
    dplyr::mutate(
      .admin = as.numeric(as.Date(last_date) - start_date) / 365.25,
      .death = if (identical(handling, "ignore")) NA_real_
               else as.numeric(death_date - start_date) / 365.25,
      # a death recorded before the start (data error) is ignored
      .death = ifelse(!is.na(.death) & .death < 0, NA_real_, .death))
  grp <- if (is.null(strata)) rep(1L, nrow(d)) else d[[strata]]
  for (k in seq_len(kmax)) {
    lab <- rep(NA_integer_, nrow(d)); w <- rep(0, nrow(d))
    for (g in unique(grp)) {
      i <- which(grp == g)
      r <- .label_ipcw(d[[paste0("t_k", k)]][i], d$.admin[i], d$.death[i], handling = handling)
      lab[i] <- r$label; w[i] <- r$w
    }
    d[[paste0("actual_k", k)]] <- lab
    d[[paste0("ipcw_k", k)]]   <- w
  }
  d$died_within_horizon <- as.integer(!is.na(d$.death) & d$.death <= cfg$FOLLOW_UP_YRS)
  d$follow_up_from_start_years <- if (identical(handling, "censor"))
    pmin(d$.admin, dplyr::coalesce(d$.death, Inf)) else d$.admin
  d |> dplyr::select(-dplyr::starts_with("t_k"), -.admin, -.death, -death_date)
}

## ---- weighted metrics ------------------------------------------------------------
## Weighted AUC (Mann-Whitney with case and control weights; ties count 1/2).
auc_weighted <- function(y, p, w = NULL) {
  if (is.null(w)) w <- rep(1, length(y))
  ok <- !is.na(y) & is.finite(p) & is.finite(w) & w > 0
  y <- y[ok]; p <- p[ok]; w <- w[ok]
  if (length(unique(y)) < 2L) return(NA_real_)
  o <- order(p); p <- p[o]; y <- y[o]; w <- w[o]
  w1 <- ifelse(y == 1L, w, 0); w0 <- ifelse(y == 0L, w, 0)
  # cumulative control weight strictly below each distinct score, plus ties
  u <- unique(p); grp <- match(p, u)
  W0 <- tapply(w0, grp, sum); W1 <- tapply(w1, grp, sum)
  below0 <- c(0, cumsum(W0))[seq_along(W0)]
  sum(W1 * (below0 + 0.5 * W0)) / (sum(w1) * sum(w0))
}

## Participant-clustered bootstrap CI for any f(y, p, w) (rows grouped by id).
boot_ci_cluster <- function(f, y, p, w, id, B = cfg$B_BOOT, seed = cfg$SEED) {
  idx <- split(seq_along(id), as.character(id)); n <- length(idx)
  if (n < 20L) return(c(NA_real_, NA_real_))
  set.seed(seed)
  vals <- vapply(seq_len(B), function(b) {
    r <- unlist(idx[sample.int(n, n, replace = TRUE)], use.names = FALSE)
    f(y[r], p[r], w[r])
  }, numeric(1))
  vals <- vals[is.finite(vals)]
  if (length(vals) < 20L) return(c(NA_real_, NA_real_))
  unname(stats::quantile(vals, c(0.025, 0.975)))
}

## participant_id -> index (first stone) date, for interval time zeros.
.index_dates_cached <- function() {
  if (is.null(.timing_env$idx))
    .timing_env$idx <- data.table::fread(input_file("dates"), data.table = FALSE,
                                         select = c("participant_id", "index_date")) |>
      dplyr::mutate(participant_id = as.character(participant_id),
                    index_date = as.Date(index_date))
  .timing_env$idx
}
