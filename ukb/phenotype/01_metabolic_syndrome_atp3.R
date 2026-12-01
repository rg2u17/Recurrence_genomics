# Metabolic syndrome by the NCEP ATP III criteria (AHA/NHLBI revision, Grundy et al., Circulation 2005):
# >= 3 of 5 components, ascertained as of a reference date. Inputs: biochem_participant.csv,
# diet_data_updated__participant.csv and gp_data_gp_clinical.csv in the working directory. Defines
# atp3_components() and the cached loaders; sourced by 03_pmhx_ascertainment.R.
#
#   1. Central obesity   waist circumference > 102 cm (men) / > 88 cm (women)
#                        fallback: BMI >= 30
#   2. Triglycerides     >= 1.7 mmol/L (150 mg/dL), or lipid-lowering treatment
#   3. HDL cholesterol   < 1.03 mmol/L (men) / < 1.29 mmol/L (women), or treatment
#   4. Blood pressure    >= 130/85 or antihypertensive treatment  -> coded `htn`
#   5. Fasting glucose   >= 5.6 mmol/L or treatment                -> coded `dm`
#
# Departures forced by the UK Biobank data:
#   * Components 4 and 5 are code-based: participants were not fasted, and the `dm` and `htn`
#     flags include diagnosis and treatment, ascertained as of the same reference date.
#   * The instance-0 measurement date is approximated as date of birth + age at recruitment
#     (field 53 is not in the extracts). Instances 1-3 are used only when no instance-0 value
#     exists. `mets_measure_precedes_ref` records whether the measurement predates the reference.
#   * Central obesity takes the first usable of four sources, never OR'd together:
#       1. "measured"  assessment-centre waist (the ATP III criterion);
#       2. "measured"  assessment-centre BMI >= 30 when waist is missing;
#       3. "gp_bmi"    most recent plausible primary-care BMI recorded strictly before the reference;
#       4. "coded"     an obesity diagnosis code dated before the reference.
#     Sources 1 and 2 are blanked by enforce_timing when the assessment visit postdates the
#     reference. `mets_obesity_source` records the source used.
#   * A coded dyslipidaemia diagnosis substitutes for the lipid criteria only when both
#     triglycerides and HDL are unavailable, and then contributes a single component.

suppressMessages({ library(dplyr); library(data.table) })

# Version tag checked by 03_pmhx_ascertainment.R, so that a long-lived session holding an
# older definition of these functions stops instead of producing stale results.
.MET_ATP3_VERSION <- "atp3-gpbmi"

# --- per-participant measurements, instance-aware -----------------------------
# Instance 0 is used preferentially; lipids were not assayed at instances 2 or 3.
load_mets_measures <- function(biochem_path, diet_path) {
  b <- data.table::fread(biochem_path, showProgress = FALSE)
  names(b)[1] <- "participant_id"
  d <- data.table::fread(diet_path, showProgress = FALSE)
  names(d)[1] <- "participant_id"

  pick <- function(df, pat, inst = 0) {
    cn <- grep(sprintf("%s \\| Instance %d$", pat, inst), names(df), value = TRUE)
    if (!length(cn)) return(rep(NA_real_, nrow(df)))
    suppressWarnings(as.numeric(df[[cn[1]]]))
  }
  # first non-missing across instances, 0 first
  pick_any <- function(df, pat) {
    out <- rep(NA_real_, nrow(df))
    for (i in 0:3) { v <- pick(df, pat, i); out <- ifelse(is.na(out), v, out) }
    out
  }
  sex_raw <- if ("Sex" %in% names(b)) b[["Sex"]] else NA
  m <- data.frame(
    participant_id = as.character(b$participant_id),
    sex_male = as.integer(grepl("^m", as.character(sex_raw), ignore.case = TRUE)),
    waist_0  = pick(b, "Waist circumference"),
    waist_any= pick_any(b, "Waist circumference"),
    bmi_0    = pick(b, "Body mass index \\(BMI\\)"),
    bmi_any  = pick_any(b, "Body mass index \\(BMI\\)"),
    hdl_0    = pick(b, "HDL cholesterol"),
    hdl_any  = pick_any(b, "HDL cholesterol"),
    tg_0     = pick(b, "Triglycerides"),
    tg_any   = pick_any(b, "Triglycerides"),
    stringsAsFactors = FALSE)

  # Approximate instance-0 assessment date: dob (mid-month) + age at recruitment.
  dd <- data.frame(
    participant_id = as.character(d$participant_id),
    yob = suppressWarnings(as.numeric(d[["Year of birth"]])),
    mob = suppressWarnings(as.numeric(d[["Month of birth"]])),
    age0 = suppressWarnings(as.numeric(d[["Age at recruitment"]])),
    stringsAsFactors = FALSE)
  dd$dob <- as.Date(sprintf("%04d-%02d-15", dd$yob, ifelse(is.na(dd$mob), 7, dd$mob)))
  dd$assess_date_0 <- dd$dob + round(dd$age0 * 365.25)
  m <- dplyr::left_join(m, dd[, c("participant_id", "assess_date_0")],
                        by = "participant_id")
  message(sprintf("mets measures: %d participants | waist(inst0) %.1f%% | HDL %.1f%% | TG %.1f%% | date %.1f%%",
                  nrow(m), 100*mean(!is.na(m$waist_0)), 100*mean(!is.na(m$hdl_0)),
                  100*mean(!is.na(m$tg_0)), 100*mean(!is.na(m$assess_date_0))))
  m
}

# --- primary-care BMI values --------------------------------------------------
# The GP clinical extract stores a Read code plus up to three values; BMI-bearing codes carry
# the number in "Value recorded 1", dated by the code entry. Code selection is wider than the
# obesity diagnosis list: any code carrying a BMI number is used on its value (e.g. banded code
# "22K4."). Values outside 12-75 kg/m2 are treated as data-entry errors and dropped.
# UKB sentinel dates (1901-01-01, 1902-02-02, 1903-03-03, 2037-07-07) mark missing,
# pre-birth or future dates and are removed.
.GP_BMI_CODE_RX     <- "^(22K|Xa7wG|XaJJH|XaJJI|XaJJJ|X76CO|XaCDR)"
.GP_BMI_BAD_DATES   <- as.Date(c("1901-01-01", "1902-02-02", "1903-03-03",
                                 "2037-07-07"))

load_gp_bmi <- function(gp_path = .MET_GP_PATH, bmi_min = 12, bmi_max = 75) {
  if (!file.exists(gp_path)) {
    message("gp bmi: ", gp_path, " not found -- GP BMI source disabled")
    return(NULL)
  }
  # Pre-filter with awk rather than reading the whole extract into memory.
  # The code sits in column 3 (Read v2) or 4 (CTV3); take whichever is present.
  awk <- sprintf(
    "awk -F',' 'BEGIN{OFS=\",\"; print \"participant_id\",\"bmi_date\",\"bmi_value\"} NR>1{c=($3!=\"\")?$3:$4; if(c ~ /%s/){v=$5+0; if(v>=%g && v<=%g) print $1,$2,v}}' %s",
    .GP_BMI_CODE_RX, bmi_min, bmi_max, shQuote(gp_path))
  g <- data.table::fread(cmd = awk, showProgress = FALSE,
                         colClasses = c(participant_id = "character"))
  if (!nrow(g)) { message("gp bmi: no rows matched"); return(NULL) }
  g[, bmi_date := as.Date(bmi_date)]
  g <- g[!is.na(bmi_date) & !(bmi_date %in% .GP_BMI_BAD_DATES)]
  data.table::setkey(g, participant_id, bmi_date)
  message(sprintf("gp bmi: %d valued records | %d participants | %.1f%% >= 30",
                  nrow(g), data.table::uniqueN(g$participant_id),
                  100 * mean(g$bmi_value >= 30)))
  g[]
}

# --- ATP III components as of a reference date --------------------------------
# `coded` supplies the code-derived flags already ascertained as-of that date:
# participant_id, dm, htn, dyslipidaemia.
atp3_components <- function(measures, ref_dates_df, coded,
                            ref_col = "date_of_first_code",
                            enforce_timing = TRUE,
                            gp_bmi = gp_bmi_cached()) {
  # enforce_timing = TRUE: a measurement taken after the reference event cannot inform risk
  # at that event, so the three measured components (central obesity, triglycerides, HDL) are
  # blanked where the assessment-centre visit postdates it. The coded components (`htn`, `dm`)
  # are already ascertained as of the reference date and are kept. A participant without
  # admissible measurements can still reach four components through GP BMI or coded obesity,
  # coded dyslipidaemia, `htn` and `dm`. Set enforce_timing = FALSE to use all measurements.
  ref <- data.frame(participant_id = as.character(ref_dates_df$participant_id),
                    .ref = as.Date(ref_dates_df[[ref_col]]), stringsAsFactors = FALSE)
  x <- ref |>
    dplyr::left_join(measures, by = "participant_id") |>
    dplyr::left_join(
      dplyr::mutate(coded, participant_id = as.character(participant_id)),
      by = "participant_id")

  # Does the (approximate) measurement predate the reference event?
  x$mets_measure_precedes_ref <- as.integer(!is.na(x$assess_date_0) &
                                            !is.na(x$.ref) & x$assess_date_0 < x$.ref)

  wa <- ifelse(is.na(x$waist_0), x$waist_any, x$waist_0)
  bm <- ifelse(is.na(x$bmi_0),   x$bmi_any,   x$bmi_0)
  hd <- ifelse(is.na(x$hdl_0),   x$hdl_any,   x$hdl_0)
  tg <- ifelse(is.na(x$tg_0),    x$tg_any,    x$tg_0)
  male <- !is.na(x$sex_male) & x$sex_male == 1L

  # 1. central obesity: waist first, BMI >= 30 as fallback
  x$mets_obesity <- dplyr::case_when(
    !is.na(wa) &  male ~ as.integer(wa > 102),
    !is.na(wa) & !male ~ as.integer(wa > 88),
    !is.na(bm)         ~ as.integer(bm >= 30),
    TRUE               ~ NA_integer_)
  # 2/3. lipid criteria, counted separately when measured
  x$mets_tg  <- ifelse(is.na(tg), NA_integer_, as.integer(tg >= 1.7))
  x$mets_hdl <- dplyr::case_when(
    is.na(hd)          ~ NA_integer_,
    male               ~ as.integer(hd < 1.03),
    TRUE               ~ as.integer(hd < 1.29))
  # --- primary-care BMI, as of the reference date ---------------------------
  # Most recent plausible GP BMI recorded strictly before the reference event, via a rolling
  # join on (participant_id, date) at .ref - 1 day, matching the `assess_date_0 < .ref` rule.
  # Admissible by construction, so it is not blanked by the timing enforcement below.
  gp_ob   <- rep(NA_integer_, nrow(x))
  gp_days <- rep(NA_real_,    nrow(x))
  if (!is.null(gp_bmi) && nrow(gp_bmi)) {
    .g <- data.table::as.data.table(gp_bmi)
    # A bare X[Y, roll = TRUE] returns the QUERY date in the join column and does
    # not materialise X's matched date, so carry a non-key duplicate of it
    # rather than relying on `x.` prefix semantics.
    .g[, gp_date := bmi_date]
    data.table::setkey(.g, participant_id, bmi_date)
    .q <- data.table::data.table(
      participant_id = as.character(x$participant_id),
      bmi_date       = as.Date(x$.ref) - 1L,
      .row           = seq_len(nrow(x)))
    data.table::setkey(.q, participant_id, bmi_date)
    # roll = TRUE carries the last observation forward to the query date
    .j <- .g[.q, roll = TRUE]
    .ok <- !is.na(.j$bmi_value)
    if (any(.ok)) {
      gp_ob[.j$.row[.ok]]   <- as.integer(.j$bmi_value[.ok] >= 30)
      # .j$bmi_date is the query date (.ref - 1), .j$gp_date the BMI's own date
      gp_days[.j$.row[.ok]] <- as.numeric(.j$bmi_date[.ok] - .j$gp_date[.ok]) + 1
    }
  }

  # --- coded obesity fallback ----------------------------------------------
  # `obesity` comes from Read codes dated before the reference event, as dm / htn /
  # dyslipidaemia do. Used only where mets_obesity is NA, never OR'd with a measured value.
  ob_coded <- if ("obesity" %in% names(x))
    ifelse(is.na(x$obesity), 0L, as.integer(x$obesity)) else rep(0L, nrow(x))

  # --- enforce measurement timing ------------------------------------------
  # Blanked before the lipid fallback is evaluated, so a participant whose measured lipids
  # are discarded can still take the single substituted component from coded dyslipidaemia.
  if (isTRUE(enforce_timing)) {
    .post <- !(!is.na(x$mets_measure_precedes_ref) & x$mets_measure_precedes_ref == 1L)
    x$mets_obesity[.post] <- NA_integer_
    x$mets_tg[.post]      <- NA_integer_
    x$mets_hdl[.post]     <- NA_integer_
  }
  x$mets_timing_enforced <- as.integer(isTRUE(enforce_timing))

  # Strict priority, first usable source only: UKB measurement -> GP BMI -> coded diagnosis.
  x$mets_obesity_source <- ifelse(!is.na(x$mets_obesity), "measured",
                           ifelse(!is.na(gp_ob),          "gp_bmi",
                           ifelse(ob_coded == 1L,         "coded", "none")))
  x$mets_obesity <- ifelse(!is.na(x$mets_obesity), x$mets_obesity,
                    ifelse(!is.na(gp_ob),          gp_ob, ob_coded))
  # days between the GP BMI used and the reference event (NA if none was used),
  # so the recency of the substituted measurement can be reported
  x$mets_obesity_gp_gap_days <- ifelse(x$mets_obesity_source == "gp_bmi",
                                       gp_days, NA_real_)

  dys <- ifelse(is.na(x$dyslipidaemia), 0L, as.integer(x$dyslipidaemia))
  both_missing <- is.na(x$mets_tg) & is.na(x$mets_hdl)
  # single substituted component when neither lipid was measured
  x$mets_lipid_coded <- as.integer(both_missing & dys == 1L)
  lipid_total <- ifelse(both_missing, x$mets_lipid_coded,
                        rowSums(cbind(x$mets_tg, x$mets_hdl), na.rm = TRUE))
  # 4/5. code-based, already as-of the reference date
  x$mets_bp      <- ifelse(is.na(x$htn), 0L, as.integer(x$htn))
  x$mets_glucose <- ifelse(is.na(x$dm),  0L, as.integer(x$dm))

  n_comp <- rowSums(cbind(ifelse(is.na(x$mets_obesity), 0L, x$mets_obesity),
                          lipid_total, x$mets_bp, x$mets_glucose), na.rm = TRUE)
  x$mets_n_components  <- as.integer(n_comp)
  x$metabolic_syndrome <- as.integer(n_comp >= 3)
  x$mets_lipid_source  <- ifelse(both_missing,
                                 ifelse(dys == 1L, "coded", "none"), "measured")
  x[, c("participant_id", "mets_obesity", "mets_tg", "mets_hdl", "mets_lipid_source",
        "mets_bp", "mets_glucose", "mets_n_components", "metabolic_syndrome",
        "mets_measure_precedes_ref", "mets_timing_enforced", "mets_obesity_source",
        "mets_obesity_gp_gap_days")]
}

# --- default inputs + memoised loaders --------------------------------------
# The measurement table is the same for every reference date, so it is loaded at most once
# per session; the GP BMI pre-filter likewise. gp_bmi_cached() returns NULL when the GP
# extract is absent, which disables that source.
.MET_BIOCHEM_PATH <- "biochem_participant.csv"
.MET_DIET_PATH    <- "diet_data_updated__participant.csv"
.MET_GP_PATH      <- "gp_data_gp_clinical.csv"
gp_bmi_cached <- local({
  cache <- NULL; done <- FALSE
  function(gp = .MET_GP_PATH, refresh = FALSE) {
    if (!done || isTRUE(refresh)) { cache <<- load_gp_bmi(gp); done <<- TRUE }
    cache
  }
})

mets_measures_cached <- local({
  cache <- NULL
  function(biochem = .MET_BIOCHEM_PATH, diet = .MET_DIET_PATH, refresh = FALSE) {
    if (is.null(cache) || isTRUE(refresh)) cache <<- load_mets_measures(biochem, diet)
    cache
  }
})
