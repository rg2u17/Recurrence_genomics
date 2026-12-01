## ml_02_biochemistry.R: serum biochemistry and anthropometrics from the UKB
## biochemistry and additional-bloods extracts; derives adjusted calcium (`adjca`),
## waist-to-hip ratio (`whr`) and sex. Columns are matched by regex.
## Output: cfg$CACHE_DIR/02_serum.csv (key = participant_id).

build_biochem <- function() {
  vlog("biochem: reading serum biochemistry + additional bloods extracts ...")
  bio <- std_pid(read_ukb(cfg$RAW_BIOCHEM))
  bld <- tryCatch(std_pid(read_ukb(cfg$RAW_BLOODS)), error = function(e) NULL)

  # analyte -> regex on the UKB display name (instance-agnostic).
  ser_map <- c(
    calcium         = "^Calcium",
    albumin         = "^Albumin",
    vitamin_d       = "^Vitamin D",
    phosphate       = "^Phosphate",
    creatinine      = "^Creatinine \\|",        # serum creatinine (not urine)
    hdl             = "^HDL cholesterol",
    triglycerides   = "^Triglycerides",
    ldl             = "^LDL direct",
    hba1c           = "Glycated haemoglobin",
    cystatin_c      = "^Cystatin C",
    urea            = "^Urea",
    na_urine        = "^Sodium in urine",
    creatinine_urine= "^Creatinine \\(enzymatic\\) in urine",
    k_urine         = "^Potassium in urine",
    urate           = "^Urate",
    alp             = "^Alkaline phosphatase",
    waist_circumference = "^Waist circumference",
    hip_circumference   = "^Hip circumference",
    bmi             = "^Body mass index")
  # Only Instance 0 (the recruitment visit) has a recoverable date, which the
  # time-zero rule needs (ml_04b); later instances are used only under PREDICTOR_TIMING = "all".
  .inst <- if (identical(cfg$PREDICTOR_TIMING %||% "pre_t0", "all")) NULL else 0L
  out <- tibble::tibble(participant_id = bio$participant_id)
  for (nm in names(ser_map)) {
    v <- coalesce_instances(bio, ser_map[[nm]], instances = .inst)
    if (all(is.na(v))) vlog("biochem: missing ", nm, level = "warn")
    out[[nm]] <- v
  }

  # additional bloods (separate extract)
  if (!is.null(bld)) {
    extra_map <- c(alt = "Alanine aminotransferase",
                   glucose = "^Glucose",
                   ast = "Aspartate aminotransferase",
                   bilirubin = "Direct bilirubin")
    add <- tibble::tibble(participant_id = bld$participant_id)
    for (nm in names(extra_map)) add[[nm]] <- coalesce_instances(bld, extra_map[[nm]], instances = .inst)
    out <- out |> dplyr::left_join(add, by = "participant_id")
  } else {
    out$alt <- NA_real_; out$glucose <- NA_real_; out$ast <- NA_real_; out$bilirubin <- NA_real_
    vlog("biochem: additional_bloods extract absent (alt/glucose/ast/bilirubin = NA)", level = "warn")
  }

  # sex
  scol <- pick_col(bio, "^Sex$|^Sex \\|")
  out$sex <- if (is.na(scol)) NA_integer_ else {
    sx <- as.character(bio[[scol]])
    as.integer(grepl("^male$|^1$|^m$", sx, ignore.case = TRUE))   # 1 = Male
  }

  # derived
  out$adjca <- out$calcium + 0.02 * (40 - out$albumin)
  out$whr   <- out$waist_circumference / out$hip_circumference

  out |> dplyr::distinct(participant_id, .keep_all = TRUE)
}

serum_feature_cols <- c(
  "calcium","albumin","vitamin_d","phosphate","adjca","urate",
  "creatinine","cystatin_c","urea","hdl","ldl","triglycerides","alp",
  "hba1c","alt","ast","glucose","bilirubin",
  "na_urine","k_urine","creatinine_urine")
anthro_feature_cols <- c("waist_circumference","hip_circumference","bmi","whr")
