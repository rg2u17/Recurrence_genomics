## ml_07_clean.R: sets values outside the 0.001st/99.999th percentile of each
## continuous variable to NA (imputed later), types flags as integer and builds
## n_eau_components. Output: cfg$CACHE_DIR/07_clean.csv.

# Continuous columns trimmed to NA.
clean_continuous_cols <- c(
  "whr","bmi","waist_circumference","hip_circumference",
  "adjca","phosphate","vitamin_d","creatinine","urea","cystatin_c",
  "hdl","ldl","triglycerides","albumin","calcium","hba1c",
  "na_urine","k_urine","creatinine_urine","urate",
  "alt","ast","glucose","bilirubin",
  "fluid_intake","systolic_bp","diastolic_bp","townsend",
  "prior_gap_months")   # continuous time since previous stone event

build_clean <- function() {
  m <- .read_cache("06_merged.csv")

  trim_one <- function(v) {
    if (!is.numeric(v)) return(v)
    qs <- stats::quantile(v, c(0.00001, 0.99999), na.rm = TRUE, names = FALSE)
    v[!is.na(v) & (v < qs[1] | v > qs[2])] <- NA_real_
    v
  }
  present <- intersect(clean_continuous_cols, names(m))
  for (cn in present) m[[cn]] <- trim_one(m[[cn]])

  # finalise types: ensure outcome + binary flags are integer, ids character.
  int_cols <- intersect(c("actual_k1","actual_k2","actual_k3","eau_high",
                          "age_lt_25","sex",
                          "Optimal_cutpoint_ge","Optimal_cutpoint_le",
                          "Top_decile","Bottom_decile","Top_quartile","Bottom_quartile",
                          eau_cond_cols, last_stone_cols), names(m))
  for (cn in int_cols) m[[cn]] <- suppressWarnings(as.integer(m[[cn]]))

  # Number of EAU high-risk criteria met (comorbidity flags plus age at first
  # stone < 25), so that n_eau_components >= 1 reproduces eau_high.
  .comp <- intersect(eau_cond_cols, names(m))
  if (length(.comp)) {
    M <- as.matrix(m[, .comp, drop = FALSE]); M[is.na(M)] <- 0L
    age_crit <- if ("age_lt_25" %in% names(m))
      ifelse(!is.na(m$age_lt_25) & m$age_lt_25 == 1L, 1L, 0L) else 0L
    m$n_eau_components <- as.integer(rowSums(M)) + age_crit
    vlog("clean: n_eau_components built from ", length(.comp),
         " EAU components + age<25 (range ", min(m$n_eau_components), "-",
         max(m$n_eau_components), ")", level = "ok")
  }

  vlog("clean: trimmed ", length(present), " continuous cols; ",
       nrow(m), " participants retained")
  m
}
