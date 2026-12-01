## ml_01_diet.R: dietary-frequency variables, blood pressure, Townsend, date of
## birth and total daily fluid intake (ml) from the UKB diet and fluid extracts.
## Columns are matched by regex (UKB headers carry " | Instance n" suffixes).
## Output: cfg$CACHE_DIR/01_diet.csv (key = participant_id).

# Tolerant UKB intake parser: negative "don't know / prefer not" codes -> NA,
# common text tokens -> numbers, else numeric.
.to_num_intake <- function(x) {
  if (is.numeric(x)) { x[x < 0] <- NA; return(x) }
  x <- as.character(x)
  x <- dplyr::case_when(
    grepl("less than one|half", x, ignore.case = TRUE) ~ "0.5",
    grepl("once|^one$",          x, ignore.case = TRUE) ~ "1",
    grepl("6\\+|six or more",    x, ignore.case = TRUE) ~ "6",
    grepl("do not know|prefer not|^-", x, ignore.case = TRUE) ~ NA_character_,
    TRUE ~ x)
  v <- suppressWarnings(as.numeric(x)); v[v < 0] <- NA; v
}

# Standard beverage volumes (ml per reported unit/glass) for fluid_intake.
.bev_ml <- list(
  water = 250, drinking_water = 250, fizzy = 250, squash = 250,
  orange_juice = 250, grapefruit_juice = 250, fruitveg_juice = 250,
  fruit_smoothie = 250, dairy_smoothie = 250,
  instant_coffee = 190, filtered_coffee = 190, cappuccino = 190,
  latte = 190, espresso = 30, other_coffee = 190,
  standard_tea = 190, rooibos_tea = 190, herbal_tea = 190,
  green_tea = 190, other_tea = 190,
  beer_cider = 568, spirits = 23, fortified_wine = 50,
  red_wine = 175, rose_wine = 175, white_wine = 175)

build_diet <- function() {
  vlog("diet: reading diet/fluid extracts (descriptive cache only — excluded from modelling) ...")
  diet  <- std_pid(read_ukb(cfg$RAW_DIET))
  fluid <- tryCatch(std_pid(read_ukb(cfg$RAW_FLUID)),  error = function(e) NULL)
  fluX  <- tryCatch(std_pid(read_ukb(cfg$RAW_FLUIDX)), error = function(e) NULL)

  ## ---- dietary frequency variables (pattern -> snake_case) ----
  freq_map <- c(
    cooked_vegetable_intake   = "^Cooked vegetable intake",
    salad_raw_vegetable_intake= "^Salad / raw vegetable intake",
    fresh_fruit_intake        = "^Fresh fruit intake",
    dried_fruit_intake        = "^Dried fruit intake",
    oily_fish_intake          = "^Oily fish intake",
    non_oily_fish_intake      = "^Non-oily fish intake",
    processed_meat_intake     = "^Processed meat intake",
    poultry_intake            = "^Poultry intake",
    beef_intake               = "^Beef intake",
    lamb_mutton_intake        = "^Lamb/mutton intake",
    pork_intake               = "^Pork intake",
    cheese_intake             = "^Cheese intake",
    milk_type_used            = "^Milk type used",
    spread_type               = "^Spread type",
    bread_intake              = "^Bread intake",
    bread_type                = "^Bread type",
    cereal_intake             = "^Cereal intake",
    cereal_type               = "^Cereal type",
    salt_added_to_food        = "^Salt added to food",
    tea_intake                = "^Tea intake",
    coffee_intake             = "^Coffee intake",
    variation_in_diet         = "^Variation in diet")
  out <- tibble::tibble(participant_id = diet$participant_id)
  for (nm in names(freq_map)) {
    cn <- pick_col(diet, freq_map[[nm]])
    out[[nm]] <- if (is.na(cn)) { vlog("diet: missing ", nm, level = "warn"); NA_real_ }
                 else .to_num_intake(diet[[cn]])
  }

  ## ---- blood pressure: coalesce automated then manual ----
  dia_auto <- coalesce_instances(diet, "Diastolic.*automated")
  dia_man  <- coalesce_instances(diet, "Diastolic.*manual")
  sys_auto <- coalesce_instances(diet, "Systolic.*automated")
  sys_man  <- coalesce_instances(diet, "Systolic.*manual")
  out$diastolic_bp <- ifelse(is.na(dia_auto), dia_man, dia_auto)
  out$systolic_bp  <- ifelse(is.na(sys_auto), sys_man, sys_auto)

  ## ---- townsend + DOB ----
  tcol <- pick_col(diet, "^Townsend deprivation index")
  out$townsend <- if (is.na(tcol)) NA_real_ else suppressWarnings(as.numeric(diet[[tcol]]))
  yob <- pick_col(diet, "^Year of birth"); mob <- pick_col(diet, "^Month of birth")
  if (!is.na(yob) && !is.na(mob)) {
    out$dob <- as.Date(sprintf("%s-%02d-15",
                               as.integer(diet[[yob]]),
                               as.integer(diet[[mob]])))
  } else out$dob <- as.Date(NA)

  ## ---- meat_eater (derived: ate meat recently / any meat intake) ----
  alm <- pick_col(diet, "^Age when last ate meat")
  meat_cols <- intersect(c("processed_meat_intake","poultry_intake","beef_intake",
                           "lamb_mutton_intake","pork_intake","oily_fish_intake",
                           "non_oily_fish_intake"), names(out))
  any_meat <- rowSums(as.matrix(out[meat_cols]), na.rm = TRUE) > 0
  out$meat_eater <- as.integer(any_meat |
                                 (!is.na(alm) & is.na(suppressWarnings(as.numeric(diet[[alm]])))))

  ## ---- fluid_intake (ml/day) from the detailed fluid extracts ----
  fl <- if (!is.null(fluid)) fluid else diet
  add_vol <- function(acc, src, pattern, ml) {
    cn <- pick_col(src, pattern); if (is.na(cn)) return(acc)
    v  <- .to_num_intake(src[[cn]]) * ml
    ifelse(is.na(acc), 0, acc) + ifelse(is.na(v), 0, v)
  }
  vol <- rep(NA_real_, nrow(out)); names(vol) <- NULL
  # base accumulator aligned to `out` participants via fluid table (same UKB cohort)
  fvol <- tibble::tibble(participant_id = fl$participant_id, v = 0)
  patmap <- list(
    "^Water intake"                = .bev_ml$water,
    "^Drinking water intake"       = .bev_ml$drinking_water,
    "^Fizzy drink intake"          = .bev_ml$fizzy,
    "^Squash intake"               = .bev_ml$squash,
    "^Orange juice intake"         = .bev_ml$orange_juice,
    "^Grapefruit juice intake"     = .bev_ml$grapefruit_juice,
    "^Pure fruit/vegetable juice"  = .bev_ml$fruitveg_juice,
    "^Fruit smoothie intake"       = .bev_ml$fruit_smoothie,
    "^Dairy smoothie intake"       = .bev_ml$dairy_smoothie,
    "^Instant coffee intake"       = .bev_ml$instant_coffee,
    "^Filtered coffee intake"      = .bev_ml$filtered_coffee,
    "^Cappuccino intake"           = .bev_ml$cappuccino,
    "^Latte intake"                = .bev_ml$latte,
    "^Espresso intake"             = .bev_ml$espresso,
    "^Other coffee type"           = .bev_ml$other_coffee,
    "^Herbal tea intake"           = .bev_ml$herbal_tea,
    "^Green tea intake"            = .bev_ml$green_tea)
  acc <- rep(NA_real_, nrow(fvol))
  for (p in names(patmap)) acc <- add_vol(acc, fl, p, patmap[[p]])
  # alcohol details from the extra-fluid extract (if present)
  if (!is.null(fluX)) {
    fxmap <- list("^Standard tea intake" = .bev_ml$standard_tea,
                  "^Rooibos tea intake"  = .bev_ml$rooibos_tea,
                  "^Other tea intake"    = .bev_ml$other_tea,
                  "^Beer/cider intake"   = .bev_ml$beer_cider,
                  "^Spirits intake"      = .bev_ml$spirits,
                  "^Fortified wine intake"= .bev_ml$fortified_wine,
                  "^Red wine intake"     = .bev_ml$red_wine,
                  "^Rose wine intake"    = .bev_ml$rose_wine,
                  "^White wine intake"   = .bev_ml$white_wine)
    accx <- rep(NA_real_, nrow(fluX))
    for (p in names(fxmap)) accx <- add_vol(accx, fluX, p, fxmap[[p]])
    fx <- tibble::tibble(participant_id = fluX$participant_id, vx = accx)
  } else fx <- NULL
  fvol$v <- acc
  out <- out |>
    dplyr::left_join(fvol, by = "participant_id")
  if (!is.null(fx)) out <- out |> dplyr::left_join(fx, by = "participant_id")
  out$fluid_intake <- rowSums(cbind(out$v, if (!is.null(fx)) out$vx else NULL),
                              na.rm = TRUE)
  out$fluid_intake[out$fluid_intake == 0] <- NA_real_
  out$v <- NULL; if (!is.null(fx)) out$vx <- NULL

  out |> dplyr::distinct(participant_id, .keep_all = TRUE)
}

# Column groups exported for the feature-group manifest (ml_08).
diet_feature_cols <- c(
  "fluid_intake",
  "cooked_vegetable_intake","salad_raw_vegetable_intake","fresh_fruit_intake",
  "dried_fruit_intake","oily_fish_intake","non_oily_fish_intake",
  "processed_meat_intake","poultry_intake","beef_intake","lamb_mutton_intake",
  "pork_intake","cheese_intake","milk_type_used","spread_type","bread_intake",
  "bread_type","cereal_intake","cereal_type","salt_added_to_food","tea_intake",
  "coffee_intake","variation_in_diet")
demographics_anthro_from_diet <- c("diastolic_bp","systolic_bp","townsend")
