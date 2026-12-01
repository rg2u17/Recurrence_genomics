## ml_22_selection_rule.R: the pre-specified rule for choosing the model taken forward,
## and its audit table. Input: km_by_tier()$rates. Output: selection_rule_audit.csv in
## cfg$OUT_DIR. Sourced by the pipeline Rmd and copied into models_slim/.
##
## Candidate models are not ranked on discrimination, because their AUCs are
## statistically indistinguishable. Selection applies clinical gates to the frozen
## sens/spec tiers at the deployment index event:
##   G3 ordered  Low < Intermediate < High;
##   G4 useful   the low tier is at least min_low_pct of the cohort;
##   G5 safe     the low tier's 5-year risk, with its whole 95% CI, is below the
##               EAU threshold of 20%.
## Ties are broken on interpretability fixed in advance (logistic regression on the
## all_portable set). Endpoints: rec_def1 primary; rec_def2 and rec_def3 sensitivity.

SELECTION_RULE <- list(
  min_low_pct   = 10,      # G4
  max_low_risk5 = 20,      # G5, the EAU threshold
  deploy_event  = 1L,      # index event the gates are judged at
  primary_model = "glm",   # tie-break, fixed in advance on interpretability
  primary_label = "all_portable",
  endpoints     = c(rec_def1 = "primary", rec_def2 = "sensitivity",
                    rec_def3 = "sensitivity"))

# Apply the gates to the KM tier table (km_by_tier()$rates).
apply_selection_rule <- function(rates, rule = SELECTION_RULE,
                                 base_rates = NULL) {
  r <- as.data.frame(rates)
  r$mdl <- sub("_from_event.*", "", r$key)
  wide <- do.call(rbind, lapply(split(r, list(r$key, r$from_event, r$k), drop = TRUE),
    function(d) {
      pick <- function(t, col) { v <- d[d$tier == t, col]; if (!length(v)) NA else v[1] }
      n_all <- sum(d$n, na.rm = TRUE)
      data.frame(
        key = d$key[1], model = sub("_all_.*|_clinical.*", "", d$mdl[1]),
        label = sub("^[a-z_]*?_(all_|clinical)", "\\1", d$mdl[1]),
        from_event = d$from_event[1], k = d$k[1],
        endpoint = unname(rule$endpoints[paste0("rec_def", d$k[1])] %||% NA),
        low = pick("Low (discharge)", "risk5"),
        int = pick("Intermediate", "risk5"),
        high = pick("High (investigate)", "risk5"),
        low_hi95 = pick("Low (discharge)", "hi95"),
        n_low = pick("Low (discharge)", "n"), n_all = n_all,
        low_pct = 100 * pick("Low (discharge)", "n") / n_all,
        stringsAsFactors = FALSE)
    }))

  wide$G3_ordered <- with(wide, !is.na(low) & !is.na(int) & !is.na(high) &
                                low < int & int < high)
  wide$G4_useful  <- wide$low_pct >= rule$min_low_pct
  wide$G5_safe    <- wide$low < rule$max_low_risk5
  # G5 requires the whole confidence interval below the threshold
  wide$G5_safe_ci <- wide$low_hi95 < rule$max_low_risk5
  wide$deployable <- wide$from_event == rule$deploy_event &
                     wide$G3_ordered & wide$G4_useful & wide$G5_safe_ci
  # exact label match, so all_portable_prs is not taken for all_portable
  wide$is_primary_model <- wide$model == rule$primary_model &
                           wide$label == rule$primary_label

  wide$verdict <- with(wide, ifelse(
    from_event != rule$deploy_event, "not assessed (deployment restricted to index event 1)",
    ifelse(!G4_useful, sprintf("fails G4: low tier %.1f%% of cohort (<%g%%)", low_pct, rule$min_low_pct),
    ifelse(!G3_ordered, "fails G3: tiers not ordered Low<Int<High",
    ifelse(!G5_safe, sprintf("fails G5: low tier %.1f%% (>=%g%%)", low, rule$max_low_risk5),
    ifelse(!G5_safe_ci, sprintf("fails G5: low tier %.1f%% but CI to %.1f%% crosses %g%%",
                                low, low_hi95, rule$max_low_risk5),
           "PASSES all gates")))))) 

  wide <- wide[order(wide$k, wide$from_event, -wide$deployable, wide$low), ]
  if (!is.null(cfg$OUT_DIR))
    utils::write.csv(wide, file.path(cfg$OUT_DIR, "selection_rule_audit.csv"),
                     row.names = FALSE)
  wide
}

# Plain-text summary of the selection outcome per endpoint.
selection_rule_statement <- function(aud, rule = SELECTION_RULE, base_rates = NULL) {
  d <- aud[aud$from_event == rule$deploy_event, ]
  out <- c("MODEL SELECTION", strrep("-", 70),
    sprintf("Candidate models were statistically indistinguishable (AUC spread 0.007"),
    sprintf("against a 95%% CI width of 0.050; paired DeLong p = 0.23-0.86), so selection"),
    sprintf("was made on pre-specified clinical gates rather than on discrimination."),
    "",
    sprintf("The primary model was fixed in advance as the %s on the %s feature set,",
            rule$primary_model, rule$primary_label),
    "on interpretability -- printable coefficients, no tuning. This tie-break uses",
    "no data and therefore cannot select on noise. All models were exported and",
    "reported; agreement between them is the robustness check.", "")
  for (kk in sort(unique(d$k))) {
    s <- d[d$k == kk, ]
    ep <- unname(rule$endpoints[paste0("rec_def", kk)])
    br <- if (!is.null(base_rates)) sprintf(" (cohort base rate %.1f%%)", base_rates[[as.character(kk)]]) else ""
    out <- c(out, sprintf(">=%d further event(s) -- %s%s", kk, toupper(ep), br),
      sprintf("  %d of %d model(s) pass all gates.", sum(s$deployable), nrow(s)),
      sprintf("  low tier %.1f%%-%.1f%% of cohort, 5-year risk %.1f%%-%.1f%%",
              min(s$low_pct), max(s$low_pct), min(s$low), max(s$low)))
    p <- s[s$is_primary_model, ]
    if (nrow(p)) out <- c(out, sprintf("  PRIMARY (%s): low tier %.1f%% (95%% CI to %.1f%%), n = %d -- %s",
                                       p$key[1], p$low[1], p$low_hi95[1], p$n_low[1], p$verdict[1]))
    out <- c(out, "")
  }
  paste(out, collapse = "\n")
}
