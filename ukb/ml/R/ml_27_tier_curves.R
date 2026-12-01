## ml_27_tier_curves.R: UK Biobank risk-group curves with 95% bands, using the same
## ml_24 estimators as 07_ml_external_validation: two groups at each frozen operating
## point and three tiers from the frozen sens/spec cuts (Nelson-Aalen MCF with a
## participant-clustered band; KM cumulative incidence of the k-th further stone).
## Inputs: test-split predictions, AG intervals, models_slim tier_cuts.csv and
## operating_points.csv. Outputs: ukb_* curves (.csv/.pdf) in cfg$OUT_DIR.
## Curves end where fewer than 20 remain at risk, matching the All of Us criterion.

tier_curves <- function(preds, ag_df, tier_cuts, operating_points,
                        cohort = "UKB (MA PRS)", prefix = "ukb", horizon = 5) {
  suppressMessages({ library(survival); library(ggplot2) })
  ag <- ag_df |> dplyr::mutate(participant_id = as.character(participant_id)) |>
    dplyr::filter(is.finite(tstart), is.finite(tstop), tstop > tstart)
  et <- .event_times(ag_df)
  pr <- preds |>
    dplyr::filter(cohort == !!cohort, kind == "binary", is.finite(pred)) |>
    dplyr::mutate(participant_id = as.character(participant_id))
  # one score per participant for the MCF: the earliest starting event scored;
  # every AG interval inherits it
  first_score <- function(g) g |> dplyr::arrange(from_event) |>
    dplyr::distinct(participant_id, .keep_all = TRUE)
  out_dir <- cfg$OUT_DIR
  pfx <- function(f) file.path(out_dir, paste0(prefix, "_", f))
  ht  <- function(z) 2.6 * ceiling(dplyr::n_distinct(z$panel) / 4) + 2
  res <- list()

  ## ---- two groups at each operating point ----
  op_lab <- c(rule_out = "Sensitivity-biased (rule-out)",
              balanced = "Optimised (Youden)",
              rule_in  = "Specificity-biased (rule-in)")
  m2 <- list()
  for (i in seq_len(nrow(operating_points))) {
    ky <- operating_points$key[i]; oc <- operating_points$outcome[i]
    g <- pr[pr$key == ky, , drop = FALSE]
    if (!nrow(g)) next
    sc <- first_score(g)
    for (md in names(op_lab)) {
      thr <- suppressWarnings(as.numeric(operating_points[[md]][i]))
      if (!is.finite(thr)) next
      fl <- data.frame(participant_id = sc$participant_id,
                       grp = ifelse(sc$pred >= thr, "High risk", "Low risk"))
      x <- dplyr::inner_join(ag, fl, by = "participant_id")
      cv <- if (nrow(x)) external_mcf_curves(x, "grp") else NULL
      if (is.null(cv) || dplyr::n_distinct(cv$group) < 2L) next
      m2[[length(m2) + 1L]] <- cbind(cv, mode = unname(op_lab[md]), key = ky, outcome = oc,
                                     panel = paste(oc, ky, sep = "\n"))
    }
  }
  if (length(m2)) {
    m2 <- dplyr::bind_rows(m2)
    utils::write.csv(m2, pfx("mcf_by_operating_point_curves.csv"), row.names = FALSE)
    for (md in names(op_lab)) {
      z <- m2[m2$mode == op_lab[[md]], , drop = FALSE]
      if (!nrow(z)) next
      p <- external_mcf_plot(z, title = paste0("UK Biobank (test split): recurrent-event ",
                                               "burden by two-tier risk group - ", op_lab[[md]]))
      ggplot2::ggsave(pfx(sprintf("mcf_2tier_%s.pdf", md)), p, width = 14, height = ht(z),
                      limitsize = FALSE)
      res[[paste0("mcf_2tier_", md)]] <- p
    }
  }

  ## ---- three tiers from the frozen sens/spec cuts ----
  tc <- tier_cuts[tier_cuts$scheme == "sens_spec" & is.finite(tier_cuts$tier_low) &
                  is.finite(tier_cuts$tier_high) & tier_cuts$tier_low < tier_cuts$tier_high, ,
                  drop = FALSE]
  tier_of <- function(p, lo, hi) ifelse(p < lo, "Low (discharge)",
                                 ifelse(p >= hi, "High (investigate)", "Intermediate"))
  m3 <- list(); k3 <- list()
  for (i in seq_len(nrow(tc))) {
    ky <- tc$key[i]; oc <- tc$outcome[i]
    g <- pr[pr$key == ky, , drop = FALSE]
    if (!nrow(g)) next
    g$tier <- tier_of(g$pred, tc$tier_low[i], tc$tier_high[i])
    pooled <- grepl("eventAny", oc)
    k0 <- as.integer(sub(".*rec_def(\\d+)$", "\\1", oc))

    g1 <- first_score(g)[, c("participant_id", "tier")]
    x  <- dplyr::inner_join(ag, g1, by = "participant_id")
    cv <- if (nrow(x)) external_mcf_curves(x, "tier") else NULL
    if (!is.null(cv) && dplyr::n_distinct(cv$group) > 1L)
      m3[[length(m3) + 1L]] <- cbind(cv, key = ky, outcome = oc, panel = paste(oc, ky, sep = "\n"))

    # KM: the panels the cell was trained for (per-event at its own j, the pooled
    # cell at every starting event), each at the cell's own k
    jj <- if (pooled) 1:4 else as.integer(sub(".*from_event(\\d+)_.*", "\\1", oc))
    for (j in jj) {
      gj <- if (pooled) g[!is.na(g$from_event) & g$from_event == j, , drop = FALSE] else g
      gj <- gj[!duplicated(gj$participant_id), c("participant_id", "tier")]
      if (nrow(gj) < 100L) next
      sv <- merge(as.data.frame(.surv_from(et, j, k0)), gj, by = "participant_id")
      kc <- if (nrow(sv)) external_km_curves(sv, "tier") else NULL
      if (is.null(kc) || dplyr::n_distinct(kc$group) < 2L) next
      k3[[length(k3) + 1L]] <- cbind(kc, key = ky, outcome = oc, from_event = j, k = k0,
        panel = sprintf("%s\nfrom event %d, >=%d recurrence%s", ky, j, k0, ifelse(k0 > 1, "s", "")))
    }
  }
  if (length(m3)) {
    m3 <- dplyr::bind_rows(m3)
    utils::write.csv(m3, pfx("mcf_by_tier_curves.csv"), row.names = FALSE)
    res$mcf_3tier <- external_mcf_plot(m3, title = "UK Biobank (test split): recurrent-event burden by risk tier")
    ggplot2::ggsave(pfx("mcf_by_tier.pdf"), res$mcf_3tier, width = 14, height = ht(m3), limitsize = FALSE)
  }
  if (length(k3)) {
    k3 <- dplyr::bind_rows(k3)
    utils::write.csv(k3, pfx("km_by_tier_curves.csv"), row.names = FALSE)
    res$km_3tier <- external_km_plot(k3, horizon = horizon,
                      title = "UK Biobank (test split): time to recurrence by three-tier risk group")
    ggplot2::ggsave(pfx("km_by_tier.pdf"), res$km_3tier, width = 14, height = ht(k3), limitsize = FALSE)
  }
  vlog("tier curves (", prefix, "): ", if (is.data.frame(m2)) dplyr::n_distinct(m2$panel) else 0,
       " two-tier, ", if (is.data.frame(m3)) dplyr::n_distinct(m3$panel) else 0, " three-tier MCF, ",
       if (is.data.frame(k3)) dplyr::n_distinct(k3$panel) else 0, " KM panel(s)", level = "ok")
  invisible(res)
}
