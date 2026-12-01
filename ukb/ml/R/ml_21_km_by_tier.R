## ml_21_km_by_tier.R: Kaplan-Meier time to recurrence by three-tier risk group.
## Inputs: held-out predictions, the AG interval frame and frozen sens/spec tier cuts.
## Outputs: km_by_tier*.pdf and km_by_tier_5yr_risk*.csv in cfg$OUT_DIR.
## Sourced by the pipeline Rmd and copied into models_slim/ for 07_ml_external_validation.
##
## The KM event for rec_def<k> is the k-th subsequent event: from index event j it
## occurs at tstart[j + k] on the AG clock; otherwise the participant is censored at
## max(tstop). KM keeps participants with <k events and <5 years of follow-up, whom
## the binary outcome drops.

# Per participant: time of each event, and the censor time.
.event_times <- function(ag_df) {
  ag <- data.table::as.data.table(ag_df)
  ag[, participant_id := as.character(participant_id)]
  data.table::setorder(ag, participant_id, from_event_num)
  # column named `evt_num`, not `j`, so it cannot shadow the argument `j` in data.table
  list(T = ag[, .(participant_id, evt_num = from_event_num, t = tstart)],
       C = ag[, .(cens = max(tstop)), by = participant_id])
}

# Survival frame for "from index event j, time to the k-th subsequent event".
.surv_from <- function(et, j, k) {
  j <- as.integer(j); k <- as.integer(k); jk <- j + k
  Tj  <- et$T[evt_num == j,  .(participant_id, t_index = t)]      # reached event j
  Tjk <- et$T[evt_num == jk, .(participant_id, t_event = t)]      # reached event j+k
  d <- merge(Tj, et$C, by = "participant_id")
  d <- merge(d, Tjk, by = "participant_id", all.x = TRUE)
  d[, `:=`(status = as.integer(!is.na(t_event)),
           time   = data.table::fifelse(!is.na(t_event), t_event - t_index,
                                        cens - t_index))]
  d[is.finite(time) & time > 0, .(participant_id, time, status)]
}

km_by_tier <- function(preds, ag_df, tier_cuts,
                       cohort = "UKB (MA PRS)",
                       from_events = 1:2, ks = 1:3, horizon = 5,
                       keys = NULL, out_suffix = "") {
  suppressMessages({ library(survival); library(ggplot2); library(data.table) })
  tc <- tier_cuts[tier_cuts$scheme == "sens_spec", , drop = FALSE]
  if (!is.null(keys)) tc <- tc[tc$key %in% keys, , drop = FALSE]
  if (!nrow(tc)) { vlog("km_by_tier: no sens_spec cuts", level = "warn"); return(NULL) }
  et <- .event_times(ag_df)

  d <- preds |>
    dplyr::filter(cohort == !!cohort, kind == "binary", is.finite(pred)) |>
    dplyr::mutate(participant_id = as.character(participant_id))

  # One panel per (cell, index event, k). A per-event cell gives one panel; a pooled
  # any-event cell gives a panel for every index event x k, and panels with k other
  # than its training k are labelled "applied".
  jobs <- do.call(rbind, lapply(seq_len(nrow(tc)), function(i) {
    oc <- tc$outcome[i]
    mm <- regmatches(oc, regexec("^from_event(\\d+)_rec_def(\\d+)$", oc))[[1]]
    if (length(mm) == 3L) {
      j <- as.integer(mm[2]); k <- as.integer(mm[3])
      if (!j %in% from_events || !k %in% ks) return(NULL)
      return(data.frame(i = i, j = j, k = k, pooled = FALSE, trained = TRUE))
    }
    ma <- regmatches(oc, regexec("^from_eventAny_rec_def(\\d+)$", oc))[[1]]
    if (length(ma) != 2L) return(NULL)
    k0 <- as.integer(ma[2])
    expand.grid(i = i, j = from_events, k = ks) |>
      transform(pooled = TRUE, trained = k == k0)
  }))
  if (is.null(jobs) || !nrow(jobs)) {
    vlog("km_by_tier: no cell matched the requested events/k", level = "warn")
    return(invisible(NULL))
  }

  curves <- list(); rates <- list()
  for (r in seq_len(nrow(jobs))) {
    i <- jobs$i[r]; j <- jobs$j[r]; k <- jobs$k[r]
    oc <- tc$outcome[i]

    g <- d[d$key == tc$key[i] & d$outcome == oc, , drop = FALSE]
    # a pooled cell holds rows for every index event -- take this panel's slice
    if (jobs$pooled[r]) {
      if (!"from_event" %in% names(g)) next
      g <- g[!is.na(g$from_event) & g$from_event == j, , drop = FALSE]
    }
    if (nrow(g) < 100L) next
    lo <- tc$tier_low[i]; hi <- tc$tier_high[i]
    if (!is.finite(lo) || !is.finite(hi) || lo >= hi) next

    tier <- ifelse(g$pred <  lo, "Low (discharge)",
            ifelse(g$pred >= hi, "High (investigate)", "Intermediate"))
    flag <- data.table(participant_id = g$participant_id, tier = tier)
    flag <- unique(flag, by = "participant_id")

    sv <- merge(.surv_from(et, j, k), flag, by = "participant_id")
    if (!nrow(sv) || data.table::uniqueN(sv$tier) < 2L) next

    fit <- survival::survfit(survival::Surv(time, status) ~ tier, data = sv)
    st  <- if (is.null(fit$strata)) stats::setNames(length(fit$time), "tier=all") else fit$strata
    cv  <- data.frame(time = fit$time, surv = fit$surv,
                      tier = rep(sub("^tier=", "", names(st)), st))
    cv$risk <- 1 - cv$surv                       # cumulative incidence
    curves[[length(curves) + 1L]] <-
      cbind(cv, key = tc$key[i], outcome = oc, from_event = j, k = k,
            pooled = jobs$pooled[r], trained = jobs$trained[r])

    # 5-year recurrence probability per tier, with a CI
    s5 <- summary(fit, times = horizon, extend = TRUE)
    rates[[length(rates) + 1L]] <- data.frame(
      key = tc$key[i], outcome = oc, from_event = j, k = k,
      pooled = jobs$pooled[r], trained = jobs$trained[r],
      tier = sub("^tier=", "", as.character(s5$strata %||% "tier=all")),
      n = s5$n.risk + s5$n.event + s5$n.censor,
      risk5 = 100 * (1 - s5$surv),
      lo95  = 100 * (1 - s5$upper), hi95 = 100 * (1 - s5$lower))
  }
  if (!length(curves)) { vlog("km_by_tier: nothing plottable", level = "warn")
                         return(invisible(NULL)) }

  cd <- data.table::rbindlist(curves); rt <- data.table::rbindlist(rates)
  lev <- c("Low (discharge)", "Intermediate", "High (investigate)")
  cd$tier <- factor(cd$tier, levels = lev); rt$tier <- factor(rt$tier, levels = lev)
  cd$panel <- sprintf("%s\nfrom event %d, >=%d recurrence%s%s",
                      cd$key, cd$from_event, cd$k, ifelse(cd$k > 1, "s", ""),
                      ifelse(cd$pooled & !cd$trained, "  [applied]", ""))
  utils::write.csv(rt, file.path(cfg$OUT_DIR,
                   paste0("km_by_tier_5yr_risk", out_suffix, ".csv")), row.names = FALSE)

  p <- ggplot(cd[cd$time <= 10, ], aes(time, 100 * risk, colour = tier)) +
    geom_step(linewidth = 0.7) +
    geom_vline(xintercept = horizon, linetype = 3, colour = "grey40") +
    facet_wrap(~ panel, ncol = 4, scales = "free_y") +
    scale_colour_manual(values = c("Low (discharge)" = "#1b9e77",
                                   "Intermediate" = "#7570b3",
                                   "High (investigate)" = "#d95f02"), name = NULL) +
    labs(x = "Years from the index event",
         y = sprintf("Probability of recurrence (%%)"),
         title = "Time to recurrence by three-tier risk group",
         subtitle = paste0("Kaplan-Meier cumulative incidence; dotted line = ",
                           horizon, " years. Tiers from the frozen sens/spec cuts ",
                           "(low = rule_out, high = rule_in).\n",
                           "Censored follow-up is retained here, unlike the binary ",
                           "outcome which drops participants with <5y follow-up and <k events.")) +
    theme_bw(base_size = 10) +
    theme(legend.position = "top", plot.title = element_text(face = "bold"),
          strip.text = element_text(size = 6.5))
  ggplot2::ggsave(file.path(cfg$OUT_DIR, paste0("km_by_tier", out_suffix, ".pdf")), p,
                  width = 14, height = 2.6 * ceiling(length(unique(cd$panel)) / 4) + 2,
                  limitsize = FALSE)
  vlog("km_by_tier: ", length(unique(cd$panel)), " panel(s)", level = "ok")
  list(plot = p, rates = rt)
}
