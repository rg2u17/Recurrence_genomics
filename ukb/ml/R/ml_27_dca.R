## ml_27_dca.R: decision curves on the held-out test split with the EAU comparators
## (follow-up all/none, EAU high risk at each stone, EAU high risk or >= 2 stones).
##   pwp_dca_test()        PWP gap-time 5-year absolute risk on the test intervals -> pwp_dca.csv/.pdf
##   two_cut_dca_refresh() two-cut-off discharge curves from the frozen cuts in
##                         25_two_threshold_cuts.csv -> 25_two_vs_one_cut_dca.csv
## Needs ml_00-ml_11, ml_04b, ml_25 and ml_15 (pwp_absolute_risk). Called by R/run_dca_ukb.R.

.pwp_test_frame <- function(entry, clean_df, ag_df) {
  cell <- load_cell(entry, clean_df, ag_df)
  pp <- cell$recipe$transform(cell$res$recipe_state,
                              cell$df[cell$splits$test_idx, , drop = FALSE], in_training = FALSE)
  list(fit = cell$res$final_fit$model, pp = pp)
}

pwp_dca_test <- function(registry, clean_df, ag_df,
                         keys = c("pwp_gt_all_portable_prs_ag", "pwp_gt_all_portable_ag"),
                         horizon = cfg$FOLLOW_UP_YRS, pts = seq(0.01, 0.60, by = 0.01)) {
  suppressMessages(library(ggplot2))
  keys <- intersect(keys, names(registry)); if (!length(keys)) return(invisible(NULL))
  lab_of <- c(pwp_gt_all_portable_prs_ag = "PWP gap-time, all predictors + PRS (5-y risk)",
              pwp_gt_all_portable_ag     = "PWP gap-time, all predictors (5-y risk)")
  rows <- NULL; risk <- list()
  for (k in keys) {
    z <- .pwp_test_frame(registry[[k]], clean_df, ag_df)
    if (is.null(z$fit)) { vlog("pwp_dca_test: ", k, " has no coxph model", level = "warn"); next }
    r  <- pwp_absolute_risk(z$fit, z$pp, horizon)
    id <- paste(z$pp$participant_id, z$pp$from_event_num, z$pp$tstart)
    if (is.null(rows)) rows <- z$pp[, c("participant_id", "from_event_num", "tstart", "tstop", "event")]
    risk[[k]] <- r[match(paste(rows$participant_id, rows$from_event_num, rows$tstart), id)]
  }
  if (is.null(rows)) return(invisible(NULL))
  lb <- .interval_labels(rows, H = horizon)
  ok <- !is.na(lb$y) & lb$w > 0 & Reduce(`&`, lapply(risk, is.finite))
  rows <- rows[ok, , drop = FALSE]; y <- lb$y[ok]; w <- lb$w[ok]
  prev <- sum(w * y) / sum(w)
  dca <- dplyr::bind_rows(
    lapply(names(risk), function(k) tibble::tibble(pt = pts,
      nb = .net_benefit(risk[[k]][ok], y, pts, w), strategy = lab_of[[k]], kind = "model")),
    tibble::tibble(pt = pts, nb = prev - (1 - prev) * pts / (1 - pts), strategy = "Follow up all", kind = "default"),
    tibble::tibble(pt = pts, nb = 0, strategy = "Follow up none", kind = "default"),
    dplyr::mutate(.eau_dca_rows(rows, y, w, pts, clean_df), kind = "comparator"))
  dca$n_intervals <- nrow(rows); dca$n_participants <- dplyr::n_distinct(rows$participant_id)
  dca$prevalence_ipcw <- prev; dca$horizon <- horizon
  utils::write.csv(dca, file.path(cfg$OUT_DIR, "pwp_dca.csv"), row.names = FALSE)
  pal <- c(`Follow up all` = "grey45", `Follow up none` = "grey20", `EAU high risk` = "#d95f02",
           `EAU high risk or >= 2 stones` = "#e6ab02",
           stats::setNames(c("#1b9e77", "#7570b3")[seq_along(risk)], unname(lab_of[names(risk)])))
  lt  <- c(`Follow up all` = "dashed", `Follow up none` = "dotted", `EAU high risk` = "solid",
           `EAU high risk or >= 2 stones` = "longdash",
           stats::setNames(rep("solid", length(risk)), unname(lab_of[names(risk)])))
  p <- ggplot(dca, aes(pt, nb, colour = strategy, linetype = strategy)) +
    geom_line(linewidth = 0.8, na.rm = TRUE) +
    scale_colour_manual(values = pal) + scale_linetype_manual(values = lt) +
    coord_cartesian(xlim = c(0, 0.6), ylim = c(-0.05, max(dca$nb, na.rm = TRUE) * 1.05)) +
    labs(x = sprintf("Threshold probability (%g-year risk of a further stone)", horizon),
         y = "Net benefit (IPCW)", colour = NULL, linetype = NULL,
         title = "Decision curves: PWP gap-time 5-year risk vs EAU",
         subtitle = sprintf("Held-out test intervals (%s participants, every starting stone); absolute risk from the UK Biobank baseline hazard",
                            format(dplyr::n_distinct(rows$participant_id), big.mark = ","))) +
    theme_bw(base_size = 11) + theme(legend.position = "bottom") +
    guides(colour = guide_legend(ncol = 2))
  ggplot2::ggsave(file.path(cfg$OUT_DIR, "pwp_dca.pdf"), p, width = 9, height = 6)
  vlog("pwp_dca_test: ", nrow(rows), " test intervals; wrote pwp_dca.csv/.pdf", level = "ok")
  invisible(dca)
}

two_cut_dca_refresh <- function(registry, clean_df, ag_df, key = "pwp_gt_all_portable_prs_ag",
                                pts = seq(0.02, 0.60, by = 0.01)) {
  cf <- file.path(cfg$CACHE_DIR, "25_two_threshold_cuts.csv")
  if (!file.exists(cf) || !key %in% names(registry)) {
    vlog("two_cut_dca_refresh: no frozen cuts or no ", key, level = "warn"); return(invisible(NULL)) }
  cuts <- data.table::fread(cf)[1, ]
  te <- .ag_scores(registry[[key]], clean_df, ag_df, "test"); lt <- .interval_labels(te$df)
  ok <- is.finite(te$pred) & !is.na(lt$y) & lt$w > 0          # the rows two_threshold_groups() used
  d <- te$df[ok, , drop = FALSE]; p <- te$pred[ok]; y <- lt$y[ok]; w <- lt$w[ok]
  prev <- sum(w * y) / sum(w)
  dca <- dplyr::bind_rows(
    tibble::tibble(pt = pts, nb = .net_benefit(as.numeric(p >= cuts$rule_out_cut), y, pts, w),
                   strategy = "Discharge low tier (rule-out cut)"),
    tibble::tibble(pt = pts, nb = .net_benefit(as.numeric(p >= cuts$youden_cut), y, pts, w),
                   strategy = "Discharge below Youden cut"),
    tibble::tibble(pt = pts, nb = prev - (1 - prev) * pts / (1 - pts), strategy = "Follow up all"),
    tibble::tibble(pt = pts, nb = 0, strategy = "Follow up none"),
    .eau_dca_rows(d, y, w, pts, clean_df))
  data.table::fwrite(dca, file.path(cfg$CACHE_DIR, "25_two_vs_one_cut_dca.csv"))
  two_cut_dca_plot(dca, key)
  vlog("two_cut_dca_refresh: ", sum(ok), " test intervals; EAU added", level = "ok")
  invisible(dca)
}
