# Binds the UK Biobank and All of Us recurrent-event outputs (aggregate curve points and summary
# tables, same columns in both cohorts) into single frames, with plotting and table helpers for the
# joint figures. Reads the UKB and AoU files from the working directory by default.
#   source("recurrent_event_joint.R")
#   re <- load_recurrent_event(); plot_mcf_joint(re$landmark_curves)

# UKB file <-> AoU file, and what each holds.
RE_PAIRS <- data.frame(
  analysis = c("landmark_curves", "landmark_summary", "rate_by_event_number",
               "rate_ratios", "inter_event_sweep", "inter_event_four_group",
               "mcf_by_eau", "mcf_whole_cohort",
               "rate_pairwise", "inter_event_curves", "four_group_curves",
               "four_group_models",
               # PRS versions, from 04_prognostic_accuracy_with_prs.Rmd; no All of Us
               # counterpart (NA_character_ below).
               "prs_landmark_curves", "prs_landmark_summary",
               "prs_rate_by_event_number", "prs_rate_ratios",
               "prs_inter_event_four_group",
               # MCF from each index event by EAU component count (0/1/2/>=3), the count
               # re-ascertained at that index event.
               "components_landmark_curves", "components_landmark_summary"),
  ukb = c("recurrent_event_mcf_landmark_ukb.csv",
          "recurrent_event_mcf_landmark_summary_ukb.csv",
          "recurrent_event_rate_by_event_number_ukb.csv",
          "recurrent_event_rate_ratios_ukb.csv",
          "recurrent_event_mcf_by_inter_event_time_ukb.csv",
          "recurrent_event_mcf_four_group_ukb.csv",
          "recurrent_event_mcf_by_eau_ukb.csv",
          "recurrent_event_mcf_whole_cohort_ukb.csv",
          "recurrent_event_rate_pairwise_ukb.csv",
          "recurrent_event_mcf_inter_event_curves_ukb.csv",
          "recurrent_event_mcf_four_group_curves_ukb.csv",
          "recurrent_event_four_group_models_ukb.csv",
          "prs_recurrent_event_mcf_landmark_ukb.csv",
          "prs_recurrent_event_mcf_landmark_summary_ukb.csv",
          "prs_rate_by_event_number_ukb.csv",
          "prs_rate_ratios_by_event_number_ukb.csv",
          "prs_recurrent_event_mcf_four_group_ukb.csv",
          "recurrent_event_mcf_components_landmark_ukb.csv",
          "recurrent_event_mcf_components_landmark_summary_ukb.csv"),
  aou = c("recurrent_event_mcf_landmark_aou.csv",
          "recurrent_event_mcf_landmark_summary_aou.csv",
          "recurrent_event_rate_by_event_number_aou.csv",
          "recurrent_event_rate_ratios_aou.csv",
          "recurrent_event_mcf_by_inter_event_time_aou.csv",
          "recurrent_event_mcf_four_group_aou.csv",
          "recurrent_event_mcf_by_eau_aou.csv",
          NA_character_,    # the AoU landmark-1 "Overall" curve is the equivalent
          "recurrent_event_rate_pairwise_aou.csv",
          "recurrent_event_mcf_inter_event_curves_aou.csv",
          "recurrent_event_mcf_four_group_curves_aou.csv",
          "recurrent_event_four_group_models_aou.csv",
          NA_character_, NA_character_, NA_character_, NA_character_, NA_character_,
          "recurrent_event_mcf_components_landmark_aou.csv",
          "recurrent_event_mcf_components_landmark_summary_aou.csv"),
  stringsAsFactors = FALSE)
stopifnot(nrow(RE_PAIRS) == length(RE_PAIRS$analysis))   # the three vectors must stay aligned

# Harmonise the risk-group label: All of Us writes 0/1 (or TRUE/FALSE) where UK Biobank writes
# the spelled-out level.
.norm_group <- function(d) {
  if (is.null(d) || !"group" %in% names(d)) return(d)
  g <- as.character(d$group)
  # Component counts ("2" or ">=3" present) are left alone: there 0 and 1 are counts of criteria.
  if (any(g %in% c("2", "\u22653", ">=3"))) return(d)
  d$group <- dplyr::recode(g,
    "0" = "EAU low risk", "1" = "EAU high risk",
    "FALSE" = "EAU low risk", "TRUE" = "EAU high risk",
    "low_risk" = "EAU low risk", "high_risk" = "EAU high risk",
    "Low risk" = "EAU low risk", "High risk" = "EAU high risk",
    .default = g)
  d
}

# Read both sides of every pair and bind; a missing file is reported, not silently dropped.
# UKB files carry a `_ukb` suffix and AoU files `_aou`.
load_recurrent_event <- function(ukb_dir = ".",
                                 aou_dir = ".",
                                 quiet = FALSE) {
  rd <- function(f) if (is.na(f) || !file.exists(f)) NULL else
    tryCatch(utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE),
             error = function(e) NULL)
  out <- list()
  for (i in seq_len(nrow(RE_PAIRS))) {
    nm <- RE_PAIRS$analysis[i]
    u  <- rd(file.path(ukb_dir, RE_PAIRS$ukb[i]))
    a  <- if (is.na(RE_PAIRS$aou[i])) NULL else rd(file.path(aou_dir, RE_PAIRS$aou[i]))
    if (is.null(u) && is.null(a)) {
      if (!quiet) message("  ", nm, ": neither cohort present -- skipped")
      next
    }
    if (!quiet) {
      if (is.null(a)) message("  ", nm, ": UKB only",
        if (is.na(RE_PAIRS$aou[i])) " (no AoU counterpart defined)"
        else paste0(" -- ", RE_PAIRS$aou[i], " not found in ", aou_dir))
      else if (is.null(u)) message("  ", nm, ": AoU only")
    }
    if (!is.null(u) && !"Cohort" %in% names(u)) u$Cohort <- "UKB"
    if (!is.null(a) && !"Cohort" %in% names(a)) a$Cohort <- "AoU"
    # `group` is character in UK Biobank and integer 0/1 in All of Us; harmonise to the UKB labels.
    u <- .norm_group(u); a <- .norm_group(a)
    out[[nm]] <- tryCatch(dplyr::bind_rows(u, a), error = function(e) {
      cl <- intersect(names(u), names(a))
      bad <- cl[vapply(cl, function(k) !identical(class(u[[k]]), class(a[[k]])), logical(1))]
      message("  ", nm, ": could not bind -- type mismatch in: ",
              paste(sprintf("%s (UKB %s / AoU %s)", bad,
                            vapply(bad, function(k) class(u[[k]])[1], ""),
                            vapply(bad, function(k) class(a[[k]])[1], "")),
                    collapse = ", "))
      dplyr::bind_rows(u["Cohort"][0, , drop = FALSE])
    })
  }
  if (!quiet) {
    n <- vapply(out, nrow, integer(1))
    message("loaded ", length(out), " analyses: ",
            paste(sprintf("%s (%d rows)", names(n), n), collapse = ", "))
  }
  out
}

# UKB vs AoU index-event curves, cohort as line type, one panel per index event. List names and
# file names use `landmark` for the index event (the interface shared with RE_PAIRS).
plot_mcf_joint <- function(landmark_df, groups = "Overall", x_max = 10) {
  suppressMessages(library(ggplot2))
  d <- landmark_df[landmark_df$group %in% groups, , drop = FALSE]
  if (!nrow(d)) { message("no rows for groups: ", paste(groups, collapse = ", "));
                  return(invisible(NULL)) }
  lv <- paste0("From event ", sort(unique(d$landmark)))
  d$landmark_label <- factor(d$landmark_label, levels = lv)
  d$Cohort <- factor(d$Cohort, levels = c("UKB", "AoU"))
  # scale on the estimates, not the CI band: at the tail few remain at risk and
  # the band runs far above every curve
  y_top <- max(d$est[d$time <= x_max], na.rm = TRUE) * 1.25
  ggplot(d, aes(time, est, colour = Cohort, linetype = Cohort)) +
    geom_step(linewidth = 0.95) +
    facet_wrap(~ landmark_label) +
    scale_colour_manual(values = c(UKB = "#3367d6", AoU = "#d95f02"), name = NULL) +
    scale_linetype_manual(values = c(UKB = "solid", AoU = "longdash"), name = NULL) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(0, y_top)) +
    geom_vline(xintercept = c(2, 5), linetype = "dotted", colour = "grey55") +
    labs(x = "Years since the landmark stone event",
         y = "Mean cumulative number of subsequent stone events",
         title = "Recurrent-event burden: UK Biobank vs All of Us",
         subtitle = paste0("Nelson-Aalen MCF, each curve re-origined at its own landmark",
                           " event; group: ", paste(groups, collapse = ", "))) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
          strip.text = element_text(face = "bold"),
          plot.subtitle = element_text(size = 10, colour = "grey30"))
}

# Side-by-side rate table: one row per (analysis unit, cohort) with the drop.
compare_rates <- function(landmark_summary) {
  w <- landmark_summary[, c("landmark", "group", "Cohort", "participants",
                            "rate_per_100py", "mcf_2y", "mcf_5y", "mcf_10y")]
  long <- stats::reshape(w, direction = "wide", idvar = c("landmark", "group"),
                         timevar = "Cohort")
  names(long) <- sub("\\.", "_", names(long))
  if (all(c("rate_per_100py_UKB", "rate_per_100py_AoU") %in% names(long)))
    long$rate_ratio_AoU_vs_UKB <- round(long$rate_per_100py_AoU /
                                        long$rate_per_100py_UKB, 3)
  long
}

# Single-panel version: all index events as separate lines on one set of axes, whole cohort.
# `pairwise` (recurrent_event_rate_pairwise_*.csv) is drawn as an inset table. Its contrasts come
# from disjoint intervals, each attributed once to the event number it starts from; the plotted
# curves are nested cohorts and are not compared with each other.
plot_mcf_landmarks_one_panel <- function(landmark_df, pairwise = NULL,
                                         cohort = "UKB", x_max = 10,
                                         inset_x = 0.35, inset_y = 0.97) {
  suppressMessages(library(ggplot2))
  d <- landmark_df[landmark_df$group %in% "Overall", , drop = FALSE]
  if ("Cohort" %in% names(d) && !is.null(cohort)) d <- d[d$Cohort == cohort, , drop = FALSE]
  if (!nrow(d)) { message("no Overall rows for cohort: ", cohort); return(invisible(NULL)) }
  lv <- paste0("From event ", sort(unique(d$landmark)))
  d$landmark_label <- factor(d$landmark_label, levels = lv)
  cols <- stats::setNames(c("#4575b4", "#91bfdb", "#fdae61", "#d73027")[seq_along(lv)], lv)
  # scale on the estimates: at the tail few remain at risk and the CI band runs
  # far above every curve
  y_top <- max(d$est[d$time <= x_max], na.rm = TRUE) * 1.30

  p <- ggplot(d, aes(time, est, colour = landmark_label, fill = landmark_label)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.13, colour = NA) +
    geom_step(linewidth = 1) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_fill_manual(values = cols, name = NULL) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(0, y_top)) +
    geom_vline(xintercept = c(2, 5), linetype = "dotted", colour = "grey55") +
    labs(x = "Years since the landmark stone event",
         y = "Mean cumulative number of subsequent stone events (95% CI)",
         title = "Recurrent-event burden by index stone event",
         subtitle = paste("Nelson-Aalen MCF, each curve re-origined at its own index event.",
                          "\nInset: rate ratios on DISJOINT intervals -- the nested curves",
                          "themselves cannot be compared.")) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 9, colour = "grey30"))

  if (!is.null(pairwise) && nrow(pairwise)) {
    pw <- pairwise
    if ("Cohort" %in% names(pw) && !is.null(cohort)) pw <- pw[pw$Cohort == cohort, , drop = FALSE]
    # contrasts among index events 1-3 and the "4+" disjoint group
    .keep <- c("1", "2", "3", "4+")
    pw <- pw[pw$from_event %in% .keep & pw$to_event %in% .keep, , drop = FALSE]
    if (nrow(pw)) {
      pw <- pw[order(pw$from_event, pw$to_event), ]
      rowf <- function(a, b, c) sprintf("%-12s %13s %8s", a, b, c)
      lines <- c(rowf("contrast", "rate ratio", "p"), strrep("-", 35),
                 vapply(seq_len(nrow(pw)), function(i)
                   rowf(sub("^event ", "", sub(" vs event ", " v ", pw$contrast[i])),
                        sprintf("%.2f (%.2f-%.2f)", pw$RR[i], pw$CI_low[i], pw$CI_high[i]),
                        as.character(pw$p[i])), character(1)))
      p <- p + annotate("label", x = x_max * inset_x, y = y_top * inset_y,
                        label = paste(lines, collapse = "\n"), hjust = 0.5, vjust = 1,
                        size = 2.6, lineheight = 1.05, family = "mono",
                        colour = "black", fill = "white",
                        label.padding = grid::unit(5, "pt"))
    }
  }
  p
}

# The "short time between events" curves, both cohorts where available.
plot_inter_event_curves <- function(curve_df, title_suffix = "", x_max = 10) {
  suppressMessages(library(ggplot2))
  if (is.null(curve_df) || !nrow(curve_df)) return(invisible(NULL))
  d <- curve_df
  gcol <- if ("group" %in% names(d)) "group" else "grp"
  d$.g <- as.character(d[[gcol]])
  y_top <- max(d$est[d$time <= x_max], na.rm = TRUE) * 1.25
  p <- ggplot(d, aes(time, est, colour = .g, fill = .g)) +
    { if (all(c("lo","hi") %in% names(d)))
        geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.13, colour = NA) else NULL } +
    geom_step(linewidth = 0.95) +
    scale_colour_brewer(palette = "Dark2", name = NULL) +
    scale_fill_brewer(palette = "Dark2", name = NULL) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(0, y_top)) +
    geom_vline(xintercept = c(2, 5), linetype = "dotted", colour = "grey55") +
    labs(x = "Years since the 2nd stone event",
         y = "Mean cumulative number of subsequent stone events",
         title = paste0("Inter-event time and recurrent-event burden", title_suffix),
         subtitle = paste("Landmark at the 2nd event; groups fixed by the OBSERVED 1->2 gap,",
                          "so nothing is conditioned on the future")) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 9, colour = "grey30"))
  # Facet by index event when present; comparisons are within a panel (the cohorts are nested).
  if (!"landmark" %in% names(d) && "index_event" %in% names(d)) d$landmark <- d$index_event
  has_lm <- "landmark" %in% names(d) && length(unique(d$landmark)) > 1
  if (has_lm) {
    d$index_label <- factor(paste0("From event ", d$landmark),
                               levels = paste0("From event ", sort(unique(d$landmark))))
    p <- p %+% d + facet_wrap(~ index_label, nrow = 1) +
      labs(subtitle = paste("Compare WITHIN a panel, not across: the landmark",
                            "cohorts are nested."))
  } else if ("Cohort" %in% names(d) && length(unique(d$Cohort)) > 1) {
    p <- p + facet_wrap(~ Cohort)
  }
  p
}

# Time cut-offs only, faceted, with no EAU stratification: does any definition of "short time
# between events" separate the ongoing rate? Cohorts are line type when both are present.
plot_inter_event_facets <- function(curve_df, x_max = 10) {
  suppressMessages(library(ggplot2))
  if (is.null(curve_df) || !nrow(curve_df) || !"cutoff_months" %in% names(curve_df)) {
    message("inter-event curves carry no cutoff_months column")
    return(invisible(NULL))
  }
  d <- curve_df
  gcol <- if ("group" %in% names(d)) "group" else "grp"
  d$gap_side <- ifelse(grepl("<", as.character(d[[gcol]])), "short gap", "long gap")
  d$cutoff_label <- factor(paste0(d$cutoff_months, "-month cut-off"),
                           levels = paste0(sort(unique(d$cutoff_months)), "-month cut-off"))
  has_lm <- any(c("landmark","index_event") %in% names(d))
  if (has_lm)
    d$index_label <- factor(paste0("From event ", d$landmark),
                               levels = paste0("From event ", sort(unique(d$landmark))))
  y_top <- max(d$est[d$time <= x_max], na.rm = TRUE) * 1.15
  two_cohorts <- "Cohort" %in% names(d) && length(unique(d$Cohort)) > 1
  p <- ggplot(d, aes(time, est, colour = gap_side, fill = gap_side)) +
    { if (!two_cohorts) geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.13, colour = NA)
      else NULL } +
    { if (two_cohorts) geom_step(aes(linetype = Cohort), linewidth = 0.85)
      else geom_step(linewidth = 0.85) } +
    { if (has_lm) facet_grid(cutoff_label ~ index_label)
      else facet_wrap(~ cutoff_label, ncol = 3) } +
    scale_colour_manual(values = c("short gap" = "#1b9e77", "long gap" = "#d95f02"),
                        name = NULL) +
    scale_fill_manual(values = c("short gap" = "#1b9e77", "long gap" = "#d95f02"),
                      name = NULL) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(0, y_top)) +
    geom_vline(xintercept = c(2, 5), linetype = "dotted", colour = "grey55") +
    labs(x = "Years since the landmark stone event",
         y = "Mean cumulative number of subsequent stone events (95% CI)",
         title = "Inter-event time alone: every cut-off at every starting event",
         subtitle = paste("Groups fixed by the observed gap INTO the landmark event.",
                          "A cut-off that mattered would separate in its own panel.")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 9, colour = "grey30"),
          strip.text = element_text(face = "bold"))
  p
}

# --- tables ------------------------------------------------------------------
# Styled-table helper; picks LaTeX or HTML from the knit context.
re_table <- function(x, caption = NULL, digits = 3, font_size = 8,
                     col.names = NA, full_width = FALSE) {
  if (is.null(x) || !nrow(x)) { cat("(no rows)\n"); return(invisible(NULL)) }
  suppressMessages(library(kableExtra))
  fmt <- if (knitr::is_latex_output()) "latex" else "html"
  # A bare % in a LaTeX caption starts a comment; escape it (leaving an escaped one alone).
  if (fmt == "latex" && !is.null(caption))
    caption <- gsub("(?<!\\\\)%", "\\\\%", caption, perl = TRUE)
  k <- kableExtra::kbl(x, caption = caption, digits = digits, booktabs = TRUE,
                       format = fmt, escape = TRUE,
                       col.names = if (identical(col.names, NA)) names(x) else col.names)
  # Wide tables are scaled down to the text width; narrow tables keep a repeated header
  # (`repeat_header` forces a longtable, to which `scale_down` does not apply).
  wide <- ncol(x) >= 8 ||
    sum(pmax(nchar(names(x)),
             vapply(x, function(cl) max(nchar(format(cl)), 0L), integer(1)))) > 95
  out <- if (fmt == "latex")
    kableExtra::kable_styling(
      k,
      latex_options = if (wide) c("hold_position", "scale_down")
                      else c("hold_position", "repeat_header"),
      font_size = font_size, full_width = full_width)
  else
    kableExtra::kable_styling(k, bootstrap_options = c("striped", "hover",
                                                       "condensed"),
                              font_size = 12, full_width = full_width,
                              position = "left")
  # Emitted with cat(); call from a chunk with results='asis'.
  cat("\n", as.character(out), "\n", sep = "")
  invisible(out)
}

# Column names people can read, applied where a frame has the known raw names.
re_pretty <- function(x) {
  if (is.null(x)) return(NULL)
  map <- c(landmark = "Index event", index_event = "Index event", group = "Group", Cohort = "Cohort",
           participants = "Participants", events = "Events",
           person_years = "Person-years", rate_per_100py = "Rate /100 py",
           mcf_1y = "MCF 1y", mcf_2y = "MCF 2y", mcf_5y = "MCF 5y",
           mcf_10y = "MCF 10y", cutoff_months = "Cut-off (mo)",
           contrast = "Contrast", RR = "Rate ratio", CI_low = "CI low",
           CI_high = "CI high", p = "p", model = "Model", term = "Term",
           ev_grp = "Starts at event", intervals = "Intervals",
           RR_short_vs_long = "RR short vs long", RR_p = "p (whole period)",
           RR_first5y = "RR first 5y", RR_first5y_p = "p (first 5y)",
           scheme = "Scheme", RR_high_vs_low = "RR high vs low",
           pct_classified_high = "% classified high",
           from_event = "From", to_event = "To")
  nm <- names(x); names(x) <- ifelse(nm %in% names(map), unname(map[nm]), nm)
  x
}
