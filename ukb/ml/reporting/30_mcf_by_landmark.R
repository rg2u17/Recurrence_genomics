## 30_mcf_by_landmark.R: supplementary figure, Nelson-Aalen mean cumulative function of further stones from the
## 1st and from the 2nd stone, for the two UK Biobank recurrence definitions with All of Us alongside.
## UK Biobank: from the 1st stone, every Andersen-Gill interval; from the 2nd stone, the intervals of participants
## with a 2nd stone, clock reset at it. Every further stone counts (>= 6 months after the previous one).
## Estimator as ml_24 external_mcf_curves(): survfit cumhaz, participant-clustered log-scale 95% band,
## 0.05-year grid, cut where fewer than 20 remain at risk. All of Us: the exported landmark curves of 07,
## group "Overall", landmarks 1 and 2.
## Reads cache_<def>/04_ag_intervals.csv (participant level, read in-script only); aou_results/<ICD-pair set>/
## recurrent_event_mcf_landmark_aou, recurrent_event_mcf_landmark_summary_aou.
## Writes figS_mcf_by_landmark.{pdf,png} and figS_mcf_by_landmark_summary.csv to report/.
## Run from ukb/ml/: Rscript reporting/30_mcf_by_landmark.R
suppressPackageStartupMessages({ library(data.table); library(survival); library(ggplot2) })
source("reporting/config_local.R")
OUT  <- REPORT_DIR
GRID <- seq(0, 10, by = 0.05)
AOU  <- file.path("aou_results", AOU_MODEL_SETS[["icd_pair"]])
PAN  <- c(icd_pair = "UK Biobank: ICD-pair definition",
          original = "UK Biobank: original definition",
          aou     = "All of Us")
LM   <- c(`1` = "From 1st stone", `2` = "From 2nd stone")
COL  <- c("From 1st stone" = "#E08214", "From 2nd stone" = "#542788")

mcf_one <- function(z, min_risk = 20L) {
  f <- tryCatch(survfit(Surv(tstart, tstop, event) ~ 1, data = z, cluster = participant_id),
                error = function(e) survfit(Surv(tstart, tstop, event) ~ 1, data = z))
  i   <- findInterval(GRID, f$time)
  est <- ifelse(i == 0L, 0, f$cumhaz[pmax(i, 1L)])
  se  <- ifelse(i == 0L, 0, f$std.chaz[pmax(i, 1L)])
  nr  <- vapply(GRID, function(t) sum(z$tstart <= t & z$tstop > t), numeric(1))
  k   <- cumprod(nr >= min_risk) == 1
  r   <- ifelse(est > 0, exp(1.96 * se / est), 1)
  data.frame(time = GRID, est = est, lo = est / r, hi = est * r)[k, ]
}
at <- function(cv, t) { j <- findInterval(t, cv$time); if (j == 0 || max(cv$time) < t - 1e-9) NA else cv$est[j] }

curves <- list(); summ <- list()
for (s in c("icd_pair", "original")) {
  ag <- fread(file.path(UKB_SETS[[s]]$cache, "04_ag_intervals.csv"), data.table = FALSE)
  ag$participant_id <- as.character(ag$participant_id)
  ag <- ag[ag$tstop > ag$tstart, ]
  for (l in names(LM)) {
    z <- ag[ag$from_event_num >= as.integer(l), ]
    t0 <- tapply(z$tstart, z$participant_id, min)          # time of the landmark stone
    z$tstart <- z$tstart - t0[z$participant_id]; z$tstop <- z$tstop - t0[z$participant_id]
    cv <- mcf_one(z)
    curves[[length(curves) + 1L]] <- cbind(cv, landmark = LM[[l]], panel = s)
    py <- sum(z$tstop - z$tstart)
    summ[[length(summ) + 1L]] <- data.frame(panel = s, landmark = LM[[l]],
      participants = length(unique(z$participant_id)), events = sum(z$event), person_years = round(py),
      rate_per_100py = round(100 * sum(z$event) / py, 2),
      mcf_1y = at(cv, 1), mcf_2y = at(cv, 2), mcf_5y = at(cv, 5), mcf_10y = at(cv, 10))
  }
}

a <- fread(file.path(AOU, sprintf("%s__%s.csv", "recurrent_event_mcf_landmark_aou", AOU_MODEL_SETS[["icd_pair"]])), data.table = FALSE)
a <- a[a$group == "Overall" & a$landmark %in% 1:2, ]
for (l in names(LM)) {
  z <- a[a$landmark == as.integer(l), ]; z <- z[order(z$time), ]
  j <- findInterval(GRID, z$time); keep <- j > 0 & GRID <= max(z$time)
  curves[[length(curves) + 1L]] <- data.frame(time = GRID[keep], est = z$est[j[keep]], lo = z$lo[j[keep]],
                                              hi = z$hi[j[keep]], landmark = LM[[l]], panel = "aou")
}
as <- fread(file.path(AOU, sprintf("%s__%s.csv", "recurrent_event_mcf_landmark_summary_aou", AOU_MODEL_SETS[["icd_pair"]])), data.table = FALSE)
as <- as[as$group == "Overall" & as$landmark %in% 1:2, ]
summ[[length(summ) + 1L]] <- data.frame(panel = "aou", landmark = unname(LM[as.character(as$landmark)]),
  participants = as$participants, events = as$events, person_years = as$person_years,
  rate_per_100py = as$rate_per_100py, mcf_1y = as$mcf_1y, mcf_2y = as$mcf_2y, mcf_5y = as$mcf_5y, mcf_10y = as$mcf_10y)

cv <- do.call(rbind, curves); sm <- do.call(rbind, summ)
mc <- c("mcf_1y", "mcf_2y", "mcf_5y", "mcf_10y"); sm[, mc] <- round(sm[, mc], 3)
sm$panel_label <- PAN[sm$panel]
write.csv(sm, file.path(OUT, "figS_mcf_by_landmark_summary.csv"), row.names = FALSE)

lab <- sapply(names(PAN), function(p) { x <- sm[sm$panel == p, ]
  sprintf("%s\nn = %s from 1st stone; %s from 2nd stone", PAN[[p]],
          format(x$participants[x$landmark == LM[[1]]], big.mark = ","),
          format(x$participants[x$landmark == LM[[2]]], big.mark = ",")) })
cv$panel <- factor(lab[cv$panel], lab); cv$landmark <- factor(cv$landmark, LM)

ends <- do.call(rbind, lapply(split(cv, list(cv$panel, cv$landmark), drop = TRUE), function(z) z[which.max(z$time), ]))
ends$ly <- ends$est
for (pn in unique(ends$panel)) {
  i <- which(ends$panel == pn); if (length(i) != 2) next
  gap <- 0.12 - abs(diff(ends$est[i]))
  if (gap > 0) { up <- i[which.max(ends$est[i])]; dn <- setdiff(i, up)
    ends$ly[up] <- ends$ly[up] + gap / 2; ends$ly[dn] <- ends$ly[dn] - gap / 2 }
}

p <- ggplot(cv, aes(time, est, colour = landmark, fill = landmark)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, colour = NA) +
  geom_step(linewidth = 0.7) +
  geom_text(data = ends, aes(y = ly, label = sprintf("%.2f", est)), hjust = -0.15, size = 3, show.legend = FALSE) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = COL, name = NULL) + scale_fill_manual(values = COL, name = NULL) +
  scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 11.2), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(breaks = seq(0, 5, 0.5), expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Years from the index stone", y = "Mean cumulative number of further stones",
       caption = paste(
         "Nelson-Aalen mean cumulative function, every further stone counted; 95% bands participant-clustered (log scale).",
         "From 2nd stone: participants who had a 2nd stone, clock reset at it. A further stone counts only >= 6 months after the previous one.",
         "Curves stop where fewer than 20 participants remain at risk.", sep = "\n")) +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(size = 8.5, lineheight = 1.05), panel.grid.minor = element_blank(),
        plot.caption = element_text(hjust = 0, size = 7.5, colour = "grey30"))

w <- 11; h <- 4.6
grDevices::pdf(file.path(OUT, "figS_mcf_by_landmark.pdf"), width = w, height = h); print(p); invisible(dev.off())
if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(file.path(OUT, "figS_mcf_by_landmark.png"), width = w, height = h, units = "in", res = 200)
} else grDevices::png(file.path(OUT, "figS_mcf_by_landmark.png"), width = w, height = h, units = "in", res = 200, type = "quartz")
print(p); invisible(dev.off())
print(sm[, c("panel", "landmark", "participants", "events", "person_years", "rate_per_100py", mc)], row.names = FALSE)
