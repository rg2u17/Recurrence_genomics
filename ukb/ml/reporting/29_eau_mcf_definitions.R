## 29_eau_mcf_definitions.R: supplementary figure, Nelson-Aalen mean cumulative function of further stones from
## the first stone, EAU high risk vs not, for the two UK Biobank recurrence definitions with All of Us alongside.
## UK Biobank: Andersen-Gill intervals on years from the first stone, every further stone counted; EAU high risk =
## eau_high at the first stone. Estimator as ml_24 external_mcf_curves(): survfit cumhaz, participant-clustered
## log-scale 95% band, 0.05-year grid, each curve cut where fewer than 20 remain at risk.
## All of Us: the exported landmark curves of 07 (landmark 1; EAU at the first stone).
## Reads cache_<def>/04_ag_intervals.csv, 07_clean.csv (participant level, read in-script only);
## aou_results/<ICD-pair set>/recurrent_event_mcf_landmark_aou, recurrent_event_mcf_landmark_summary_aou.
## Writes figS_eau_mcf_definitions.{pdf,png} and figS_eau_mcf_definitions_summary.csv to report/.
## Run from ukb/ml/: Rscript reporting/29_eau_mcf_definitions.R
suppressPackageStartupMessages({ library(data.table); library(survival); library(ggplot2) })
source("reporting/config_local.R")
OUT  <- REPORT_DIR
GRID <- seq(0, 10, by = 0.05)
AOU  <- file.path("aou_results", AOU_MODEL_SETS[["icd_pair"]])
PAN  <- c(icd_pair = "UK Biobank: ICD-pair definition",
          original = "UK Biobank: original definition",
          aou     = "All of Us")
GRP  <- c("EAU high risk", "Not EAU high risk")
COL  <- c("EAU high risk" = "#B2182B", "Not EAU high risk" = "#2166AC")

mcf_one <- function(z, min_risk = 20L) {
  f <- tryCatch(survfit(Surv(tstart, tstop, event) ~ 1, data = z, cluster = participant_id),
                error = function(e) survfit(Surv(tstart, tstop, event) ~ 1, data = z))
  i   <- findInterval(GRID, f$time)
  est <- ifelse(i == 0L, 0, f$cumhaz[pmax(i, 1L)])
  se  <- ifelse(i == 0L, 0, f$std.chaz[pmax(i, 1L)])
  nr  <- vapply(GRID, function(t) sum(z$tstart <= t & z$tstop > t), numeric(1))
  k   <- cumprod(nr >= min_risk) == 1
  r   <- ifelse(est > 0, exp(1.96 * se / est), 1)
  data.frame(time = GRID, est = est, lo = est / r, hi = est * r, n_risk = nr)[k, ]
}

curves <- list(); summ <- list()
for (s in c("icd_pair", "original")) {
  cache <- UKB_SETS[[s]]$cache
  ag <- fread(file.path(cache, "04_ag_intervals.csv"), data.table = FALSE)
  d  <- fread(file.path(cache, "07_clean.csv"), select = c("participant_id", "eau_high"), data.table = FALSE)
  ag$participant_id <- as.character(ag$participant_id); d$participant_id <- as.character(d$participant_id)
  ag$grp <- ifelse(d$eau_high[match(ag$participant_id, d$participant_id)] == 1, GRP[1], GRP[2])
  ag <- ag[!is.na(ag$grp) & ag$tstop > ag$tstart, ]
  for (g in GRP) {
    z  <- ag[ag$grp == g, ]
    cv <- mcf_one(z)
    curves[[length(curves) + 1L]] <- cbind(cv, group = g, panel = s)
    at <- function(t) { j <- findInterval(t, cv$time); if (j == 0 || max(cv$time) < t - 1e-9) NA else cv$est[j] }
    py <- sum(z$tstop - z$tstart)
    summ[[length(summ) + 1L]] <- data.frame(panel = s, group = g,
      participants = length(unique(z$participant_id)), events = sum(z$event), person_years = round(py),
      rate_per_100py = round(100 * sum(z$event) / py, 2),
      mcf_1y = at(1), mcf_2y = at(2), mcf_5y = at(5), mcf_10y = at(10))
  }
}

## All of Us: exported aggregate curves, landmark 1 (first stone), resampled to the grid
a <- fread(file.path(AOU, sprintf("%s__%s.csv", "recurrent_event_mcf_landmark_aou", AOU_MODEL_SETS[["icd_pair"]])), data.table = FALSE)
a <- a[a$landmark == 1 & a$group != "Overall", ]
a$group <- ifelse(a$group == "EAU high risk", GRP[1], GRP[2])
for (g in GRP) {
  z <- a[a$group == g, ]; z <- z[order(z$time), ]
  j <- findInterval(GRID, z$time); keep <- j > 0 & GRID <= max(z$time)
  curves[[length(curves) + 1L]] <- data.frame(time = GRID[keep], est = z$est[j[keep]], lo = z$lo[j[keep]],
                                              hi = z$hi[j[keep]], n_risk = NA, group = g, panel = "aou")
}
as <- fread(file.path(AOU, sprintf("%s__%s.csv", "recurrent_event_mcf_landmark_summary_aou", AOU_MODEL_SETS[["icd_pair"]])), data.table = FALSE)
as <- as[as$landmark == 1 & as$group != "Overall", ]
summ[[length(summ) + 1L]] <- data.frame(panel = "aou", group = ifelse(as$group == "EAU high risk", GRP[1], GRP[2]),
  participants = as$participants, events = as$events, person_years = as$person_years,
  rate_per_100py = as$rate_per_100py, mcf_1y = as$mcf_1y, mcf_2y = as$mcf_2y, mcf_5y = as$mcf_5y, mcf_10y = as$mcf_10y)

cv <- do.call(rbind, curves); sm <- do.call(rbind, summ)
sm[, c("mcf_1y", "mcf_2y", "mcf_5y", "mcf_10y")] <- round(sm[, c("mcf_1y", "mcf_2y", "mcf_5y", "mcf_10y")], 3)
sm$panel_label <- PAN[sm$panel]
write.csv(sm, file.path(OUT, "figS_eau_mcf_definitions_summary.csv"), row.names = FALSE)

## panel labels carry n and the rate ratio (crude, events per person-year)
rr <- sapply(names(PAN), function(p) { x <- sm[sm$panel == p, ]
  x$rate_per_100py[x$group == GRP[1]] / x$rate_per_100py[x$group == GRP[2]] })
lab <- sapply(names(PAN), function(p) { x <- sm[sm$panel == p, ]
  sprintf("%s\n%s first stones, %s further stones; rate ratio %.2f", PAN[[p]],
          format(sum(x$participants), big.mark = ","), format(sum(x$events), big.mark = ","), rr[[p]]) })
cv$panel <- factor(lab[cv$panel], lab)
cv$group <- factor(cv$group, GRP)

## end-of-curve labels at 10 years
ends <- do.call(rbind, lapply(split(cv, list(cv$panel, cv$group), drop = TRUE), function(z) z[which.max(z$time), ]))
ends$ly <- ends$est                                   # pull close labels apart
for (pn in unique(ends$panel)) {
  i <- which(ends$panel == pn); if (length(i) != 2) next
  gap <- 0.09 - abs(diff(ends$est[i]))
  if (gap > 0) { up <- i[which.max(ends$est[i])]; dn <- setdiff(i, up)
    ends$ly[up] <- ends$ly[up] + gap / 2; ends$ly[dn] <- ends$ly[dn] - gap / 2 }
}

p <- ggplot(cv, aes(time, est, colour = group, fill = group)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_step(linewidth = 0.7) +
  geom_text(data = ends, aes(y = ly, label = sprintf("%.2f", est)), hjust = -0.15, size = 3, show.legend = FALSE) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = COL, name = NULL) + scale_fill_manual(values = COL, name = NULL) +
  scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 11.2), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Years from first stone", y = "Mean cumulative number of further stones",
       caption = paste(
         "Nelson-Aalen mean cumulative function, every further stone counted; 95% bands participant-clustered (log scale).",
         "Further stones count from 6 months after the first. Curves stop where fewer than 20 participants remain at risk.",
         "EAU high risk assessed at the first stone. Rate ratio = crude events per person-year, EAU high risk vs not, whole follow-up.",
         sep = "\n")) +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(size = 8.5, lineheight = 1.05), panel.grid.minor = element_blank(),
        plot.caption = element_text(hjust = 0, size = 7.5, colour = "grey30"))

w <- 11; h <- 4.6
grDevices::pdf(file.path(OUT, "figS_eau_mcf_definitions.pdf"), width = w, height = h); print(p); invisible(dev.off())
if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(file.path(OUT, "figS_eau_mcf_definitions.png"), width = w, height = h, units = "in", res = 200)
} else grDevices::png(file.path(OUT, "figS_eau_mcf_definitions.png"), width = w, height = h, units = "in", res = 200, type = "quartz")
print(p); invisible(dev.off())
print(sm[, c("panel", "group", "participants", "events", "person_years", "rate_per_100py", "mcf_2y", "mcf_5y", "mcf_10y")], row.names = FALSE)
