## run_prs_stone_interaction_ukb.R: does the polygenic score's effect change with stone number? PRS x stone-number
## interaction in the PWP gap-time + PRS model (pwp_gt_all_portable_prs_ag), UK Biobank, one definition per run.
## Rebuilds the model's training frame through the pipeline's loader (load_cell, then the recipe transform on the
## training split, as ml_15 pwp_report_for_cell) and fits:
##   M0 the published model (all covariates + strata(from_event_num), robust variance clustered on participant),
##      refitted and checked against the cached coefficients;
##   M1 M0 + PRS x (stone - 1), stone = starting stone capped at 4: linear trend in the PRS log-HR per stone (1 df);
##   M2 M0 + PRS x factor(stone): a PRS HR at each starting stone (3 df robust Wald test of heterogeneity).
## PRS per 1 SD of the training PRS. Participant-level frames stay in memory; writes prs_stone_interaction.csv
## and prs_stone_interaction_tests.csv to cfg$OUT_DIR (aggregate only).
##   ML_SIDE_CONFIG=config_icd_pair.R Rscript R/run_prs_stone_interaction_ukb.R   (from ukb/ml/; and config_original.R)
source("config.R")
if (nzchar(Sys.getenv("ML_SIDE_CONFIG"))) source(Sys.getenv("ML_SIDE_CONFIG"))
for (f in sprintf("R/ml_%02d_%s.R", 0:11,
                  c("utils","diet","biochemistry","genomics","outcomes","pmhx",
                    "merge","clean","preprocessing","modelling","validation","figures")))
  source(f)
source("R/ml_dr.R"); source("R/ml_04b_timing_censoring.R"); source("R/ml_25_primary.R")
source("R/ml_15_pwp_reporting.R")
load_ml_packages()
suppressMessages(library(survival))
cat("cache:", cfg$CACHE_DIR, "| outputs:", cfg$OUT_DIR, "\n")
rd <- function(f) data.table::fread(file.path(cfg$CACHE_DIR, f)) |> tibble::as_tibble() |>
  dplyr::mutate(participant_id = as.character(participant_id))
clean_df <- rd(if (file.exists(file.path(cfg$CACHE_DIR, "07b_clean_dr.csv"))) "07b_clean_dr.csv" else "07_clean.csv")
ag_df    <- rd("04_ag_intervals.csv")
registry <- readRDS(file.path(cfg$CACHE_DIR, "09_registry.rds"))

TAG  <- "pwp_gt_all_portable_prs_ag"
cell <- load_cell(registry[[TAG]], clean_df, ag_df)
m0c  <- cell$res$final_fit$model
d <- cell$recipe$transform(cell$res$recipe_state, cell$df[cell$splits$train_idx, , drop = FALSE], in_training = TRUE)
d$.gap  <- pmax(d$tstop - d$tstart, 1e-6)
d$stone <- pmin(as.integer(d$from_event_num), 4L)
stopifnot(nrow(d) == m0c$n, "PRS_cont" %in% names(d), "participant_id" %in% names(d))

## covariates exactly as the cached model
covs <- attr(terms(m0c), "term.labels")
covs <- covs[!grepl("^strata\\(", covs)]
sdp  <- sd(d$PRS_cont, na.rm = TRUE)
d$PRS_sd <- d$PRS_cont / sdp                          # per-SD scale for the interaction terms
covs_sd  <- sub("^PRS_cont$", "PRS_sd", covs)
rhs <- paste(covs_sd, collapse = " + ")
fit <- function(extra) coxph(as.formula(sprintf("Surv(.gap, event) ~ %s%s + strata(from_event_num) + cluster(participant_id)",
                                                rhs, extra)), data = d, ties = "breslow", robust = TRUE)
M0 <- fit("")
## check: the refit reproduces the published model (PRS rescaled, so compare the others)
oth <- setdiff(intersect(names(coef(M0)), names(coef(m0c))), "PRS_cont")
dmax <- max(abs(coef(M0)[oth] - coef(m0c)[oth]), na.rm = TRUE)
dprs <- abs(coef(M0)[["PRS_sd"]] - coef(m0c)[["PRS_cont"]] * sdp)
cat(sprintf("refit check: max |coef diff| (non-PRS) = %.2e; PRS per-SD diff = %.2e; n = %d, events = %d\n",
            dmax, dprs, M0$n, M0$nevent))
if (dmax > 1e-4 || dprs > 1e-4) stop("refit does not reproduce the cached model")

M1 <- fit(" + PRS_sd:I(stone - 1)")
d$stone_f <- factor(d$stone, 1:4, c("1st", "2nd", "3rd", "4th+"))
M2 <- fit(" + PRS_sd:stone_f")

rob_wald <- function(m, idx) {                      # robust Wald test on coefficient subset
  b <- coef(m)[idx]; V <- vcov(m)[idx, idx, drop = FALSE]
  ok <- is.finite(b); b <- b[ok]; V <- V[ok, ok, drop = FALSE]
  W <- as.numeric(t(b) %*% solve(V) %*% b); c(W = W, df = length(b), p = pchisq(W, length(b), lower.tail = FALSE))
}
nm1 <- grep("PRS_sd:", names(coef(M1)), value = TRUE)
nm2 <- grep("PRS_sd:stone_f", names(coef(M2)), value = TRUE)
## M2 includes the reference-level column as NA (aliased with the main effect); test the identifiable ones
nm2 <- nm2[is.finite(coef(M2)[nm2])]
t1 <- rob_wald(M1, nm1); t2 <- rob_wald(M2, nm2)

## PRS HR per SD at each starting stone (M2: main effect + interaction), robust CI
V2 <- vcov(M2); b2 <- coef(M2)
per <- lapply(levels(d$stone_f), function(l) {
  k <- c("PRS_sd", grep(sprintf("PRS_sd:stone_f%s$", gsub("\\+", "\\\\+", l)), names(b2), value = TRUE))
  k <- k[is.finite(b2[k])]
  est <- sum(b2[k]); se <- sqrt(sum(V2[k, k]))
  data.frame(stone = l, hr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
             p = 2 * pnorm(-abs(est / se)), events = sum(d$event[d$stone_f == l]),
             participants = length(unique(d$participant_id[d$stone_f == l])))
})
per <- do.call(rbind, per)
trend <- data.frame(term = "PRS x (stone - 1)", ratio_of_hr_per_stone = exp(coef(M1)[[nm1]]),
                    lo = exp(coef(M1)[[nm1]] - 1.96 * sqrt(vcov(M1)[nm1, nm1])),
                    hi = exp(coef(M1)[[nm1]] + 1.96 * sqrt(vcov(M1)[nm1, nm1])), p = t1[["p"]])
tests <- data.frame(model = c("M0 main effect", "M1 linear trend (1 df)", "M2 heterogeneity across stones"),
                    prs_hr_per_sd = c(exp(coef(M0)[["PRS_sd"]]), NA, NA),
                    lo = c(exp(confint(M0)["PRS_sd", 1]), trend$lo, NA),
                    hi = c(exp(confint(M0)["PRS_sd", 2]), trend$hi, NA),
                    ratio_per_stone = c(NA, trend$ratio_of_hr_per_stone, NA),
                    wald = c(NA, t1[["W"]], t2[["W"]]), df = c(NA, t1[["df"]], t2[["df"]]),
                    p = c(summary(M0)$coefficients["PRS_sd", "Pr(>|z|)"], t1[["p"]], t2[["p"]]),
                    n_intervals = M0$n, events = M0$nevent, set = basename(cfg$OUT_DIR))
per$set <- basename(cfg$OUT_DIR)
write.csv(per,   file.path(cfg$OUT_DIR, "prs_stone_interaction.csv"), row.names = FALSE)
write.csv(tests, file.path(cfg$OUT_DIR, "prs_stone_interaction_tests.csv"), row.names = FALSE)
print(per, digits = 3, row.names = FALSE); print(tests, digits = 3, row.names = FALSE)
