# =============================================================================
# HyPrColoc helpers shared by the locus follow-ups (UMOD, SLC30A10). Sourced by umod/10_umod_hyprcoloc.R and
# slc30a10/15_hyprcoloc_slc30a10.R; nothing runs on its own.
# -----------------------------------------------------------------------------
# HyPrColoc (Foley et al., Nat Commun 2021; R package jrs95/hyprcoloc 0.0.2) asks whether MANY
# traits share one causal variant in a region, and clusters them when they do. Like coloc.abf it
# assumes one causal variant per trait, so at a multi-signal locus it is a sensitivity analysis of
# coloc.abf, not a replacement for coloc.susie.
#
# Installation: the GitHub source (jrs95/hyprcoloc 0.0.2) does not compile against current RcppEigen because
# a double is used as a matrix index in src/align2.cpp and src/regional2.cpp. The patched build casts those
# 11 indices to int and changes nothing else; it reproduces the package example (T1-T5 at rs11591147, PP 1.00).
#
# Settings:
#   primary      package defaults: prior.1 = 1e-4, prior.c = 0.02, regional and alignment thresholds 0.5
#   coloc-match  prior.12 = 1e-5, the p12 used for coloc.abf
#   grid         prior.c in {0.1, 0.05, 0.02, 0.01, 0.005} x thresholds in {0.5, 0.6, 0.7, 0.8, 0.9}
#                (regional = alignment); for every pair of traits, the share of the 25 settings in
#                which the two fall in the same cluster (Foley et al.'s stability check)
# Traits are treated as independent (identity trait correlation); no LD matrix is needed under one
# causal variant per trait. Effects are aligned to the alphabetically later allele of each variant.
# Variants: present in every trait of the set, within the window, MAF >= 0.005 (reference frequency).
# =============================================================================
suppressMessages({ library(data.table); library(hyprcoloc) })

# d: data.table with key (bp:a1:a2, alleles sorted), bp, ea, beta (per ea), se
hc_align <- function(d) {
  al <- tstrsplit(d$key, ":", fixed = TRUE)
  d <- copy(d)[, aligned := al[[3]]]                     # alphabetically later allele
  d[, beta_al := ifelse(ea == aligned, beta, -beta)]
  d[]
}

# traits: named list of data.tables (hc_align'd); binary: named logical; maf_ref: data.table(key, maf)
hc_matrix <- function(traits, maf_ref = NULL, min_maf = 0.005) {
  keys <- Reduce(intersect, lapply(traits, `[[`, "key"))
  if (!is.null(maf_ref)) keys <- intersect(keys, maf_ref[is.finite(maf) & maf >= min_maf, key])
  keys <- sort(keys)
  B <- sapply(traits, function(d) d$beta_al[match(keys, d$key)])
  S <- sapply(traits, function(d) d$se[match(keys, d$key)])
  ok <- rowSums(is.finite(B) & is.finite(S) & S > 0) == ncol(B)
  B <- B[ok, , drop = FALSE]; S <- S[ok, , drop = FALSE]
  rownames(B) <- rownames(S) <- keys[ok]
  list(B = B, S = S)
}

.hc_run <- function(M, binary, ...) {
  suppressWarnings(suppressMessages(
    hyprcoloc(M$B, M$S, binary.outcomes = as.integer(binary[colnames(M$B)]), trait.names = colnames(M$B),
              snp.id = rownames(M$B), ...)))
}

# one trait set: primary + coloc-match clusters, with the posterior explained by the lead variant
hc_clusters <- function(M, binary, lead_key, set_name) {
  runs <- list(primary = list(prior.1 = 1e-4, prior.c = 0.02),
               `coloc-match (p12 = 1e-5)` = list(prior.1 = 1e-4, prior.12 = 1e-5))
  rbindlist(lapply(names(runs), function(nm) {
    r <- do.call(.hc_run, c(list(M = M, binary = binary, snpscores = TRUE), runs[[nm]]))
    res <- as.data.table(r$results)
    lead_pp <- vapply(seq_len(nrow(res)), function(i) {
      if (is.na(res$posterior_prob[i])) return(NA_real_)
      sc <- r$snpscores[[i]]; if (is.null(sc)) NA_real_ else unname(sc[lead_key])
    }, numeric(1))
    res[, .(trait_set = set_name, setting = nm, n_variants = nrow(M$B), cluster = iteration, traits,
            posterior_prob, regional_prob, candidate_snp, posterior_explained_by_snp,
            posterior_explained_by_lead = lead_pp, dropped_trait)]
  }), fill = TRUE)
}

# stability grid: share of settings in which each pair of traits clusters together
hc_grid <- function(M, binary, set_name,
                    prior_c = c(0.1, 0.05, 0.02, 0.01, 0.005), thr = c(0.5, 0.6, 0.7, 0.8, 0.9)) {
  tr <- colnames(M$B); n <- 0L
  co <- matrix(0, length(tr), length(tr), dimnames = list(tr, tr))
  for (pc in prior_c) for (t in thr) {
    r <- .hc_run(M, binary, prior.1 = 1e-4, prior.c = pc, reg.thresh = t, align.thresh = t)$results
    n <- n + 1L
    for (cl in r$traits[!is.na(r$posterior_prob)]) {
      m <- trimws(strsplit(cl, ",")[[1]]); co[m, m] <- co[m, m] + 1
    }
  }
  pr <- t(combn(tr, 2))
  data.table(trait_set = set_name, trait1 = pr[, 1], trait2 = pr[, 2], settings = n,
             share_clustered = co[pr] / n)
}

# two-trait check against coloc.abf at the same prior (prior.12 = p12). With two traits HyPrColoc's
# posterior is the analogue of PP.H4. Clustering is switched off and the thresholds set near zero so
# that the posterior is reported even when it is below the clustering thresholds.
hc_pair <- function(M, binary, t1, t2, set_name, p12 = 1e-5) {
  r <- .hc_run(list(B = M$B[, c(t1, t2)], S = M$S[, c(t1, t2)]), binary, prior.1 = 1e-4, prior.12 = p12,
               bb.alg = FALSE, reg.thresh = 0.01, align.thresh = 0.01)$results
  data.table(trait_set = set_name, trait1 = t1, trait2 = t2, n_variants = nrow(M$B), p12 = p12,
             hyprcoloc_regional = r$regional_prob[1], hyprcoloc_posterior = r$posterior_prob[1],
             hyprcoloc_candidate = r$candidate_snp[1])
}
