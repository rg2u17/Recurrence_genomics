# HyPrColoc (multi-trait colocalisation) in the SLC30A10 region, rs4846607 +/- 250 kb (GRCh38).
# Sensitivity analysis of coloc.abf (08_coloc_abf_slc30a10.R); settings in ../shared/hyprcoloc_helpers.R.
# Trait sets:
#   main    recurrence (AoU pooled SPARE), occurrence (leave-AoU-out meta), serum calcium, blood manganese
#   cohorts recurrence (AoU EUR SPARE), occurrence UKB WGS EUR, MVP EUR, FinnGen R12, serum calcium, manganese
# MAF reference: UKB WGS EUR occurrence frequencies.
# Two-trait checks: every pair in each set with HyPrColoc at the coloc.abf prior (p12 = 1e-5), beside coloc.abf.
# Inputs (DIR_SLC): data_ours/ region files, data_public/GCST90468065.region.tsv, data_public/manganese.region.std.tsv.
# Outputs: DIR_SLC/results/slc30a10_hyprcoloc.csv, slc30a10_hyprcoloc_grid.csv, slc30a10_hyprcoloc_pairs.csv
# Run from this folder: Rscript 15_hyprcoloc_slc30a10.R
source("../config_local.R"); CODE_DIR <- getwd(); setwd(DIR_SLC)
source(file.path(CODE_DIR, "..", "shared", "hyprcoloc_helpers.R"))
LEAD <- 219919846L; WIN <- 250000L
key <- function(bp, a, b) paste(bp, pmin(a, b), pmax(a, b), sep = ":")
inwin <- function(d) unique(d[is.finite(beta) & is.finite(se) & se > 0 & abs(bp - LEAD) <= WIN], by = "key")
rd_occ <- function(f) { d <- fread(f); inwin(d[, .(key = key(POSITION, EA, NEA), bp = POSITION, ea = EA, beta = BETA, se = SE,
                                                    maf = pmin(EAF, 1 - EAF))]) }
TR <- list(
  rec_pooled  = { d <- fread("data_ours/aou_spare_pooled_export.region.tsv")          # effects on ALT
                  inwin(d[, .(key = key(position, ref, alt), bp = position, ea = alt, beta, se)]) },
  rec_eur     = { d <- fread("data_ours/aou_spare_EUR.region.tsv")                     # log_HR_approx refers to A2
                  inwin(d[, .(key = key(BP, A1, A2), bp = BP, ea = A1, beta = -log_HR_approx, se = log_HR_approx_SE)]) },
  occ_meta    = { d <- fread("data_ours/meta_occ_xaou_ivw_ldsc.region.tsv")
                  inwin(d[, .(key = key(POS, EA, NEA), bp = POS, ea = EA, beta = BETA, se = SE)]) },
  occ_ukb     = rd_occ("data_ours/occ_ukb_wgs_eur.region.tsv"),
  occ_mvp     = rd_occ("data_ours/occ_mvp_eur.region.tsv"),
  occ_finngen = rd_occ("data_ours/occ_finngen_r12.region.tsv"),
  calcium     = { d <- fread("data_public/GCST90468065.region.tsv")
                  inwin(d[, .(key = key(base_pair_location, effect_allele, other_allele), bp = base_pair_location,
                              ea = effect_allele, beta, se = standard_error)]) },
  manganese   = { d <- fread("data_public/manganese.region.std.tsv")
                  inwin(d[, .(key = key(bp, ea, oa), bp, ea, beta, se)]) })
TR <- lapply(TR, hc_align)
BIN <- c(rec_pooled = TRUE, rec_eur = TRUE, occ_meta = TRUE, occ_ukb = TRUE, occ_mvp = TRUE, occ_finngen = TRUE,
         calcium = FALSE, manganese = FALSE)
SETS <- list(main = c("rec_pooled", "occ_meta", "calcium", "manganese"),
             cohorts = c("rec_eur", "occ_ukb", "occ_mvp", "occ_finngen", "calcium", "manganese"))
maf_ref <- TR$occ_ukb[, .(key, maf)]
lead_key <- TR$occ_ukb[bp == LEAD, key][1]

cl <- list(); gr <- list(); pp <- list()
for (s in names(SETS)) {
  M <- hc_matrix(TR[SETS[[s]]], maf_ref)
  cat(sprintf("\n[%s] %d variants; lead %s %s\n", s, nrow(M$B), lead_key, if (lead_key %in% rownames(M$B)) "present" else "ABSENT"))
  cl[[s]] <- hc_clusters(M, BIN, lead_key, s)
  gr[[s]] <- hc_grid(M, BIN, s)
  pr <- combn(SETS[[s]], 2, simplify = FALSE)          # every pair, as coloc.abf (same-type stone pairs skipped there)
  pp[[s]] <- rbindlist(lapply(pr, function(p) hc_pair(M, BIN, p[1], p[2], s)))
}
cl <- rbindlist(cl, fill = TRUE); gr <- rbindlist(gr); pp <- rbindlist(pp)
abf <- fread("results/slc30a10_coloc_abf.csv")[p12 == 1e-5, .(trait1, trait2, coloc_abf_H4 = H4, coloc_abf_nsnps = nsnps)]
abf <- rbind(abf, abf[, .(trait1 = trait2, trait2 = trait1, coloc_abf_H4, coloc_abf_nsnps)])
pp <- merge(pp, abf, by = c("trait1", "trait2"), all.x = TRUE, sort = FALSE)
fwrite(cl, "results/slc30a10_hyprcoloc.csv"); fwrite(gr, "results/slc30a10_hyprcoloc_grid.csv")
fwrite(pp, "results/slc30a10_hyprcoloc_pairs.csv")
print(pp[, .(trait_set, trait1, trait2, hc = round(hyprcoloc_posterior, 3), abf_H4 = round(coloc_abf_H4, 3), n_variants, abf_nsnps = coloc_abf_nsnps)])
print(cl[, .(trait_set, setting, n_variants, cluster, traits, PP = round(posterior_prob, 3), regional = round(regional_prob, 3),
             candidate_snp, by_snp = round(posterior_explained_by_snp, 3), by_lead = round(posterior_explained_by_lead, 3), dropped_trait)])
print(gr[order(trait_set, -share_clustered)][, share_clustered := round(share_clustered, 2)][])
