# HyPrColoc (multi-trait colocalisation) in the UMOD region, rs77924615 +/- 250 kb (GRCh38).
# Sensitivity analysis of coloc.abf (06_umod_mr_coloc.R and the Rmd); settings in ../shared/hyprcoloc_helpers.R.
# Trait sets:
#   main     recurrence (AoU EUR SPARE), occurrence UKB WGS EUR, MVP EUR, FinnGen R12, urinary uromodulin (the
#            primary exposure; Joseph 2022), eGFR
#   extended recurrence (AoU pooled SPARE) in place of EUR, plus circulating uromodulin (plasma, UK Biobank Olink;
#            serum, antibody and aptamer assays)
# AoU occurrence is left out: its cases are largely the recurrence cohort (as for coloc.abf).
# Two-trait checks repeat coloc.abf pairs with HyPrColoc at the same prior (p12 = 1e-5).
# MAF reference: UKB WGS EUR occurrence frequencies.
# Outputs: results/umod_hyprcoloc.csv, results/umod_hyprcoloc_grid.csv, results/umod_hyprcoloc_pairs.csv
# Reads results/umod_coloc.csv written by the Rmd. Run from this folder:  Rscript 10_umod_hyprcoloc.R
source("../config_local.R")
src <- readLines("06_umod_mr_coloc.R")              # readers + TRAITS list only (stop before the analyses);
eval(parse(text = src[1:(grep("^# ---- lead variants", src) - 1)]))   # this also sets CODE_DIR and setwd(DIR_UMOD)
source(file.path(CODE_DIR, "..", "shared", "hyprcoloc_helpers.R"))
LO <- 20131010L; HI <- 20631010L

pooled <- fread("data_ours/aou_spare_pooled_export.region.tsv")    # effects on ALT
TRAITS$uumod <- list(d = rd_pub("joseph2022_uumod", 29315), type = "quant", label = "Urine uromodulin (Joseph 2022)")
TRAITS$rec_aou_pooled <- list(d = pooled[, .(key = key(position, ref, alt), bp = position, ea = alt, beta, se, eaf, N)],
                              type = "cc", label = "Recurrence, AoU pooled (SPARE)")
TR <- lapply(TRAITS, function(t) {
  d <- t$d[is.finite(beta) & is.finite(se) & se > 0 & bp >= LO & bp <= HI]
  hc_align(d[!duplicated(key) & !key %in% key[duplicated(key)]])
})
BIN <- vapply(TRAITS, function(t) t$type == "cc", logical(1))
SETS <- list(main = c("rec_aou_eur", "occ_ukb_wgs", "occ_mvp_eur", "occ_finngen", "uumod", "egfr"),
             extended = c("rec_aou_pooled", "occ_ukb_wgs", "occ_mvp_eur", "occ_finngen", "uumod", "umod_plasma",
                          "umod_serum_ab", "umod_serum_apt", "egfr"))
SETS <- lapply(SETS, function(s) intersect(s, names(TR)))
maf_ref <- TR$occ_ukb_wgs[, .(key, maf = pmin(eaf, 1 - eaf))]
lead_key <- key(LEAD_BP, "A", "G")
PAIRS <- list(c("rec_aou_eur", "occ_ukb_wgs"), c("rec_aou_eur", "occ_mvp_eur"), c("rec_aou_eur", "occ_finngen"),
              c("rec_aou_eur", "uumod"), c("rec_aou_eur", "egfr"), c("occ_ukb_wgs", "uumod"),
              c("occ_mvp_eur", "uumod"), c("occ_finngen", "uumod"), c("uumod", "egfr"))

cl <- list(); gr <- list(); pp <- list()
for (s in names(SETS)) {
  M <- hc_matrix(TR[SETS[[s]]], maf_ref)
  cat(sprintf("\n[%s] %d variants; lead %s\n", s, nrow(M$B), if (lead_key %in% rownames(M$B)) "present" else "ABSENT"))
  cl[[s]] <- hc_clusters(M, BIN, lead_key, s)
  gr[[s]] <- hc_grid(M, BIN, s)
  pr <- if (s == "main") PAIRS else
    list(c("rec_aou_pooled", "occ_ukb_wgs"), c("rec_aou_pooled", "uumod"), c("rec_aou_pooled", "umod_plasma"),
         c("occ_ukb_wgs", "umod_plasma"), c("occ_mvp_eur", "umod_plasma"), c("uumod", "umod_plasma"))
  pp[[s]] <- rbindlist(lapply(pr, function(p) hc_pair(M, BIN, p[1], p[2], s)))
}
cl <- rbindlist(cl, fill = TRUE); gr <- rbindlist(gr); pp <- rbindlist(pp)
lab <- vapply(TRAITS, `[[`, "", "label")
code_of <- c(setNames(names(lab), lab), `Circulating uromodulin (UK Biobank)` = "umod_plasma")   # label used in the Rmd's umod_coloc.csv
abf <- fread("results/umod_coloc.csv")[p12 == 1e-5, .(trait1 = code_of[trait1], trait2 = code_of[trait2],
                                                      coloc_abf_H4 = H4, coloc_abf_nsnps = nsnps)]
abf <- rbind(abf, abf[, .(trait1 = trait2, trait2 = trait1, coloc_abf_H4, coloc_abf_nsnps)])
pp <- merge(pp, abf, by = c("trait1", "trait2"), all.x = TRUE, sort = FALSE)
fwrite(cl, "results/umod_hyprcoloc.csv"); fwrite(gr, "results/umod_hyprcoloc_grid.csv"); fwrite(pp, "results/umod_hyprcoloc_pairs.csv")
print(cl[, .(trait_set, setting, n_variants, cluster, traits, PP = round(posterior_prob, 3), regional = round(regional_prob, 3),
             candidate_snp, by_snp = round(posterior_explained_by_snp, 3), by_lead = round(posterior_explained_by_lead, 3), dropped_trait)])
print(pp[, .(trait1, trait2, hc = round(hyprcoloc_posterior, 3), abf_H4 = round(coloc_abf_H4, 3), abf_nsnps = coloc_abf_nsnps, n_variants)])
print(gr[order(trait_set, -share_clustered)][share_clustered > 0][, share_clustered := round(share_clustered, 2)][])
