# Joint (mutually conditional) effects of rs4846607 (stone/calcium signal) and the manganese lead in each
# trait, from marginal summary statistics + LD (1000G EUR, or UK Biobank with LD_SOURCE=ukb), per ALT allele. The manganese lead is
# rs6541114 where the outcome has it, otherwise the strongest manganese variant present in both the
# outcome and the manganese GWAS (rs6541114 is missing from UKB, FinnGen, the meta and the EUR SPARE file).
# Also a 'conditional Wald ratio': joint stone effect / joint manganese effect of the manganese variant,
# i.e. the manganese-instrument estimate with the rs4846607 haplotype held fixed.
# Inputs (DIR_SLC): data_ours/ region files, data_public/{kg_eur_region.gt.tsv,manganese.region.std.tsv,GCST90468065.region.tsv},
# data_public/ukb_ld/ with LD_SOURCE=ukb.
# Output: DIR_SLC/results/slc30a10_joint_two_signals[_ukb].csv. Run from this folder: [LD_SOURCE=ukb] Rscript 11_joint_two_signals.R
source("../config_local.R"); CODE_DIR <- getwd(); setwd(DIR_SLC)
suppressPackageStartupMessages(library(data.table))
key <- function(bp, a, b) paste(bp, pmin(a, b), pmax(a, b), sep = ":")
KL <- key(219919846, "G", "A")
kg <- fread("data_public/kg_eur_region.gt.tsv", header = FALSE, sep = "\t")
kg[, key := key(V1, V2, V3)]; kg <- kg[!key %in% key[duplicated(key)]]
mnall <- fread("data_public/manganese.region.std.tsv")[, .(key = key(bp, ea, oa), p, z = beta / se)][order(p)]
rd <- list(
  manganese = function() { d <- fread("data_public/manganese.region.std.tsv"); d[, .(key = key(bp, ea, oa), ea, beta, se)] },
  calcium = function() { d <- fread("data_public/GCST90468065.region.tsv"); d[, .(key = key(base_pair_location, effect_allele, other_allele), ea = effect_allele, beta, se = standard_error)] },
  occ_meta = function() { d <- fread("data_ours/meta_occ_xaou_ivw_ldsc.region.tsv"); d[, .(key = key(POS, EA, NEA), ea = EA, beta = BETA, se = SE)] },
  occ_mvp = function() { d <- fread("data_ours/occ_mvp_eur.region.tsv"); d[, .(key = key(POSITION, EA, NEA), ea = EA, beta = BETA, se = SE)] },
  occ_ukb = function() { d <- fread("data_ours/occ_ukb_wgs_eur.region.tsv"); d[, .(key = key(POSITION, EA, NEA), ea = EA, beta = BETA, se = SE)] },
  occ_finngen = function() { d <- fread("data_ours/occ_finngen_r12.region.tsv"); d[, .(key = key(POSITION, EA, NEA), ea = EA, beta = BETA, se = SE)] },
  rec_pooled = function() { d <- fread("data_ours/aou_spare_pooled_export.region.tsv"); d[, .(key = key(position, ref, alt), ea = alt, beta, se)] },
  rec_eur = function() { d <- fread("data_ours/aou_spare_EUR.region.tsv"); d[, .(key = key(BP, A1, A2), ea = A1, beta = -log_HR_approx, se = log_HR_approx_SE)] })
mnd <- rd$manganese()
LD_SOURCE <- Sys.getenv("LD_SOURCE", "1000g")    # "ukb": PolyFun UKB LD (05_prep_ukb_ld_polyfun.py)
if (LD_SOURCE == "ukb") {
  pv <- fread("data_public/ukb_ld/ukb_ld_slc30a10_region.pvar", skip = "#CHROM"); setnames(pv, 1:5, c("chr", "bp", "id", "ref", "alt"))
  UM <- matrix(readBin("data_public/ukb_ld/ukb_ld_slc30a10_region.ld.bin", "numeric", n = nrow(pv)^2, size = 4), nrow(pv), nrow(pv))
  utab <- pv[, .(key = key(bp, ref, alt), alt)]
}
res <- rbindlist(lapply(names(rd), function(t) {
  d0 <- rd[[t]]()
  pool <- if (LD_SOURCE == "ukb") utab$key else kg$key
  mk <- mnall[key %in% d0$key & key %in% pool & key != KL & abs(z) > 15][1, key]   # Mn lead available in this outcome
  K <- c(rs4846607 = KL, mn_lead = mk)
  if (LD_SOURCE == "ukb") {
    i <- match(K, utab$key); ref <- utab[i, .(key, alt)]; Rm <- UM[i, i]
  } else {
    ref <- kg[match(K, key), .(key, alt = V3)]
    dos <- t(apply(as.matrix(kg[match(K, key), 4:(ncol(kg) - 1)]), 1, function(g) as.integer(substr(g, 1, 1)) + as.integer(substr(g, 3, 3))))
    Rm <- cor(t(dos))
  }
  Ri <- solve(Rm)
  J <- function(d) { d <- merge(ref, d, by = "key")[match(ref$key, key)]; b <- ifelse(d$ea == d$alt, d$beta, -d$beta)
    z <- b / d$se; list(b = b, se = d$se, bj = d$se * as.vector(Ri %*% z), sej = d$se * sqrt(diag(Ri))) }
  y <- J(d0); x <- J(mnd); if (anyNA(y$b)) return(NULL)
  th <- y$bj[2] / x$bj[2]; se_th <- sqrt(y$sej[2]^2 / x$bj[2]^2 + y$bj[2]^2 * x$sej[2]^2 / x$bj[2]^4)
  data.table(trait = t, variant = c("rs4846607", sub(":.*", "", mk)), alt = ref$alt, r = Rm[1, 2], marg_z = y$b / y$se,
             joint_beta = y$bj, joint_se = y$sej, joint_z = y$bj / y$sej, joint_p = 2 * pnorm(-abs(y$bj / y$sej)),
             mn_joint_z = x$bj / x$sej,
             cond_wald_ratio = c(NA, exp(th)), cond_wald_lo = c(NA, exp(th - 1.96 * se_th)), cond_wald_hi = c(NA, exp(th + 1.96 * se_th)),
             cond_wald_p = c(NA, 2 * pnorm(-abs(th / se_th))))
}))
fwrite(res, sprintf("results/slc30a10_joint_two_signals%s.csv", if (LD_SOURCE == "ukb") "_ukb" else ""))
print(res[, .(trait, variant, alt, r = round(r, 2), marg_z = round(marg_z, 2), joint_z = round(joint_z, 2), joint_p = signif(joint_p, 2),
              mn_joint_z = round(mn_joint_z, 1), cond_ratio = round(cond_wald_ratio, 3), lo = round(cond_wald_lo, 3), hi = round(cond_wald_hi, 3), p = signif(cond_wald_p, 2))])
