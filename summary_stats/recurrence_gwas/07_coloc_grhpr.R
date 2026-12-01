# =============================================================================
# 07_coloc_grhpr.R -- does the suggestive recurrence locus at ZCCHC7 (chr9, FUMA locus 11) share a causal variant
# with GRHPR expression?
# -----------------------------------------------------------------------------
# Recurrence: the Dudbridge-corrected pooled AoU SPARE scan (spare_pooled_ieb_dudbridge.txt.gz; the discovery scan)
# and, as a sensitivity, the uncorrected pooled scan (b_rec / se_rec in the same file). Log HR per A1, SPA-calibrated
# SE; GRCh38.
# eQTL: GRHPR (ENSG00000137106) gene-expression summary statistics from the eQTL Catalogue release 7 (GRCh38, full
# cis window), read by remote tabix query (only the region is fetched):
#   GTEx v8 liver, kidney cortex and whole blood; Lepik 2017 blood; TwinsUK blood; PhLiPS hepatocyte-like cells.
#   eQTLGen (blood) is not in the eQTL Catalogue and is not included here.
# Method: coloc.abf (single causal variant per trait; no LD matrix, so no SuSiE: there is no LD reference matching the
# pooled multi-ancestry AoU sample). Recurrence as type "cc" with beta / varbeta (prior SD 0.2 on the log-HR scale;
# s is not used when beta and varbeta are given -- a placeholder 0.5 is passed); eQTL as type "quant" with beta,
# varbeta, MAF and N. Priors p1 = p2 = 1e-4; p12 = 1e-5 (coloc default) and 5e-6 (Wallace 2020), plus the full p12
# sensitivity curve. Window: lead +/- 500 kb (GRCh38 chr9:36,633,409-37,633,409).
# Variants matched on GRCh38 position and the allele pair (orientation-free); eQTL beta re-signed to the recurrence A1.
# Outputs (aggregate results only): DIR_RECUR/coloc_grhpr/{coloc_grhpr_summary.csv, coloc_grhpr_lead_effects.csv,
#   coloc_grhpr_p12_sensitivity.csv, coloc_grhpr_top_eqtl_lookup.csv, coloc_grhpr_fuma_eqtl_direction.csv,
#   coloc_grhpr_regional.png}; the fetched public eQTL slices are cached in coloc_grhpr/eqtl_cache/.
# Run from this folder: Rscript 07_coloc_grhpr.R
# =============================================================================
suppressMessages({ library(data.table); library(coloc); library(Rsamtools); library(ggplot2) })
setDTthreads(8)
source("config_local.R"); setwd(DIR_RECUR)
OUTD <- "coloc_grhpr"; CACHE <- file.path(OUTD, "eqtl_cache"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
GENE <- "ENSG00000137106"; LEAD_RS <- "rs142623966"; LEAD_BP <- 37133409L; CHR <- 9L; W <- 500e3
LO <- LEAD_BP - W; HI <- LEAD_BP + W
FUMA_JOB <- FUMA_SPARE_S2G
DS <- data.table(
  id = c("QTD000266", "QTD000261", "QTD000356", "QTD000373", "QTD000549", "QTD000404"),
  qts = c("QTS000015", "QTS000015", "QTS000015", "QTS000019", "QTS000029", "QTS000030"),
  label = c("GTEx liver", "GTEx kidney cortex", "GTEx whole blood", "Lepik 2017 blood", "TwinsUK blood", "PhLiPS hepatocyte-like cells"))
# the study ids come from the catalogue's own path list (eQTL-Catalogue-resources/tabix/tabix_ftp_paths.tsv)
paths <- tryCatch(fread("https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv"),
                  error = function(e) NULL)
if (!is.null(paths)) {
  DS[, url := sub("^ftp://", "https://", paths$ftp_path[match(id, paths$dataset_id)])]
  DS[, n_samples := paths$sample_size[match(id, paths$dataset_id)]]
} else DS[, url := sprintf("https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/%s/%s/%s.all.tsv.gz", qts, id, id)]
stopifnot(all(!is.na(DS$url)))
EQ_COLS <- c("molecular_trait_id", "chromosome", "position", "ref", "alt", "variant", "ma_samples", "maf", "pvalue", "beta", "se",
             "type", "ac", "an", "r2", "molecular_trait_object_id", "gene_id", "median_tpm", "rsid")

# ---- 1. recurrence, the window ----
rec <- fread(cmd = sprintf("gzcat spare_pooled_ieb_dudbridge.txt.gz | awk -F'\\t' 'NR==1 || ($3==%d && $4>=%d && $4<=%d)'", CHR, LO, HI),
             select = c("SNP", "rsid", "CHR", "BP", "A1", "A2", "eaf", "N", "b_occ", "p_occ", "b_rec", "se_rec", "p_rec", "b_adj", "se_adj", "p_adj"))
rec[, key := paste(BP, pmin(A1, A2), pmax(A1, A2))]
rec <- rec[!duplicated(key) & is.finite(b_adj) & se_adj > 0]
stopifnot(rec[rsid == LEAD_RS, .N] == 1)
cat(sprintf("recurrence: %d variants in chr9:%d-%d; lead %s p_adj %.2g\n", nrow(rec), LO, HI, LEAD_RS, rec[rsid == LEAD_RS, p_adj]))

# ---- 2. eQTL slices (remote tabix, cached) ----
get_eq <- function(i) {
  f <- file.path(CACHE, sprintf("%s_%s_chr9_%d_%d.tsv.gz", DS$id[i], GENE, LO, HI))
  if (file.exists(f)) return(fread(f))
  owd <- setwd(CACHE); on.exit(setwd(owd))                  # Rsamtools saves the .tbi in the working directory
  tf <- TabixFile(DS$url[i], index = paste0(DS$url[i], ".tbi"))
  x <- scanTabix(tf, param = GRanges(as.character(CHR), IRanges(LO, HI)))[[1]]
  setwd(owd)
  x <- grep(GENE, x, value = TRUE, fixed = TRUE)
  z <- if (length(x)) fread(text = paste(x, collapse = "\n"), header = FALSE, col.names = EQ_COLS, colClasses = list(character = c(4, 5, 19)))
       else data.table()
  if (nrow(z)) z <- z[gene_id == GENE & molecular_trait_id == GENE]
  fwrite(z, f); z
}
EQ <- lapply(seq_len(nrow(DS)), function(i) { z <- get_eq(i); cat(sprintf("%-30s %d GRHPR variants\n", DS$label[i], nrow(z))); z })
names(EQ) <- DS$id

# ---- 3. coloc per dataset ----
P12 <- c(default = 1e-5, wallace2020 = 5e-6)
run_one <- function(i, which = c("corrected", "uncorrected")) {
  which <- match.arg(which); e <- EQ[[i]]
  if (!nrow(e)) return(NULL)
  e <- e[is.finite(beta) & se > 0 & maf > 0][, key := paste(position, pmin(ref, alt), pmax(ref, alt))][!duplicated(key)]
  m <- merge(rec, e[, .(key, ref, alt, maf, e_beta = beta, e_se = se, e_p = pvalue, an)], by = "key")
  if (nrow(m) < 50) return(NULL)
  m[, e_beta_a1 := fifelse(alt == A1, e_beta, -e_beta)]          # eQTL effect of the recurrence A1
  stopifnot(all(m$alt == m$A1 | m$alt == m$A2))
  b <- if (which == "corrected") m$b_adj else m$b_rec; s <- if (which == "corrected") m$se_adj else m$se_rec
  d1 <- list(snp = m$key, beta = b, varbeta = s^2, type = "cc", s = 0.5, N = 14906L)
  d2 <- list(snp = m$key, beta = m$e_beta_a1, varbeta = m$e_se^2, type = "quant", MAF = m$maf, N = max(m$an) / 2)
  res <- lapply(names(P12), function(k) {
    r <- suppressMessages(coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = P12[[k]]))
    top <- as.data.table(r$results)[order(-SNP.PP.H4)][1]
    data.table(dataset = DS$label[i], dataset_id = DS$id[i], recurrence = which, p12 = P12[[k]], prior = k, n_variants = nrow(m),
               eqtl_n = max(m$an) / 2, min_eqtl_p = min(m$e_p), min_rec_p = min(if (which == "corrected") m$p_adj else m$p_rec),
               PP.H0 = r$summary[["PP.H0.abf"]], PP.H1 = r$summary[["PP.H1.abf"]], PP.H2 = r$summary[["PP.H2.abf"]],
               PP.H3 = r$summary[["PP.H3.abf"]], PP.H4 = r$summary[["PP.H4.abf"]],
               top_snp_H4 = m$rsid[match(top$snp, m$key)], top_snp_PP = top$SNP.PP.H4) })
  sens <- if (which == "corrected") {
    r <- suppressMessages(coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5))
    g <- 10^seq(-8, -4, by = 0.25)
    rbindlist(lapply(g, function(p12) { pp <- coloc:::combine.abf(r$results$lABF.df1, r$results$lABF.df2, 1e-4, 1e-4, p12, quiet = TRUE)
      data.table(dataset = DS$label[i], p12 = p12, PP.H3 = pp[["PP.H3.abf"]], PP.H4 = pp[["PP.H4.abf"]]) }))
  }
  lead <- m[rsid == LEAD_RS, .(dataset = DS$label[i], rsid, A1, A2, b_adj, p_adj, eqtl_beta_A1 = e_beta_a1, eqtl_se = e_se, eqtl_p = e_p)]
  list(summary = rbindlist(res), sens = sens, lead = lead,
       regional = m[, .(dataset = DS$label[i], BP, rsid, rec_p = if (which == "corrected") p_adj else p_rec, eqtl_p = e_p)])
}
R1 <- lapply(seq_len(nrow(DS)), run_one, which = "corrected")
R2 <- lapply(seq_len(nrow(DS)), run_one, which = "uncorrected")
SUM <- rbind(rbindlist(lapply(R1, `[[`, "summary")), rbindlist(lapply(R2, `[[`, "summary")))
fwrite(SUM, file.path(OUTD, "coloc_grhpr_summary.csv"))
fwrite(rbindlist(lapply(R1, `[[`, "sens")), file.path(OUTD, "coloc_grhpr_p12_sensitivity.csv"))
LEAD <- rbindlist(lapply(R1, `[[`, "lead"))
fwrite(LEAD, file.path(OUTD, "coloc_grhpr_lead_effects.csv"))
print(SUM[prior == "default", .(dataset, recurrence, n_variants, min_eqtl_p = signif(min_eqtl_p, 2), PP.H3 = round(PP.H3, 3),
                                PP.H4 = round(PP.H4, 3), top_snp_H4, top_snp_PP = round(top_snp_PP, 2))])
print(LEAD[, .(dataset, A1, A2, HR_A1 = round(exp(b_adj), 3), eqtl_beta_A1 = round(eqtl_beta_A1, 3), eqtl_p = signif(eqtl_p, 2))])

# ---- 3b. each dataset's strongest GRHPR eQTL, looked up in recurrence and occurrence ----
# A strong expression instrument with no recurrence association argues against GRHPR expression (in that tissue)
# acting on recurrence. eQTL effect re-signed to the recurrence A1; occurrence = primary IVW + LDSC (b_occ of A1).
TOP <- rbindlist(lapply(seq_len(nrow(DS)), function(i) {
  e <- EQ[[i]]; if (!nrow(e)) return(NULL)
  e <- e[is.finite(pvalue)][order(pvalue)][1][, key := paste(position, pmin(ref, alt), pmax(ref, alt))]
  r <- rec[key == e$key]
  data.table(dataset = DS$label[i], top_eqtl = e$rsid, BP = e$position, eqtl_maf = e$maf, eqtl_p = e$pvalue,
             in_recurrence = nrow(r) == 1,
             eqtl_beta_A1 = if (nrow(r)) fifelse(e$alt == r$A1, e$beta, -e$beta) else NA_real_,
             A1 = if (nrow(r)) r$A1 else NA_character_, rec_logHR_A1 = if (nrow(r)) r$b_adj else NA_real_,
             rec_se = if (nrow(r)) r$se_adj else NA_real_, rec_p = if (nrow(r)) r$p_adj else NA_real_,
             occ_logOR_A1 = if (nrow(r)) r$b_occ else NA_real_, occ_p = if (nrow(r)) r$p_occ else NA_real_) }))
fwrite(TOP, file.path(OUTD, "coloc_grhpr_top_eqtl_lookup.csv"))
print(TOP)

# ---- 4. FUMA's GRHPR eQTLs (eQTLGen, BIOS): LD with the lead and direction ----
fe <- fread(file.path(FUMA_JOB, "eqtl.txt"))[symbol == "GRHPR"]
fs <- fread(file.path(FUMA_JOB, "snps.txt"))[GenomicLocus == 11]
fe <- merge(fe, fs[, .(uniqID, rsID, r2, non_effect_allele, effect_allele, gwasP, beta)], by = "uniqID", all.x = TRUE)
# FUMA's beta is the recurrence (corrected) log HR of effect_allele; signed_stats is the eQTL z of testedAllele
fe[, rec_beta_tested := fifelse(testedAllele == effect_allele, beta, -beta)]
fe[, risk_allele_lowers_GRHPR := sign(rec_beta_tested) != sign(signed_stats)]
FE <- fe[, .(db, rsID, pos_hg19 = pos, r2_with_lead = r2, tested_allele = testedAllele, eqtl_z = signed_stats, eqtl_p = p,
             recurrence_p = gwasP, recurrence_logHR_tested = rec_beta_tested, risk_allele_lowers_GRHPR)][order(eqtl_p)]
fwrite(FE, file.path(OUTD, "coloc_grhpr_fuma_eqtl_direction.csv"))
print(FE)

# ---- 5. regional plot: recurrence and each eQTL, -log10 p ----
RG <- rbindlist(lapply(R1, `[[`, "regional"))
REC1 <- unique(RG[, .(BP, rsid, p = rec_p)])[, track := "Recurrence (Dudbridge-corrected SPARE, AoU)"]
EQ1 <- RG[, .(BP, rsid, p = eqtl_p, track = paste0("GRHPR eQTL: ", dataset))]
PL <- rbind(REC1, EQ1)[, track := factor(track, levels = c(REC1$track[1], paste0("GRHPR eQTL: ", DS$label)))]
PL[, lead := rsid == LEAD_RS]
g <- ggplot(PL, aes(BP / 1e6, -log10(p))) + geom_point(size = 0.6, colour = "grey45") +
  geom_point(data = PL[lead == TRUE], colour = "#C0392B", size = 2) +
  geom_vline(xintercept = c(37422666, 37436990) / 1e6, linetype = "dotted", colour = "#2E86C1") +
  facet_wrap(~ track, ncol = 1, scales = "free_y", strip.position = "top") +
  labs(x = "chr9 position (Mb, GRCh38)", y = expression(-log[10](p)),
       caption = sprintf("Red: %s (recurrence lead). Dotted: GRHPR gene body.", LEAD_RS)) +
  theme_bw(base_size = 9) + theme(strip.background = element_rect(fill = "grey95"), panel.grid.minor = element_blank())
ggsave(file.path(OUTD, "coloc_grhpr_regional.png"), g, width = 7, height = 1.5 + 1.3 * nlevels(PL$track), dpi = 200)
print(warnings()); cat("done\n")
