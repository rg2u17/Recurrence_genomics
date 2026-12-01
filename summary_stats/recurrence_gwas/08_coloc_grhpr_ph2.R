# =============================================================================
# 08_coloc_grhpr_ph2.R -- does the chr9 (ZCCHC7) recurrence locus act through GRHPR / primary hyperoxaluria type 2
# biology? Liver eQTL, PH2-metabolite colocalisation and kidney eQTL look-up
# -----------------------------------------------------------------------------
# 1. Liver: GRHPR (Entrez 9380) in the liver eQTL meta-analysis of Broadaway et al. 2024 (AJHG; PMID 39173627;
#    Zenodo 20433104, marginal summary statistics, 4 studies, N up to 1,183; hg19 -> GRCh38 by UCSC liftOver).
#    The Zenodo archive is a prepared input in coloc_grhpr/external/broadaway2024/. SKIP_LIVER=1 skips this part.
# 2. PH2 metabolites: GCKD paired plasma / urine metabolome GWAS (Schlosser et al. 2023 Nat Genet; ~5,000 European-
#    ancestry CKD patients; GWAS Catalog harmonised files, GRCh38, read by remote tabix query of the window only):
#      urine glycerate GCST90265260 (the PH2 hallmark: L-glycerate), plasma glycerate GCST90265259,
#      urine glycolate GCST90265298, urine oxalate GCST90265764, plasma oxalate GCST90265763.
#    Metabolon measures total glycerate (D + L), not the L-isomer specifically.
# 3. Positive control: rs4878690, the dominant GRHPR expression variant (blood, promoter) -- if it moves glycerate /
#    oxalate, the metabolites read out GRHPR activity in this sample and the test of the recurrence lead is meaningful.
# 4. Kidney: GRHPR eQTL variants of the Liu et al. 2022 kidney eQTL meta-analysis (significant pairs only) looked up
#    in the recurrence and occurrence scans.
# Recurrence: Dudbridge-corrected pooled AoU SPARE scan (as 08). coloc.abf with p1 = p2 = 1e-4, p12 = 1e-5 (and 5e-6).
# Outputs (aggregate results only): DIR_RECUR/coloc_grhpr/{ph2_coloc_summary.csv, ph2_lead_lookup.csv,
#   ph2_top_variant_per_trait.csv, ph2_regional.png, kidney_grhpr_eqtl_vs_recurrence.csv}; window slices cached in
#   coloc_grhpr/eqtl_cache/. Run from this folder: Rscript 08_coloc_grhpr_ph2.R
# =============================================================================
suppressMessages({ library(data.table); library(coloc); library(Rsamtools); library(ggplot2); library(rtracklayer) })
setDTthreads(8)
source("config_local.R"); setwd(DIR_RECUR)
OUTD <- "coloc_grhpr"; CACHE <- file.path(OUTD, "eqtl_cache"); EXT <- file.path(OUTD, "external")
LEAD_RS <- "rs142623966"; LEAD_BP <- 37133409L; CHR <- 9L; W <- 500e3; LO <- LEAD_BP - W; HI <- LEAD_BP + W
CTRL_RS <- "rs4878690"; PROXY_RS <- "rs12376809"   # proxy: r2 ~1.0 with the lead (1000G ALL, FUMA); the lead indel is missing from some files
P12 <- c(default = 1e-5, wallace2020 = 5e-6)

# ---- recurrence window ----
rec <- fread(cmd = sprintf("gzcat spare_pooled_ieb_dudbridge.txt.gz | awk -F'\\t' 'NR==1 || ($3==%d && $4>=%d && $4<=%d)'", CHR, LO, HI),
             select = c("rsid", "CHR", "BP", "A1", "A2", "eaf", "b_adj", "se_adj", "p_adj"))
rec[, key := paste(BP, pmin(A1, A2), pmax(A1, A2))]
rec <- rec[!duplicated(key) & is.finite(b_adj) & se_adj > 0]

# generic: merge a trait (BP GRCh38, ea, oa, beta, se, eaf, p, N) with the recurrence window and run coloc
run_coloc <- function(tr, label, type = "quant") {
  tr <- tr[is.finite(beta) & se > 0 & eaf > 0 & eaf < 1][, key := paste(BP, pmin(ea, oa), pmax(ea, oa))][!duplicated(key)]
  m <- merge(rec, tr[, .(key, ea, oa, t_beta = beta, t_se = se, t_eaf = eaf, t_p = p, t_N = N)], by = "key")
  if (nrow(m) < 50) { cat(label, ": only", nrow(m), "shared variants\n"); return(NULL) }
  m[, t_beta_A1 := fifelse(ea == A1, t_beta, -t_beta)]
  d1 <- list(snp = m$key, beta = m$b_adj, varbeta = m$se_adj^2, type = "cc", s = 0.5, N = 14906L)
  d2 <- list(snp = m$key, beta = m$t_beta_A1, varbeta = m$t_se^2, type = type, MAF = pmin(m$t_eaf, 1 - m$t_eaf), N = round(median(m$t_N)))
  res <- rbindlist(lapply(names(P12), function(k) {
    r <- suppressMessages(suppressWarnings(coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = P12[[k]])))
    top <- as.data.table(r$results)[order(-SNP.PP.H4)][1]
    data.table(trait = label, prior = k, p12 = P12[[k]], n_variants = nrow(m), trait_N = round(median(m$t_N)),
               min_trait_p = min(m$t_p), PP.H0 = r$summary[["PP.H0.abf"]], PP.H1 = r$summary[["PP.H1.abf"]],
               PP.H2 = r$summary[["PP.H2.abf"]], PP.H3 = r$summary[["PP.H3.abf"]], PP.H4 = r$summary[["PP.H4.abf"]],
               top_snp_H4 = m$rsid[match(top$snp, m$key)], top_snp_PP = top$SNP.PP.H4) }))
  look <- m[rsid %in% c(LEAD_RS, PROXY_RS, CTRL_RS), .(trait = label, rsid, A1, A2, rec_logHR_A1 = b_adj, rec_p = p_adj,
                                            trait_beta_A1 = t_beta_A1, trait_se = t_se, trait_p = t_p)]
  top_t <- m[which.min(t_p), .(trait = label, top_trait_variant = rsid, top_trait_BP = BP, top_trait_p = t_p, rec_p_at_top = p_adj)]
  list(res = res, look = look, top = top_t, regional = m[, .(trait = label, BP, rsid, rec_p = p_adj, trait_p = t_p)])
}

# ---- 1. liver eQTL meta (Broadaway 2024) ----
liver <- NULL
LIV_CACHE <- file.path(CACHE, "broadaway2024_liver_GRHPR_chr9_window_grch38.tsv.gz")
SKIP_LIVER <- nzchar(Sys.getenv("SKIP_LIVER"))
if (!SKIP_LIVER && !file.exists(LIV_CACHE)) {
  BD <- file.path(EXT, "broadaway2024")
  tgz <- file.path(BD, "Liver_eQTL_Meta_Marginal_20240530.tar.gz")
  stopifnot(file.exists(tgz))
  # the archive holds one file per chromosome (chr<N>_marginal_summary_results.tsv): extract chr9 only
  M9 <- "./chr9_marginal_summary_results.tsv"
  if (!file.exists(file.path(BD, M9))) {
    ent <- system2("tar", c("-tzf", shQuote(tgz)), stdout = TRUE)
    stopifnot(M9 %in% ent, !any(grepl("^/|\\.\\./", ent)))           # no absolute or parent paths in the archive
    system2("tar", c("-xzf", shQuote(tgz), "-C", shQuote(BD), M9))
  }
  fl <- list.files(BD, pattern = "\\.(txt|tsv)(\\.gz)?$", recursive = TRUE, full.names = TRUE)
  cat("liver meta files:", length(fl), "\n"); print(head(basename(fl)))
  # keep chr9 rows of GRHPR (Entrez 9380) only; one file or per-chromosome files
  f9 <- if (length(fl) > 1 && any(grepl("chr9[^0-9]|chr9$|_9[._]", basename(fl)))) fl[grepl("chr9[^0-9]|chr9$|_9[._]", basename(fl))] else fl
  rd <- function(f) {
    cmd <- if (grepl("\\.gz$", f)) sprintf("gzcat '%s'", f) else sprintf("cat '%s'", f)
    hdr <- names(fread(cmd = paste(cmd, "| head -2")))
    ic <- match("Entrez", hdr)
    z <- fread(cmd = sprintf("%s | awk -F'\\t' 'NR==1 || $%d==9380'", cmd, ic))
    z }
  lv <- rbindlist(lapply(f9, rd), fill = TRUE)
  stopifnot(nrow(lv) > 0)
  # hg19 -> GRCh38
  ch <- file.path(EXT, "hg19ToHg38.over.chain")
  if (!file.exists(ch)) { download.file("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz", paste0(ch, ".gz"), quiet = TRUE)
                          system2("gunzip", shQuote(paste0(ch, ".gz"))) }
  gr <- GRanges(paste0("chr", lv$CHR), IRanges(lv$POS, lv$POS))
  lo <- liftOver(gr, import.chain(ch))
  ok <- lengths(lo) == 1
  lv <- lv[ok][, BP := start(unlist(lo[ok]))]
  lv <- lv[BP >= LO & BP <= HI]
  fwrite(lv, LIV_CACHE)
}
if (!SKIP_LIVER) {
lv <- fread(LIV_CACHE)
liver <- run_coloc(lv[, .(BP, ea = EA, oa = NEA, beta = Beta, se = SE, eaf = EAF, p = PVAL, N)], "Liver GRHPR eQTL (Broadaway 2024 meta)")
}

# ---- 2. PH2 metabolites (GCKD, Schlosser 2023) ----
MET <- data.table(acc = c("GCST90265260", "GCST90265259", "GCST90265298", "GCST90265764", "GCST90265763"),
                  label = c("Urine glycerate", "Plasma glycerate", "Urine glycolate", "Urine oxalate", "Plasma oxalate"),
                  N = c(4907L, 4960L, 3446L, 4912L, 4960L))
get_met <- function(i) {
  f <- file.path(CACHE, sprintf("%s_chr9_%d_%d.tsv.gz", MET$acc[i], LO, HI))
  if (!file.exists(f)) {
    u <- sprintf("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90265001-GCST90266000/%s/harmonised/%s.h.tsv.gz", MET$acc[i], MET$acc[i])
    owd <- setwd(CACHE); on.exit(setwd(owd))
    x <- scanTabix(TabixFile(u, index = paste0(u, ".tbi")), param = GRanges(as.character(CHR), IRanges(LO, HI)))[[1]]
    setwd(owd)
    z <- fread(text = paste(x, collapse = "\n"), header = FALSE, colClasses = list(character = c(3, 4)),
               col.names = c("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
                             "effect_allele_frequency", "p_value", "variant_id", "marker_id", "hm_coordinate_conversion", "hm_code", "rsid"))
    fwrite(z, f)
  }
  z <- fread(f)
  z[, .(BP = base_pair_location, ea = effect_allele, oa = other_allele, beta, se = standard_error, eaf = effect_allele_frequency,
        p = p_value, N = MET$N[i])]
}
mets <- lapply(seq_len(nrow(MET)), function(i) run_coloc(get_met(i), MET$label[i]))

# ---- 3. outputs ----
ALL <- c(list(liver), mets); ALL <- ALL[!vapply(ALL, is.null, TRUE)]
SUM <- rbindlist(lapply(ALL, `[[`, "res")); LOOK <- rbindlist(lapply(ALL, `[[`, "look")); TOP <- rbindlist(lapply(ALL, `[[`, "top"))
fwrite(SUM, file.path(OUTD, "ph2_coloc_summary.csv")); fwrite(LOOK, file.path(OUTD, "ph2_lead_lookup.csv"))
fwrite(TOP, file.path(OUTD, "ph2_top_variant_per_trait.csv"))
options(width = 200)
print(SUM[prior == "default", .(trait, n_variants, trait_N, min_trait_p = signif(min_trait_p, 2), H1 = round(PP.H1, 3), H2 = round(PP.H2, 3),
                                H3 = round(PP.H3, 3), H4 = round(PP.H4, 3), top_snp_H4)])
print(LOOK[, .(trait, rsid, A1, rec_HR = round(exp(rec_logHR_A1), 3), rec_p = signif(rec_p, 2), trait_beta_A1 = round(trait_beta_A1, 4),
               trait_p = signif(trait_p, 2))])
print(TOP)

RG <- rbindlist(lapply(ALL, `[[`, "regional"))
REC1 <- unique(RG[, .(BP, rsid, p = rec_p)])[, track := "Recurrence (Dudbridge-corrected SPARE, AoU)"]
TR <- RG[, .(BP, rsid, p = trait_p, track = trait)]
PL <- rbind(REC1, TR)[, track := factor(track, levels = c(REC1$track[1], unique(TR$track)))]
g <- ggplot(PL, aes(BP / 1e6, -log10(p))) + geom_point(size = 0.6, colour = "grey45") +
  geom_point(data = PL[rsid == LEAD_RS], colour = "#C0392B", size = 2) +
  geom_point(data = PL[rsid == CTRL_RS], colour = "#2E86C1", size = 2, shape = 17) +
  geom_vline(xintercept = c(37422666, 37436990) / 1e6, linetype = "dotted", colour = "#2E86C1") +
  facet_wrap(~ track, ncol = 1, scales = "free_y") +
  labs(x = "chr9 position (Mb, GRCh38)", y = expression(-log[10](p)),
       caption = sprintf("Red: %s (recurrence lead). Blue triangle: %s (main GRHPR expression variant). Dotted: GRHPR.", LEAD_RS, CTRL_RS)) +
  theme_bw(base_size = 9) + theme(strip.background = element_rect(fill = "grey95"), panel.grid.minor = element_blank())
ggsave(file.path(OUTD, "ph2_regional.png"), g, width = 7, height = 1.5 + 1.3 * nlevels(PL$track), dpi = 200)
cat("done\n")

# ---- 4. kidney ----
# (a) Liu et al. 2022 Nat Genet kidney eQTL meta-analysis (Sheng 2021, Ko 2017, GTEx v8, NephQTL; n = 686; figshare
#     file 33957947, shared with the UMOD follow-up). Only significant pairs (q < 0.01) are released, so no coloc:
#     the GRHPR eQTL variants are looked up in the recurrence scan, with direction (allele lowering kidney GRHPR).
# (b) NephQTL2 (Han et al. 2023 Nat Commun; NEPTUNE biopsies, tubulointerstitium and glomerulus) is not downloadable
#     as full summary statistics; the lead proxy look-up from the KPN portal is reference/nephqtl2_portal_grhpr_locus.csv.
LIU <- file.path(DIR_UMOD, "data_public", "Kidney_eQTL_Meta_S686_Significant.q0.01.txt.gz")
kq <- fread(cmd = sprintf("gzcat '%s' | awk -F'\\t' 'NR==1 || $1==\"GRHPR\"'", LIU))
kq <- merge(kq, rec[, .(rsid, BP, A1, A2, b_adj, se_adj, p_adj)], by.x = "RSID", by.y = "rsid")
kq <- kq[(ALT == A1 & REF == A2) | (ALT == A2 & REF == A1)]
kq[, `:=`(low_allele = fifelse(Effect2ALT < 0, ALT, REF))]                        # allele lowering kidney GRHPR
kq[, rec_logHR_low := fifelse(low_allele == A1, b_adj, -b_adj)]
KQ <- kq[order(PVAL), .(rsid = RSID, BP38 = BP, eqtl_ALT = ALT, eqtl_beta_ALT = Effect2ALT, eqtl_p = PVAL, allele_lowering_GRHPR = low_allele,
                        rec_HR_lowering_allele = exp(rec_logHR_low), rec_p = p_adj)]
fwrite(KQ, file.path(OUTD, "kidney_grhpr_eqtl_vs_recurrence.csv"))
cat(sprintf("kidney GRHPR eQTL variants (Liu 2022, q < 0.01) in the recurrence scan: %d; span %d-%d (GRCh38); lead/proxies among them: %s\n",
            nrow(KQ), min(KQ$BP38), max(KQ$BP38), paste(intersect(KQ$rsid, c(LEAD_RS, PROXY_RS, "rs10973303")), collapse = ",")))
print(KQ[, .(rsid, BP38, eqtl_p = signif(eqtl_p, 2), allele_lowering_GRHPR, rec_HR = round(rec_HR_lowering_allele, 3), rec_p = signif(rec_p, 2))])
# occurrence (primary 13-cohort IVW + LDSC, carried in the Dudbridge file) at the same kidney eQTL variants
oc <- fread(cmd = sprintf("gzcat spare_pooled_ieb_dudbridge.txt.gz | awk -F'\\t' 'NR==1 || ($3==%d && $4>=%d && $4<=%d)'", CHR, min(KQ$BP38) - 1, max(KQ$BP38) + 1),
            select = c("rsid", "A1", "b_occ", "se_occ", "p_occ"))
KQ <- merge(KQ, oc, by = "rsid", all.x = TRUE)[, `:=`(occ_OR_lowering_allele = exp(fifelse(allele_lowering_GRHPR == A1, b_occ, -b_occ)), occ_p = p_occ)]
KQ[, c("A1", "b_occ", "se_occ", "p_occ") := NULL]
fwrite(KQ[order(eqtl_p)], file.path(OUTD, "kidney_grhpr_eqtl_vs_recurrence.csv"))
cat("kidney table with occurrence written\n")
