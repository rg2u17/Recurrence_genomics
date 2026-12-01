# =============================================================================
# 10_sqtl_coloc_zcchc7.R -- splicing-QTL colocalisation at the chr9 suggestive recurrence locus (FUMA locus 11,
# lead rs142623966, intronic ZCCHC7)
# -----------------------------------------------------------------------------
# An intronic variant could act on splicing or isoform usage instead of total expression, which gene-level eQTL coloc
# (09_coloc_all_spare_loci.R) would miss.
# Splicing / isoform data: eQTL Catalogue release 7 (GRCh38), remote tabix of the lead +/- 500 kb window, four
#   quantification methods x six datasets (24 datasets):
#     leafcutter (intron-excision ratios), txrevise (transcriptional events: promoter / internal exon / 3' end usage),
#     exon (exon-level expression), tx (transcript usage).
#     GTEx v8 kidney cortex, liver, whole blood, transverse colon, small intestine; Lepik 2017 blood.
#   For non-gene-expression datasets release 7 publishes full summary statistics ("<QTD>.cc.tsv.gz") only for molecular
#   traits with at least one SuSiE credible set; traits with no splicing QTL anywhere are absent. That loses nothing for
#   coloc (a trait with no QTL cannot support H4): an absent ZCCHC7 trait means no detectable sQTL in that dataset.
# Genes: ZCCHC7 (primary) plus the locus's other candidate genes (from 06_spare_locus_dossier.R; secondary).
# Recurrence: Dudbridge-corrected pooled AoU SPARE scan (window cache from 10). coloc.abf, p1 = p2 = 1e-4,
#   p12 = 1e-5 (and 5e-6); each molecular trait tested separately when >= 50 variants are shared.
# Interpretation thresholds (as 08-10): PP.H4 >= 0.8 shared variant; 0.5-0.8 possible; PP.H3 >= 0.8 distinct.
#   Many traits per gene are tested (one per intron / event / exon / transcript), so a lone 0.5-0.8 is weak evidence.
# Outputs (aggregate results only): DIR_RECUR/coloc_sqtl_zcchc7/{sqtl_coloc_summary.csv,
#   sqtl_coloc_best_by_gene_dataset.csv, sqtl_lead_lookup.csv, sqtl_regional.png}; slices cached in cache/.
# Run from this folder: Rscript 10_sqtl_coloc_zcchc7.R
# =============================================================================
suppressMessages({ library(data.table); library(coloc); library(Rsamtools); library(ggplot2) })
setDTthreads(8)
source("config_local.R"); setwd(DIR_RECUR)
OUTD <- "coloc_sqtl_zcchc7"; CACHE <- file.path(OUTD, "cache"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
FUMA_JOB <- FUMA_SPARE_S2G
K <- 11L; W <- 500e3
L <- fread("fuma_spare_dudbridge_loci.csv")[locus == K]
LEAD <- L$rsid; LEAD_BP <- L$BP; CHR <- L$CHR
G <- unique(fread("locus_dossier/spare_genes_dossier.csv")[locus == K, .(ensg, symbol)])
G[, primary := symbol == "ZCCHC7"]
fs <- fread(file.path(FUMA_JOB, "snps.txt"))
PROX <- fs[GenomicLocus == K & IndSigSNP == LEAD & r2 >= 0.8 & rsID != ""][order(-r2), rsID]
PROX <- unique(c(LEAD, PROX))

REC <- fread("coloc_all/cache/recurrence_windows.tsv.gz")[locus == K & is.finite(b_adj) & se_adj > 0]
REC[, key := paste(CHR, BP, pmin(A1, A2), pmax(A1, A2))]; REC <- REC[!duplicated(key)]
cat(sprintf("recurrence window: %s variants; lead %s (p %.2g); %d proxies (r2 >= 0.8)\n",
            format(nrow(REC), big.mark = ","), LEAD, L$p_adj, length(PROX) - 1))

# ---- 1. eQTL Catalogue splicing / isoform datasets ----
tis <- data.table(tissue = c("Kidney cortex (GTEx)", "Liver (GTEx)", "Whole blood (GTEx)", "Transverse colon (GTEx)",
                             "Small intestine (GTEx)", "Blood (Lepik 2017)"),
                  ge = c(261, 266, 356, 231, 321, 373), qts = c(rep("QTS000015", 5), "QTS000019"))
# within each study the dataset ids run ge, exon, tx, txrev, leafcutter (dataset_metadata_r7.tsv)
DS <- tis[, .(method = c("exon", "tx", "txrevise", "leafcutter"), id = sprintf("QTD%06d", ge + 1:4), qts), by = tissue]
DS[, url := sprintf("https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/%s/%s/%s.cc.tsv.gz", qts, id, id)]
EQ_COLS <- c("molecular_trait_id", "chromosome", "position", "ref", "alt", "variant", "ma_samples", "maf", "pvalue", "beta", "se",
             "type", "ac", "an", "r2", "molecular_trait_object_id", "gene_id", "median_tpm", "rsid")
get_sq <- function(d) {
  f <- file.path(CACHE, sprintf("%s_locus%02d.tsv.gz", DS$id[d], K))
  if (file.exists(f)) return(fread(f, colClasses = list(character = c("ref", "alt", "rsid"))))
  owd <- setwd(CACHE); on.exit(setwd(owd))
  x <- tryCatch(scanTabix(TabixFile(DS$url[d], index = paste0(DS$url[d], ".tbi")),
                          param = GRanges(as.character(CHR), IRanges(LEAD_BP - W, LEAD_BP + W)))[[1]],
                error = function(e) { message("tabix failed ", DS$id[d], ": ", conditionMessage(e)); NULL })
  setwd(owd)
  if (is.null(x)) return(data.table())
  x <- x[grepl(paste(G$ensg, collapse = "|"), x)]
  z <- if (length(x)) fread(text = paste(x, collapse = "\n"), header = FALSE, col.names = EQ_COLS,
                            colClasses = list(character = c(4, 5, 19))) else data.table(gene_id = character())
  if (nrow(z)) z <- z[gene_id %in% G$ensg]
  fwrite(z, f); z
}

# ---- 2. coloc per molecular trait ----
P12 <- c(default = 1e-5, wallace2020 = 5e-6)
coloc_trait <- function(tr) {
  tr <- tr[is.finite(beta) & se > 0 & maf > 0 & maf < 1][, key := paste(CHR, BP, pmin(ea, oa), pmax(ea, oa))][!duplicated(key)]
  m <- merge(REC, tr[, .(key, ea, t_beta = beta, t_se = se, t_maf = maf, t_p = p, t_N = N)], by = "key")
  if (nrow(m) < 50) return(NULL)
  m[, t_beta_A1 := fifelse(ea == A1, t_beta, -t_beta)]
  d1 <- list(snp = m$key, beta = m$b_adj, varbeta = m$se_adj^2, type = "cc", s = 0.5, N = 14906L)
  d2 <- list(snp = m$key, beta = m$t_beta_A1, varbeta = m$t_se^2, type = "quant", MAF = m$t_maf, N = round(median(m$t_N)))
  at <- m[rsid %in% PROX][order(match(rsid, PROX))][1]
  top_sq <- m[which.min(t_p)]
  rbindlist(lapply(names(P12), function(pp) {
    r <- suppressMessages(suppressWarnings(coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = P12[[pp]])))
    top <- as.data.table(r$results)[order(-SNP.PP.H4)][1]
    data.table(prior = pp, n_variants = nrow(m), sqtl_N = round(median(m$t_N)), min_sqtl_p = top_sq$t_p, top_sqtl_snp = top_sq$rsid,
               top_sqtl_snp_rec_p = top_sq$p_adj,
               PP.H0 = r$summary[["PP.H0.abf"]], PP.H1 = r$summary[["PP.H1.abf"]], PP.H2 = r$summary[["PP.H2.abf"]],
               PP.H3 = r$summary[["PP.H3.abf"]], PP.H4 = r$summary[["PP.H4.abf"]], top_snp_H4 = m$rsid[match(top$snp, m$key)],
               lead_or_proxy = if (nrow(at) && !is.na(at$rsid)) at$rsid else NA_character_,
               sqtl_beta_A1_at_lead = at$t_beta_A1, sqtl_p_at_lead = at$t_p, rec_A1_at_lead = at$A1, rec_logHR_A1_at_lead = at$b_adj)
  }))
}
RES <- list(); LOOK <- list()
for (d in seq_len(nrow(DS))) {
  e <- get_sq(d)
  cat(sprintf("%-26s %-10s %s: %s rows, %d traits\n", DS$tissue[d], DS$method[d], DS$id[d], format(nrow(e), big.mark = ","),
              if (nrow(e)) uniqueN(e$molecular_trait_id) else 0L))
  if (!nrow(e)) next
  # direct look-up of the lead and proxies in every trait
  lk <- e[rsid %in% PROX]
  if (nrow(lk)) LOOK[[length(LOOK) + 1]] <- lk[, .(tissue = DS$tissue[d], method = DS$method[d], gene_id, molecular_trait_id, rsid,
                                                   ref, alt, maf, beta, se, pvalue)]
  for (t in unique(e$molecular_trait_id)) {
    et <- e[molecular_trait_id == t]
    tr <- et[, .(CHR = as.integer(chromosome), BP = position, ea = alt, oa = ref, beta, se, maf, p = pvalue, N = an / 2)]
    r <- coloc_trait(tr)
    if (!is.null(r)) RES[[length(RES) + 1]] <- cbind(data.table(tissue = DS$tissue[d], method = DS$method[d], dataset = DS$id[d],
                                                                gene = et$gene_id[1], symbol = G[ensg == et$gene_id[1], symbol],
                                                                trait = t), r)
  }
}
SUM <- rbindlist(RES)
fwrite(SUM, file.path(OUTD, "sqtl_coloc_summary.csv"))
LK <- rbindlist(LOOK)
if (nrow(LK)) { LK <- merge(LK, G[, .(gene_id = ensg, symbol)], by = "gene_id"); LK[, p_rank := frank(pvalue), by = .(tissue, method, symbol)] }
fwrite(LK, file.path(OUTD, "sqtl_lead_lookup.csv"))

D <- SUM[prior == "default"]
BEST <- D[order(-PP.H4)][, .(n_traits = .N, best_trait = trait[1], max_PP.H4 = PP.H4[1], PP.H3_at_best = PP.H3[1],
                             max_PP.H3 = max(PP.H3), n_H3_ge_0.8 = sum(PP.H3 >= 0.8), min_sqtl_p = min(min_sqtl_p),
                             min_sqtl_p_at_lead = suppressWarnings(min(sqtl_p_at_lead, na.rm = TRUE))),
             by = .(symbol, tissue, method)][order(symbol != "ZCCHC7", -max_PP.H4)]
fwrite(BEST, file.path(OUTD, "sqtl_coloc_best_by_gene_dataset.csv"))
options(width = 230)
cat(sprintf("\n%d trait tests (%d ZCCHC7) across %d datasets; PP.H4 >= 0.8: %d; 0.5-0.8: %d; PP.H3 >= 0.8: %d\n",
            nrow(D), D[symbol == "ZCCHC7", .N], uniqueN(D$dataset), sum(D$PP.H4 >= 0.8), sum(D$PP.H4 >= 0.5 & D$PP.H4 < 0.8), sum(D$PP.H3 >= 0.8)))
print(BEST, nrows = 200)
cat("\nTraits with PP.H4 >= 0.3 or PP.H3 >= 0.8:\n")
print(D[PP.H4 >= 0.3 | PP.H3 >= 0.8][order(-PP.H4), .(symbol, tissue, method, trait, n_variants, min_sqtl_p = signif(min_sqtl_p, 2),
       top_sqtl_snp, H3 = round(PP.H3, 2), H4 = round(PP.H4, 2), top_snp_H4, lead_or_proxy, p_at_lead = signif(sqtl_p_at_lead, 2))], nrows = 100)
cat("\nLead / proxy look-up, p < 0.01:\n")
if (nrow(LK)) print(LK[pvalue < 0.01][order(pvalue), .(symbol, tissue, method, molecular_trait_id, rsid, beta = round(beta, 3), pvalue = signif(pvalue, 2))], nrows = 60)

# ---- 3. regional plot: recurrence vs the ZCCHC7 trait with the highest PP.H4 in each method ----
pick <- D[symbol == "ZCCHC7"][order(-PP.H4)][, .SD[1], by = method]
if (nrow(pick)) {
  P <- rbindlist(lapply(seq_len(nrow(pick)), function(i) {
    e <- get_sq(match(pick$dataset[i], DS$id))[molecular_trait_id == pick$trait[i]]
    data.table(BP = e$position, mlog10p = -log10(e$pvalue),
               panel = sprintf("%s: %s (%s)\nPP.H4 %.2f, PP.H3 %.2f", pick$method[i], pick$tissue[i], pick$trait[i], pick$PP.H4[i], pick$PP.H3[i]))
  }))
  P <- rbind(data.table(BP = REC$BP, mlog10p = -log10(REC$p_adj), panel = "Recurrence (SPARE, Dudbridge-corrected)"), P)
  P[, panel := factor(panel, levels = unique(panel))]
  g <- ggplot(P, aes(BP / 1e6, mlog10p)) + geom_point(size = 0.5, alpha = 0.6, colour = "grey30") +
    geom_vline(xintercept = LEAD_BP / 1e6, colour = "#b2182b", linetype = 2, linewidth = 0.4) +
    facet_wrap(~panel, ncol = 1, scales = "free_y") + theme_bw(base_size = 9) +
    labs(x = sprintf("chr%d position (Mb, GRCh38)", CHR), y = expression(-log[10](p)),
         title = sprintf("Locus 11 (%s, ZCCHC7): recurrence vs best ZCCHC7 splicing/isoform trait per method", LEAD))
  ggsave(file.path(OUTD, "sqtl_regional.png"), g, width = 8, height = 2 + 1.7 * (nrow(pick) + 1), dpi = 150)
}
