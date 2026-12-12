# =============================================================================
# 09_coloc_all_spare_loci.R -- colocalisation of every suggestive recurrence locus with the expression of its
# candidate genes in kidney, liver, blood and gut
# -----------------------------------------------------------------------------
# Loci: the FUMA loci of the Dudbridge-corrected pooled SPARE scan (05_fuma_spare_dudbridge_loci.R).
# Genes: each locus's candidate protein-coding genes (06_spare_locus_dossier.R: eQTL-mapped, within the span +/- 50 kb,
#   or nearest).
# Expression data (as 07 / 08 for GRHPR):
#   eQTL Catalogue release 7, GRCh38, remote tabix of the lead +/- 500 kb window: GTEx v8 kidney cortex (QTD000261),
#     liver (QTD000266), whole blood (QTD000356), transverse colon (QTD000231), small intestine (QTD000321);
#     Lepik 2017 blood (QTD000373).
#   Liver eQTL meta-analysis, Broadaway et al. 2024 (N up to 1,183; hg19 -> GRCh38 by liftOver), streamed from the
#     Zenodo archive (not extracted) and filtered to the windows and candidate genes; the chain file is the one 08
#     downloads (run 08 first, without SKIP_LIVER).
#   Kidney eQTL meta-analysis, Liu et al. 2022 (n = 686; significant pairs only, q < 0.01): look-up, not coloc.
# Recurrence: Dudbridge-corrected pooled AoU SPARE scan. coloc.abf, p1 = p2 = 1e-4, p12 = 1e-5 (and 5e-6); a gene-
# dataset pair is tested when >= 50 variants are shared. At each lead the eQTL effect is read at the lead or, when the
# lead is missing, at its best proxy (FUMA candidate SNPs, r2 >= 0.8 with the lead, 1000G ALL).
# Interpretation thresholds: PP.H4 >= 0.8 shared variant; 0.5-0.8 possible; PP.H3 >= 0.8 distinct variants.
# Outputs (aggregate results only): DIR_RECUR/coloc_all/{coloc_all_summary.csv, coloc_all_best_by_locus.csv,
#   kidney_liu2022_lookup.csv, coloc_all_pph4_heatmap.png}; slices cached in coloc_all/cache/.
# Run from this folder: Rscript 09_coloc_all_spare_loci.R
# =============================================================================
suppressMessages({ library(data.table); library(coloc); library(Rsamtools); library(ggplot2); library(rtracklayer) })
setDTthreads(8)
source("config_local.R"); setwd(DIR_RECUR)
OUTD <- "coloc_all"; CACHE <- file.path(OUTD, "cache"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
FUMA_JOB <- FUMA_SPARE_S2G
W <- 500e3
L <- fread("fuma_spare_dudbridge_loci.csv")
L[, lead := fifelse(is.na(fuma_rsid) | fuma_rsid == "", rsid, fuma_rsid)]
L[, `:=`(lo = BP - W, hi = BP + W, lo19 = pos_hg19 - W - 20e3, hi19 = pos_hg19 + W + 20e3)]
G <- fread("locus_dossier/spare_genes_dossier.csv")[, .(locus, ensg, symbol, entrez)]
G <- unique(G)

# proxies: FUMA candidate SNPs in r2 >= 0.8 with the lead's independent significant SNP
fs <- fread(file.path(FUMA_JOB, "snps.txt"))
PROX <- merge(fs[, .(rsID, r2, IndSigSNP, GenomicLocus)], L[, .(locus, lead)], by.x = c("GenomicLocus", "IndSigSNP"), by.y = c("locus", "lead"))
PROX <- PROX[r2 >= 0.8 & !is.na(rsID) & rsID != ""][order(GenomicLocus, -r2)]
setnames(PROX, "GenomicLocus", "locus")

# ---- 1. recurrence windows (one pass) ----
RECF <- file.path(CACHE, "recurrence_windows.tsv.gz")
if (!file.exists(RECF)) {
  wf <- tempfile(); fwrite(L[, .(CHR, lo, hi, locus)], wf, sep = "\t", col.names = FALSE)
  rec <- fread(cmd = sprintf("gzcat spare_pooled_ieb_dudbridge.txt.gz | awk -F'\\t' 'NR==FNR{c[NR]=$1; a[NR]=$2; b[NR]=$3; l[NR]=$4; n=NR; next} FNR==1{print $0\"\\tlocus\"; next} {for(i=1;i<=n;i++) if($3==c[i] && $4>=a[i] && $4<=b[i]) print $0\"\\t\"l[i]}' '%s' -", wf),
               select = c("rsid", "CHR", "BP", "A1", "A2", "eaf", "b_adj", "se_adj", "p_adj", "locus"))
  fwrite(rec, RECF)
}
REC <- fread(RECF)[is.finite(b_adj) & se_adj > 0][, key := paste(CHR, BP, pmin(A1, A2), pmax(A1, A2))][!duplicated(paste(locus, key))]
cat(sprintf("recurrence: %s variants across %d windows\n", format(nrow(REC), big.mark = ","), uniqueN(REC$locus)))

# ---- 2. eQTL Catalogue slices ----
DS <- data.table(id = c("QTD000261", "QTD000266", "QTD000356", "QTD000373", "QTD000231", "QTD000321"),
                 qts = c("QTS000015", "QTS000015", "QTS000015", "QTS000019", "QTS000015", "QTS000015"),
                 label = c("Kidney cortex (GTEx)", "Liver (GTEx)", "Whole blood (GTEx)", "Blood (Lepik 2017)",
                           "Transverse colon (GTEx)", "Small intestine (GTEx)"))
DS[, url := sprintf("https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/%s/%s/%s.all.tsv.gz", qts, id, id)]
EQ_COLS <- c("molecular_trait_id", "chromosome", "position", "ref", "alt", "variant", "ma_samples", "maf", "pvalue", "beta", "se",
             "type", "ac", "an", "r2", "molecular_trait_object_id", "gene_id", "median_tpm", "rsid")
get_eq <- function(d, k) {
  f <- file.path(CACHE, sprintf("%s_locus%02d.tsv.gz", DS$id[d], k))
  if (file.exists(f)) return(fread(f, colClasses = list(character = c("ref", "alt", "rsid"))))
  r <- L[locus == k]; genes <- G[locus == k, ensg]
  owd <- setwd(CACHE); on.exit(setwd(owd))
  x <- tryCatch(scanTabix(TabixFile(DS$url[d], index = paste0(DS$url[d], ".tbi")), param = GRanges(as.character(r$CHR), IRanges(r$lo, r$hi)))[[1]],
                error = function(e) { message("tabix failed ", DS$id[d], " locus ", k, ": ", conditionMessage(e)); NULL })
  setwd(owd)
  if (is.null(x)) return(data.table())
  x <- x[grepl(paste(genes, collapse = "|"), substr(x, 1, 16))]
  z <- if (length(x)) fread(text = paste(x, collapse = "\n"), header = FALSE, col.names = EQ_COLS, colClasses = list(character = c(4, 5, 19)))
       else data.table(gene_id = character())
  if (nrow(z)) z <- z[gene_id %in% genes & molecular_trait_id == gene_id]
  fwrite(z, f); z
}

# ---- 3. liver meta-analysis (Broadaway 2024), streamed once ----
LIVF <- file.path(CACHE, "broadaway2024_windows_grch38.tsv.gz")
if (!file.exists(LIVF)) {
  tgz <- "coloc_grhpr/external/broadaway2024/Liver_eQTL_Meta_Marginal_20240530.tar.gz"
  wf <- tempfile(); fwrite(L[, .(CHR, lo19, hi19, locus)], wf, sep = "\t", col.names = FALSE)
  gf <- tempfile(); writeLines(unique(G$ensg), gf)
  # columns: Entrez Variant CHR POS NEA EA EAF Beta SE PVAL N Studies GeneSymbol ENSG Gene_Biotype
  lv <- fread(cmd = sprintf("tar -xzOf '%s' | awk -F'\\t' 'FILENAME==ARGV[1]{c[FNR]=$1; a[FNR]=$2; b[FNR]=$3; l[FNR]=$4; n=FNR; next} FILENAME==ARGV[2]{g[$1]; next} $1==\"Entrez\"{next} ($14 in g){for(i=1;i<=n;i++) if($3==c[i] && $4>=a[i] && $4<=b[i]) print $0\"\\t\"l[i]}' '%s' '%s' -",
                            tgz, wf, gf), header = FALSE, sep = "\t",
              col.names = c("Entrez", "Variant", "CHR", "POS", "NEA", "EA", "EAF", "Beta", "SE", "PVAL", "N", "Studies", "GeneSymbol", "ENSG", "Gene_Biotype", "locus"))
  ch <- "coloc_grhpr/external/hg19ToHg38.over.chain"
  lo_ <- liftOver(GRanges(paste0("chr", lv$CHR), IRanges(lv$POS, lv$POS)), import.chain(ch))
  ok <- lengths(lo_) == 1
  lv <- lv[ok][, BP := start(unlist(lo_[ok]))]
  lv <- merge(lv, L[, .(locus, lo, hi)], by = "locus")[BP >= lo & BP <= hi][, c("lo", "hi") := NULL]
  lv <- merge(lv, G[, .(locus, ENSG = ensg)], by = c("locus", "ENSG"))           # the locus's own candidate genes
  fwrite(lv, LIVF)
}
LIV <- fread(LIVF)
cat(sprintf("liver meta rows in windows: %s (%d gene-locus pairs)\n", format(nrow(LIV), big.mark = ","), uniqueN(LIV[, paste(locus, ENSG)])))

# ---- 4. coloc ----
P12 <- c(default = 1e-5, wallace2020 = 5e-6)
coloc_pair <- function(k, rk, tr, label, gene, sym) {
  tr <- tr[is.finite(beta) & se > 0 & eaf > 0 & eaf < 1][, key := paste(CHR, BP, pmin(ea, oa), pmax(ea, oa))][!duplicated(key)]
  m <- merge(rk, tr[, .(key, ea, t_beta = beta, t_se = se, t_eaf = eaf, t_p = p, t_N = N)], by = "key")
  if (nrow(m) < 50) return(NULL)
  m[, t_beta_A1 := fifelse(ea == A1, t_beta, -t_beta)]
  d1 <- list(snp = m$key, beta = m$b_adj, varbeta = m$se_adj^2, type = "cc", s = 0.5, N = 14906L)
  d2 <- list(snp = m$key, beta = m$t_beta_A1, varbeta = m$t_se^2, type = "quant", MAF = pmin(m$t_eaf, 1 - m$t_eaf), N = round(median(m$t_N)))
  lead <- L[locus == k, lead]; prox <- c(lead, PROX[locus == k, rsID])
  at <- m[rsid %in% prox][order(match(rsid, prox))][1]
  out <- rbindlist(lapply(names(P12), function(pp) {
    r <- suppressMessages(suppressWarnings(coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = P12[[pp]])))
    top <- as.data.table(r$results)[order(-SNP.PP.H4)][1]
    data.table(locus = k, gene = gene, symbol = sym, dataset = label, prior = pp, n_variants = nrow(m), eqtl_N = round(median(m$t_N)),
               min_eqtl_p = min(m$t_p), PP.H0 = r$summary[["PP.H0.abf"]], PP.H1 = r$summary[["PP.H1.abf"]], PP.H2 = r$summary[["PP.H2.abf"]],
               PP.H3 = r$summary[["PP.H3.abf"]], PP.H4 = r$summary[["PP.H4.abf"]], top_snp_H4 = m$rsid[match(top$snp, m$key)],
               lead_or_proxy = if (nrow(at)) at$rsid else NA_character_, eqtl_beta_A1_at_lead = if (nrow(at)) at$t_beta_A1 else NA_real_,
               eqtl_p_at_lead = if (nrow(at)) at$t_p else NA_real_, rec_A1_at_lead = if (nrow(at)) at$A1 else NA_character_,
               rec_logHR_A1_at_lead = if (nrow(at)) at$b_adj else NA_real_) }))
  out
}
RES <- list()
for (k in L$locus) {
  rk <- REC[locus == k]
  for (d in seq_len(nrow(DS))) {
    e <- get_eq(d, k)
    if (!nrow(e)) next
    for (g in unique(e$gene_id)) {
      eg <- e[gene_id == g, .(CHR = as.integer(chromosome), BP = position, ea = alt, oa = ref, beta, se, eaf = maf, p = pvalue, N = an / 2)]
      # eQTL Catalogue's maf is the minor allele frequency; the allele frequency of alt is not given -- MAF is all coloc needs
      RES[[length(RES) + 1]] <- coloc_pair(k, rk, eg, DS$label[d], g, G[ensg == g, symbol][1])
    }
  }
  lv <- LIV[locus == k]
  for (g in unique(lv$ENSG)) {
    eg <- lv[ENSG == g, .(CHR = as.integer(CHR), BP, ea = EA, oa = NEA, beta = Beta, se = SE, eaf = EAF, p = PVAL, N)]
    RES[[length(RES) + 1]] <- coloc_pair(k, rk, eg, "Liver (Broadaway 2024 meta)", g, G[ensg == g, symbol][1])
  }
  cat(sprintf("locus %2d done (%d tests so far)\n", k, length(Filter(Negate(is.null), RES))))
}
SUM <- rbindlist(RES)
fwrite(SUM, file.path(OUTD, "coloc_all_summary.csv"))
D <- SUM[prior == "default"]
BEST <- D[order(locus, -PP.H4)][, .SD[1], by = locus]
BEST <- merge(L[, .(locus, lead, CHR, BP, MAF, p_adj)], BEST[, .(locus, best_gene = symbol, best_dataset = dataset, best_PP.H4 = PP.H4, PP.H3_same = PP.H3)],
              by = "locus", all.x = TRUE)
BEST <- merge(BEST, D[, .(n_tests = .N, n_H4_ge_0.5 = sum(PP.H4 >= 0.5), n_H4_ge_0.8 = sum(PP.H4 >= 0.8), n_H3_ge_0.8 = sum(PP.H3 >= 0.8)), by = locus],
              by = "locus", all.x = TRUE)
fwrite(BEST, file.path(OUTD, "coloc_all_best_by_locus.csv"))
options(width = 220)
cat(sprintf("\n%d gene-dataset tests across %d loci; PP.H4 >= 0.8: %d; 0.5-0.8: %d; PP.H3 >= 0.8: %d\n", nrow(D), uniqueN(D$locus),
            sum(D$PP.H4 >= 0.8), sum(D$PP.H4 >= 0.5 & D$PP.H4 < 0.8), sum(D$PP.H3 >= 0.8)))
print(BEST)
print(D[PP.H4 >= 0.3 | PP.H3 >= 0.8][order(-PP.H4), .(locus, symbol, dataset, n_variants, min_eqtl_p = signif(min_eqtl_p, 2), H3 = round(PP.H3, 2),
                                                        H4 = round(PP.H4, 2), top_snp_H4, eqtl_p_at_lead = signif(eqtl_p_at_lead, 2))], nrows = 100)

# ---- 5. kidney look-up (Liu 2022, significant pairs) ----
LIU <- file.path(DIR_UMOD, "data_public", "Kidney_eQTL_Meta_S686_Significant.q0.01.txt.gz")
gf <- tempfile(); writeLines(unique(G$symbol), gf)
kq <- fread(cmd = sprintf("gzcat '%s' | awk -F'\\t' 'NR==FNR{g[$1]; next} FNR==1 || ($1 in g)' '%s' -", LIU, gf))
kq[, `:=`(CHR = as.integer(sub(":.*", "", SNP_POS)), BP19 = as.integer(sub(".*:", "", SNP_POS)))]
kq <- merge(kq, G[, .(locus, symbol)], by.x = "GeneSymbol", by.y = "symbol", allow.cartesian = TRUE)
kq <- merge(kq, L[, .(locus, lCHR = CHR, lo19, hi19)], by = "locus")[CHR == lCHR & BP19 >= lo19 & BP19 <= hi19]
recr <- REC[, .(locus, RSID = rsid, rec_A1 = A1, rec_b = b_adj, rec_p = p_adj)]
kq <- merge(kq, recr, by = c("locus", "RSID"), all.x = TRUE)
KL <- kq[, {
  prox <- c(L[locus == .BY$locus, lead], PROX[locus == .BY$locus, rsID])
  .(n_sig_kidney_eqtl = .N, min_kidney_eqtl_p = min(PVAL), kidney_eqtl_span_kb = round((max(BP19) - min(BP19)) / 1e3),
    lead_or_proxy_is_kidney_eqtl = any(RSID %in% prox),
    min_recurrence_p_among_kidney_eqtls = suppressWarnings(min(rec_p, na.rm = TRUE))) }, by = .(locus, GeneSymbol)]
fwrite(KL[order(locus, min_kidney_eqtl_p)], file.path(OUTD, "kidney_liu2022_lookup.csv"))
cat("\nKidney eQTL meta-analysis (Liu 2022, q < 0.01) -- candidate genes with significant kidney eQTLs in the windows:\n")
print(KL[order(locus, min_kidney_eqtl_p)][, .(locus, GeneSymbol, n_sig_kidney_eqtl, min_kidney_eqtl_p = signif(min_kidney_eqtl_p, 2),
                                             lead_or_proxy_is_kidney_eqtl, min_rec_p = signif(min_recurrence_p_among_kidney_eqtls, 2))], nrows = 100)

# ---- 6. heatmap of PP.H4 ----
D[, row := sprintf("L%d %s", locus, symbol)]
D[, row := factor(row, levels = rev(unique(D[order(locus, symbol), row])))]
D[, dataset := factor(dataset, levels = c("Kidney cortex (GTEx)", "Liver (Broadaway 2024 meta)", "Liver (GTEx)", "Small intestine (GTEx)",
                                          "Transverse colon (GTEx)", "Whole blood (GTEx)", "Blood (Lepik 2017)"))]
g <- ggplot(D, aes(dataset, row, fill = PP.H4)) + geom_tile(colour = "white") +
  geom_text(aes(label = fifelse(PP.H4 >= 0.1, sprintf("%.2f", PP.H4), "")), size = 2.2) +
  geom_point(data = D[PP.H3 >= 0.8], shape = 4, size = 1.6, colour = "grey30") +
  scale_fill_gradient(low = "#F7F7F7", high = "#B2182B", limits = c(0, 1), name = "PP H4\n(shared variant)") +
  labs(x = NULL, y = NULL, caption = "coloc.abf, p12 = 1e-5. x = PP H3 >= 0.8 (distinct variants). Blank = not tested (< 50 shared variants or gene not in the dataset).") +
  theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
ggsave(file.path(OUTD, "coloc_all_pph4_heatmap.png"), g, width = 8, height = 1.5 + 0.14 * nlevels(D$row), dpi = 200, limitsize = FALSE)
cat("done\n")
