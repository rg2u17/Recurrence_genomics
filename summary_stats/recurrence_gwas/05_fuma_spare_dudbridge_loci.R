# =============================================================================
# 05_fuma_spare_dudbridge_loci.R -- suggestive loci of the Dudbridge-corrected pooled SPARE recurrence scan (FUMA)
# -----------------------------------------------------------------------------
# Input: the downloaded FUMA SNP2GENE job for the Dudbridge-corrected SPARE scan (04_fuma_inputs.R:
# fuma/spare_pooled_dudbridge_fuma_grch38_6col.txt.gz; settings in the README), unpacked in FUMA_SPARE_S2G
# (default DIR_FUMA/spare_dudbridge_snp2gene). For each FUMA locus lead:
#   - matched to spare_pooled_ieb_dudbridge.txt.gz by chromosome and p (FUMA p == p_adj, relative difference
#     < 1e-6; rsID breaks ties) -> GRCh38 position, alleles, AoU pooled allele frequency, corrected and uncorrected
#     recurrence effect, and the occurrence effect (primary 13-cohort IVW + LDSC meta) carried in the same file
#   - nearest gene and function of the lead (FUMA / ANNOVAR); eQTL-mapped protein-coding genes of the locus
#   - nearest primary occurrence locus (occurrence_meta/14_fuma_results.R output for the primary SNP2GENE job:
#     env S2G_JOB as there, or OCC_FUMA_LOCI = the file; hg19 spans) and the gap to it; Lovegrove 2025 signals
#     (reference/published_ksd_signals_s4_grch38.csv) within 250 kb of the locus span
# Output: DIR_RECUR/fuma_spare_dudbridge_loci.csv. Aggregate results only: allele frequencies are AoU pooled
# aggregates (MAF >= 1%), no counts. Run from this folder: Rscript 05_fuma_spare_dudbridge_loci.R
# =============================================================================
suppressMessages(library(data.table)); setDTthreads(8)
source("config_local.R"); setwd(DIR_RECUR)
S2G <- FUMA_SPARE_S2G; stopifnot(dir.exists(S2G))
OCC_LOCI <- Sys.getenv("OCC_FUMA_LOCI", file.path(DIR_META, paste0("fuma_results_job", Sys.getenv("S2G_JOB")),
                                                   "fuma_genomic_risk_loci.csv"))   # occurrence_meta/14_fuma_results.R
LOVEGROVE <- file.path(RG_DIR, "..", "reference", "published_ksd_signals_s4_grch38.csv")
loci <- fread(file.path(S2G, "GenomicRiskLoci.txt"))
snps <- fread(file.path(S2G, "snps.txt"))
genes <- fread(file.path(S2G, "genes.txt"))
cat(sprintf("FUMA SNP2GENE: %d genomic risk loci, %d independent significant SNPs\n", nrow(loci),
            nrow(fread(file.path(S2G, "IndSigSNPs.txt")))))

# ---- 1. leads matched to the corrected scan ----
d <- fread(cmd = "gzcat spare_pooled_ieb_dudbridge.txt.gz",
           select = c("SNP", "rsid", "CHR", "BP", "A1", "A2", "eaf", "b_occ", "p_occ", "b_rec", "p_rec", "b_adj", "se_adj", "p_adj"))
d <- d[is.finite(p_adj) & p_adj < 1e-5]          # every FUMA lead is suggestive
L <- loci[, .(locus = GenomicLocus, fuma_rsid = rsID, chr, pos_hg19 = pos, p_fuma = p, start_hg19 = start, end_hg19 = end,
              nSNPs, nGWASSNPs, nIndSigSNPs)]
L <- rbindlist(lapply(seq_len(nrow(L)), function(i) {
  z <- d[CHR == L$chr[i] & abs(p_adj / L$p_fuma[i] - 1) < 1e-6]
  if (nrow(z) > 1) z <- z[order(rsid != L$fuma_rsid[i])][1]
  if (!nrow(z)) return(cbind(L[i], d[0][1]))
  cbind(L[i], z) }), fill = TRUE)
stopifnot(!anyDuplicated(L$locus), nrow(L) == nrow(loci), all(!is.na(L$SNP)))
cat(sprintf("every FUMA lead matched by chromosome and p (rsID differs at %d)\n", sum(L$rsid != L$fuma_rsid, na.rm = TRUE)))
rm(d); invisible(gc())
L[, `:=`(MAF = pmin(eaf, 1 - eaf), HR_adj = exp(b_adj), HR_lo = exp(b_adj - 1.959964 * se_adj), HR_hi = exp(b_adj + 1.959964 * se_adj),
         occ_same_direction = sign(b_occ) == sign(b_adj))]

# ---- 2. genes ----
lead_ann <- snps[, .(fuma_rsid = rsID, nearest_gene = nearestGene, dist, func, CADD)]
L <- merge(L, lead_ann[!duplicated(fuma_rsid)], by = "fuma_rsid", all.x = TRUE, sort = FALSE)
pc <- genes[type == "protein_coding" & !is.na(HUGO) & HUGO != ""]
pc <- pc[, .(locus = as.integer(unlist(strsplit(as.character(GenomicLocus), ":")))), by = .(symbol, eqtlMapminP)]
L[, eqtl_genes := vapply(locus, function(k) { g <- pc[locus == k][order(eqtlMapminP)]; paste(unique(g$symbol), collapse = ";") }, "")]

# ---- 3. occurrence loci and published signals nearby ----
occ <- fread(OCC_LOCI)
lg <- fread(LOVEGROVE)
L[, c("occ_locus_label", "occ_locus_gap_kb") := {
  r <- lapply(seq_len(.N), function(i) {
    o <- occ[chr == L$chr[i]]
    if (!nrow(o)) return(list(NA_character_, NA_real_))
    gap <- pmax(0, pmax(o$start_hg19 - L$end_hg19[i], L$start_hg19[i] - o$end_hg19))
    j <- which.min(gap); list(o$label[j], gap[j] / 1e3) })
  list(vapply(r, `[[`, "", 1), vapply(r, `[[`, 0, 2)) }]
L[, lovegrove_250kb := vapply(seq_len(.N), function(i) {
  g <- lg[chr == L$chr[i] & pos37 >= L$start_hg19[i] - 250e3 & pos37 <= L$end_hg19[i] + 250e3]
  paste(unique(g$gene), collapse = ";") }, "")]

setorder(L, locus)
out <- L[, .(locus, rsid, fuma_rsid, CHR, BP, A1, A2, MAF, pos_hg19, start_hg19, end_hg19, nSNPs, nGWASSNPs, nIndSigSNPs,
             b_adj, se_adj, HR_adj, HR_lo, HR_hi, p_adj, p_rec, b_occ, p_occ, occ_same_direction,
             nearest_gene, dist, func, CADD, eqtl_genes, occ_locus_label, occ_locus_gap_kb, lovegrove_250kb)]
fwrite(out, "fuma_spare_dudbridge_loci.csv")
cat(sprintf("wrote fuma_spare_dudbridge_loci.csv | MAF < 5%%: %d | <= 3 GWAS SNPs: %d | occurrence p < 0.05: %d | within 250 kb of an occurrence locus: %d\n",
            sum(out$MAF < 0.05), sum(out$nGWASSNPs <= 3), sum(out$p_occ < 0.05, na.rm = TRUE), sum(out$occ_locus_gap_kb <= 250, na.rm = TRUE)))
print(out[, .(locus, rsid, MAF = round(MAF, 3), p_adj = signif(p_adj, 2), p_rec = signif(p_rec, 2), p_occ = signif(p_occ, 2),
              nearest_gene, eqtl_genes, occ_locus_label, gap = round(occ_locus_gap_kb))], nrows = 50)
