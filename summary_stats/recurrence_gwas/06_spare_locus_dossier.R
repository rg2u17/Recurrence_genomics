# =============================================================================
# 06_spare_locus_dossier.R -- what is at each suggestive recurrence locus?
# -----------------------------------------------------------------------------
# For the FUMA loci of the Dudbridge-corrected pooled SPARE scan (table from 05_fuma_spare_dudbridge_loci.R):
#   Locus level: per-ancestry corrected effects at the lead (by_ancestry/spare_<anc>_ieb.txt, the MR-MEGA inputs of
#     03_ieb_mrmega_by_ancestry.R; each ancestry corrected with its own slope), aligned to the pooled A1, with Cochran's
#     Q / I2 across ancestries; occurrence p; FUMA GWAS Catalog hits.
#   Gene level, for every candidate gene of the locus:
#     - eQTL: protein-coding genes FUMA eQTL-maps to the locus (the job runs with eQTL mapping only)
#     - positional: protein-coding genes overlapping the locus span +/- 50 kb (Ensembl REST, GRCh38)
#     - nearest: the nearest protein-coding gene to the lead (within 1 Mb)
#     annotated with GTEx v8 median TPM (54 tissues; GTEx portal API), Human Protein Atlas tissue and single-cell
#     specificity, tissue cell-type enrichment and disease involvement (proteinatlas.org/<ENSG>.json), NCBI Gene
#     summary (E-utilities), IMPC significant mouse phenotypes (IMPC Solr), and the monogenic stone-gene panel
#     (../reference/stone_genes_monogenic.csv).
# Only gene IDs and public coordinates are sent to these public services; every response is cached in
# locus_dossier/cache/ so a repeated run works offline. Outputs (aggregate results only, DIR_RECUR/locus_dossier/):
#   spare_loci_dossier.csv, spare_loci_by_ancestry.csv, spare_genes_dossier.csv, spare_genes_gtex_tpm.csv,
#   spare_genes_gtex_heatmap.png
# Run from this folder: Rscript 06_spare_locus_dossier.R
# =============================================================================
suppressMessages({ library(data.table); library(jsonlite); library(ggplot2) })
setDTthreads(8)
source("config_local.R"); setwd(DIR_RECUR)
OUTD <- "locus_dossier"; CACHE <- file.path(OUTD, "cache"); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
FUMA_JOB <- FUMA_SPARE_S2G
MONO_FILE <- file.path(RG_DIR, "..", "reference", "stone_genes_monogenic.csv")
L <- fread("fuma_spare_dudbridge_loci.csv")
L[, lead := fifelse(is.na(fuma_rsid) | fuma_rsid == "", rsid, fuma_rsid)]
# GRCh38 span of each locus: the hg19 span shifted by the lead's hg19 -> GRCh38 offset
L[, `:=`(start38 = BP + (start_hg19 - pos_hg19), end38 = BP + (end_hg19 - pos_hg19))]

# ---- cached GET ----
.get <- function(url, key, json = TRUE) {
  f <- file.path(CACHE, paste0(gsub("[^A-Za-z0-9_.-]", "_", key), if (json) ".json" else ".txt"))
  if (!file.exists(f)) {
    Sys.sleep(0.15)
    r <- tryCatch(suppressWarnings(readLines(url(url, headers = c(Accept = "application/json")), warn = FALSE)),
                  error = function(e) NULL)
    if (is.null(r)) return(NULL)
    writeLines(r, f)
  }
  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  if (!json) return(txt)
  tryCatch(fromJSON(txt, simplifyVector = TRUE), error = function(e) NULL)
}

# ---- 1. per-ancestry effects at each lead ----
ANC <- c("AFR", "AMR", "EAS", "EUR")
SF <- fread("by_ancestry/slopes_by_ancestry.csv")[, .(ancestry, stone_formers)]
keys <- unique(L[, .(CHR, BP)])
kf <- tempfile(); fwrite(keys[, .(k = paste(CHR, BP, sep = ":"))], kf, col.names = FALSE)
PA <- rbindlist(lapply(ANC, function(a) {
  f <- sprintf("by_ancestry/spare_%s_ieb.txt", tolower(a))
  z <- fread(cmd = sprintf("awk -F'\\t' 'NR==FNR{k[$1];next} FNR==1 || (($8\":\"$9) in k)' '%s' '%s'", kf, f))
  z[, ancestry := a] }), fill = TRUE)
PA <- merge(PA, L[, .(locus, CHR, BP, A1, A2)], by.x = c("CHROMOSOME", "POSITION"), by.y = c("CHR", "BP"))
PA <- PA[(EA == A1 & NEA == A2) | (EA == A2 & NEA == A1)]
PA[, `:=`(b_A1 = fifelse(EA == A1, BETA, -BETA), eaf_A1 = fifelse(EA == A1, EAF, 1 - EAF))]
PA <- merge(PA, SF, by = "ancestry")
anc_tab <- PA[, {
  w <- 1 / SE^2; bf <- sum(w * b_A1) / sum(w); Q <- sum(w * (b_A1 - bf)^2); k <- .N
  .(k_anc = k, Q = Q, Q_p = if (k > 1) pchisq(Q, k - 1, lower.tail = FALSE) else NA_real_,
    I2 = if (k > 1) max(0, (Q - (k - 1)) / Q) else NA_real_,
    by_ancestry = paste(sprintf("%s %.2f (p %s, MAF %.3f)", ancestry, exp(b_A1), formatC(P, format = "g", digits = 2),
                                pmin(eaf_A1, 1 - eaf_A1))[order(match(ancestry, ANC))], collapse = "; "),
    p_EUR = P[ancestry == "EUR"][1], HR_EUR = exp(b_A1[ancestry == "EUR"][1]),
    min_p_nonEUR = suppressWarnings(min(P[ancestry != "EUR"])), anc_min_p = ancestry[which.min(P)]) }, by = locus]
fwrite(PA[, .(locus, ancestry, stone_formers, CHR = CHROMOSOME, BP = POSITION, A1, eaf_A1, HR_A1 = exp(b_A1), SE, P)],
       file.path(OUTD, "spare_loci_by_ancestry.csv"))

# ---- 2. candidate genes ----
fg <- fread(file.path(FUMA_JOB, "genes.txt"))[type == "protein_coding" & !is.na(HUGO) & HUGO != ""]
fg <- fg[, .(locus = as.integer(unlist(strsplit(as.character(GenomicLocus), ":")))), by = .(ensg, symbol, eqtlMapminP, eqtlMapts)]
ens_overlap <- function(chr, lo, hi, key) {
  x <- .get(sprintf("https://rest.ensembl.org/overlap/region/human/%d:%d-%d?feature=gene;biotype=protein_coding;content-type=application/json",
                    chr, max(1, lo), hi), key)
  if (is.null(x) || !length(x)) return(data.table())
  as.data.table(x)[, .(ensg = id, symbol = external_name, start, end, strand)]
}
G <- rbindlist(lapply(seq_len(nrow(L)), function(i) {
  r <- L[i]
  pos <- ens_overlap(r$CHR, r$start38 - 50e3, r$end38 + 50e3, sprintf("ens_pos_%d", r$locus))
  near <- ens_overlap(r$CHR, r$BP - 1e6, r$BP + 1e6, sprintf("ens_1mb_%d", r$locus))
  if (nrow(near)) near[, dist := pmax(0, pmax(start - r$BP, r$BP - end))]
  nearest <- if (nrow(near)) near[order(dist)][1] else data.table()
  eq <- fg[locus == r$locus]
  ids <- unique(c(eq$ensg, pos$ensg, nearest$ensg))
  if (!length(ids)) return(NULL)
  allg <- rbind(pos, near[, !"dist"], fill = TRUE)[!duplicated(ensg)]
  data.table(locus = r$locus, ensg = ids)[, `:=`(
    symbol = fcoalesce(allg$symbol[match(ensg, allg$ensg)], eq$symbol[match(ensg, eq$ensg)]),
    eqtl_mapped = ensg %in% eq$ensg, positional = ensg %in% pos$ensg, nearest = ensg %in% nearest$ensg,
    eqtl_min_p = eq$eqtlMapminP[match(ensg, eq$ensg)], eqtl_sources = eq$eqtlMapts[match(ensg, eq$ensg)],
    dist_to_lead_kb = { d <- near$dist[match(ensg, near$ensg)]; round(d / 1e3) })]
}))
G <- G[!is.na(symbol) & nzchar(symbol)]                   # Ensembl genes with no name (novel transcripts) dropped
G[, mapping := vapply(seq_len(.N), function(i) paste(c("nearest", "positional", "eQTL")[c(nearest[i], positional[i] & !nearest[i], eqtl_mapped[i])],
                                                       collapse = "; "), "")]
G[, eqtl_blood_only := eqtl_mapped & !grepl("Liver|Kidney|Colon|Intestine|Stomach|Adrenal|Thyroid|Muscle|Adipose|Artery|Pancrea|Brain|Nerve|Skin|Testis|Lung|Heart|Esoph|Breast|Prostate|Ovary|Uterus|Vagina|Spleen|Pituitary|Fibroblast|fibroblast|Islet|islet|ileum|colon|rectum|fat|skin|iPSC|neuron|brain|LCL|Salivary", eqtl_sources)]
cat(sprintf("%d candidate genes across %d loci (%d eQTL-mapped, %d positional, %d nearest)\n", uniqueN(G$ensg), uniqueN(G$locus),
            sum(G$eqtl_mapped), sum(G$positional), sum(G$nearest)))

# ---- 3. annotation ----
GT_T <- c("Kidney_Cortex", "Kidney_Medulla", "Liver", "Small_Intestine_Terminal_Ileum", "Colon_Transverse", "Bladder", "Whole_Blood")
U <- unique(G[, .(ensg, symbol)])
ann <- rbindlist(lapply(seq_len(nrow(U)), function(i) {
  e <- U$ensg[i]
  ref <- .get(sprintf("https://gtexportal.org/api/v2/reference/gene?geneId=%s&gencodeVersion=v26&genomeBuild=GRCh38%%2Fhg38", e), paste0("gtexref_", e))
  gid <- if (!is.null(ref) && length(ref$data) && nrow(as.data.frame(ref$data))) as.data.frame(ref$data)$gencodeId[1] else NA_character_
  entrez <- if (!is.null(ref) && length(ref$data) && nrow(as.data.frame(ref$data))) as.data.frame(ref$data)$entrezGeneId[1] else NA
  tpm <- if (!is.na(gid)) { x <- .get(sprintf("https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=%s&datasetId=gtex_v8", gid), paste0("gtexmed_", e))
                            if (!is.null(x) && length(x$data) && nrow(as.data.frame(x$data))) as.data.table(x$data)[, .(tissue = tissueSiteDetailId, tpm = median)] else NULL } else NULL
  hpa <- .get(sprintf("https://www.proteinatlas.org/%s.json", e), paste0("hpa_", e))
  .h <- function(k) { v <- hpa[[k]]; if (is.null(v) || !length(v)) NA_character_ else if (is.list(v) || length(v) > 1)
    paste(if (!is.null(names(v)) && all(nzchar(names(v)))) sprintf("%s %s", names(v), unlist(v)) else unlist(v), collapse = "; ") else as.character(v) }
  ncbi <- if (!is.na(entrez)) .get(sprintf("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id=%s&retmode=json", entrez), paste0("ncbi_", entrez)) else NULL
  summ <- if (!is.null(ncbi)) ncbi$result[[as.character(entrez)]]$summary else NA_character_
  msym <- paste0(substr(U$symbol[i], 1, 1), tolower(substring(U$symbol[i], 2)))   # mouse symbol (one-to-one orthologues)
  imp <- .get(sprintf("https://www.ebi.ac.uk/mi/impc/solr/genotype-phenotype/select?q=marker_symbol:%%22%s%%22&rows=200&wt=json&fl=mp_term_name,top_level_mp_term_name",
                      msym), paste0("impc_mouse_", msym))
  mp <- if (!is.null(imp) && imp$response$numFound > 0) unique(imp$response$docs$mp_term_name) else character()
  top <- if (!is.null(imp) && imp$response$numFound > 0) unique(unlist(imp$response$docs$top_level_mp_term_name)) else character()
  row <- data.table(ensg = e, gencode = gid, entrez = entrez,
    hpa_description = .h("Gene description"), hpa_tissue_specificity = .h("RNA tissue specificity"),
    hpa_tissue_specific_nTPM = .h("RNA tissue specific nTPM"), hpa_singlecell_specificity = .h("RNA single cell type specificity"),
    hpa_singlecell_specific_nCPM = .h("RNA single cell type specific nCPM"), hpa_tissue_celltype_enrichment = .h("RNA tissue cell type enrichment"),
    hpa_disease = .h("Disease involvement"), hpa_protein_class = .h("Protein class"),
    ncbi_summary = if (is.null(summ) || !nzchar(summ)) NA_character_ else summ,
    impc_n_phenotypes = length(mp), impc_kidney_urinary = paste(grep("kidney|renal|urin|calci|phosph|oxal|bladder|nephr|ureter", mp, value = TRUE, ignore.case = TRUE), collapse = "; "),
    impc_top_level = paste(top, collapse = "; "))
  if (!is.null(tpm) && nrow(tpm)) {
    tpm <- tpm[order(-tpm)]
    row[, `:=`(gtex_top_tissue = tpm$tissue[1], gtex_top_tpm = tpm$tpm[1],
               kidney_cortex_rank = match("Kidney_Cortex", tpm$tissue), n_tissues = nrow(tpm))]
    for (t in GT_T) set(row, j = paste0("tpm_", t), value = tpm[tissue == t, tpm][1])
  }
  row }), fill = TRUE)
mono <- fread(MONO_FILE)
G <- merge(G, ann, by = "ensg", all.x = TRUE, sort = FALSE)
G[, monogenic_stone_gene := symbol %in% mono$gene]
G[, kidney_expressed := !is.na(tpm_Kidney_Cortex) & tpm_Kidney_Cortex >= 5]
setorder(G, locus, -eqtl_mapped, -nearest, symbol)
fwrite(G, file.path(OUTD, "spare_genes_dossier.csv"))

# full GTEx matrix for the heatmap
TPM <- rbindlist(lapply(unique(G$ensg), function(e) {
  x <- .get("", paste0("gtexmed_", e)); if (is.null(x) || !length(x$data) || !nrow(as.data.frame(x$data))) return(NULL)
  as.data.table(x$data)[, .(ensg = e, tissue = tissueSiteDetailId, tpm = median)] }))
TPM <- merge(TPM, unique(G[, .(ensg, symbol, locus)]), by = "ensg", allow.cartesian = TRUE)
fwrite(TPM, file.path(OUTD, "spare_genes_gtex_tpm.csv"))

# ---- 4. locus table ----
cat_hits <- fread(file.path(FUMA_JOB, "gwascatalog.txt"))
cat_tab <- if (nrow(cat_hits)) cat_hits[, .(gwas_catalog = paste(unique(sprintf("%s (%s %s)", Trait, FirstAuth, substr(Date, 1, 4))), collapse = "; ")), by = .(locus = GenomicLocus)] else data.table(locus = integer(), gwas_catalog = character())
GL <- G[, .(n_genes = uniqueN(ensg),
            genes = paste(unique(sprintf("%s%s", symbol, fifelse(eqtl_mapped, "*", ""))), collapse = ", "),
            kidney_expressed = paste(unique(symbol[kidney_expressed]), collapse = ", "),
            monogenic = paste(unique(symbol[monogenic_stone_gene]), collapse = ", ")), by = locus]
LD <- Reduce(function(a, b) merge(a, b, by = "locus", all.x = TRUE),
             list(L[, .(locus, lead, CHR, BP, start38, end38, A1, A2, MAF, HR_adj, p_adj, p_occ, nGWASSNPs, nearest_gene, func)],
                  anc_tab, GL, cat_tab))
setorder(LD, locus)
fwrite(LD, file.path(OUTD, "spare_loci_dossier.csv"))
print(LD[, .(locus, lead, MAF = round(MAF, 3), p_adj = signif(p_adj, 2), I2 = round(I2, 2), anc_min_p, p_EUR = signif(p_EUR, 2),
             genes, kidney_expressed)], nrows = 30)

# ---- 5. heatmap: log2(TPM + 1), genes grouped by locus ----
TPM[, gene_lab := sprintf("%s (L%d)", symbol, locus)]
ord <- unique(TPM[order(locus, symbol), gene_lab])
TPM[, gene_lab := factor(gene_lab, levels = rev(ord))]
tis_ord <- TPM[, .(m = mean(log2(tpm + 1))), by = tissue][order(-m), tissue]
key_t <- c("Kidney_Cortex", "Kidney_Medulla", "Liver", "Small_Intestine_Terminal_Ileum", "Colon_Transverse", "Bladder")
TPM[, tissue := factor(tissue, levels = c(key_t, setdiff(tis_ord, key_t)))]
TPM[, z := { v <- log2(tpm + 1); if (sd(v) > 0) (v - mean(v)) / sd(v) else 0 }, by = gene_lab]   # within-gene, as FUMA GENE2FUNC
g <- ggplot(TPM, aes(tissue, gene_lab, fill = pmax(-3, pmin(3, z)))) + geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-3, 3),
                       name = "Expression,\nz within gene\n(log2 TPM + 1)") +
  geom_vline(xintercept = length(key_t) + 0.5, colour = "black", linewidth = 0.6) +
  labs(x = NULL, y = NULL, caption = "GTEx v8 median TPM, scaled within each gene (red = the gene's highest tissues). Left of the black line: kidney, liver, gut and bladder. L = FUMA locus.") +
  theme_minimal(base_size = 7) + theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid = element_blank())
ggsave(file.path(OUTD, "spare_genes_gtex_heatmap.png"), g, width = 10, height = 1.5 + 0.13 * nlevels(TPM$gene_lab), dpi = 200, limitsize = FALSE)
cat("done\n")
