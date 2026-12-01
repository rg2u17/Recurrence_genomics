# =============================================================================
# 14_fuma_results.R -- clean result tables from the FUMA jobs of the PRIMARY occurrence GWAS (IVW + LDSC)
# -----------------------------------------------------------------------------
# Inputs: FUMA SNP2GENE job (DIR_FUMA/FUMA_job<S2G_JOB>, run on fuma/new_meta_ivw_ldsc_fuma_grch38_6col.txt.gz)
# and GENE2FUNC job (DIR_FUMA/FUMA_gene2func<G2F_JOB>, run on SNP2GENE's mapped genes). Nothing is
# recomputed: FUMA's own loci, mapping, MAGMA and GENE2FUNC results, trimmed and labelled. FUMA positions
# are hg19; each locus also gets its GRCh38 anchor and its label / known-novel call from the labelled
# Manhattan (plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv, 13_manhattan_fuma_style.R).
# Output (DIR_META): fuma_results_job<S2G_JOB>/ (CSV + README.md). Env: S2G_JOB, G2F_JOB, N_GWAS, COHORTS.
# Run from this folder: S2G_JOB=<id> G2F_JOB=<id> Rscript 14_fuma_results.R
# =============================================================================
source("config_local.R"); setwd(DIR_META)
suppressMessages(library(data.table))
FUMA <- DIR_FUMA
S2G_JOB <- Sys.getenv("S2G_JOB", "790327"); G2F_JOB <- Sys.getenv("G2F_JOB", "790496")
N_GWAS <- Sys.getenv("N_GWAS", "2,379,269"); COHORTS <- Sys.getenv("COHORTS", "13")
S2G <- file.path(FUMA, paste0("FUMA_job", S2G_JOB)); G2F <- file.path(FUMA, paste0("FUMA_gene2func", G2F_JOB))
stopifnot(dir.exists(S2G), dir.exists(G2F))
g2f_from <- sub("^snp2geneID=", "", grep("^snp2geneID=", readLines(file.path(G2F, "params.config"), warn = FALSE), value = TRUE))
if (length(g2f_from) && g2f_from != S2G_JOB) stop("GENE2FUNC job ", G2F_JOB, " was run on SNP2GENE ", g2f_from, ", not ", S2G_JOB)
OUT <- paste0("fuma_results_job", S2G_JOB); dir.create(OUT, showWarnings = FALSE)
gsa <- function(f) fread(cmd = sprintf("grep -v '^#' '%s'", f))
w <- function(x, f) { fwrite(x, file.path(OUT, f)); cat(sprintf("%-46s %6d rows\n", f, nrow(x))) }

# ---- loci: FUMA genomic risk loci + our labels ----------------------------------------------------
loci <- fread(file.path(S2G, "GenomicRiskLoci.txt"))
mh <- fread("plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv")[locus != "extra"][, locus := as.integer(locus)]
genes <- fread(file.path(S2G, "genes.txt"))
gl <- genes[, .(GenomicLocus = as.integer(unlist(strsplit(as.character(GenomicLocus), ":")))), by = .(symbol, type)]
gl <- gl[, .(n_mapped_genes = uniqueN(symbol), n_mapped_protein_coding = uniqueN(symbol[type == "protein_coding"]),
             mapped_protein_coding = paste(unique(symbol[type == "protein_coding"]), collapse = ";")), by = GenomicLocus]
L <- loci[, .(locus = GenomicLocus, lead_rsID = rsID, chr, pos_hg19 = pos, p, start_hg19 = start, end_hg19 = end,
              nSNPs, nGWASSNPs, nIndSigSNPs, nLeadSNPs)]
L <- merge(L, mh[, .(locus, pos_grch38 = BP, span_grch38_lo = lo, span_grch38_hi = hi, anchor, fuma_nearest_gene = auto_label,
                     label, drawn, status = fifelse(is.na(known_by) | known_by == "", "novel", "known"), known_by)],
           by = "locus", all.x = TRUE)
L <- merge(L, gl, by.x = "locus", by.y = "GenomicLocus", all.x = TRUE)[order(locus)]
# Loci whose lead could not be placed on GRCh38 (no rsID in the harmonised map) are labelled in the Manhattan by a
# hand-placed peak ("extra" row, GRCh38). Take that row: same chromosome, nearest within 1.5 Mb of the hg19 lead
# (the hg19-GRCh38 offset is under 1 Mb here); an NA label there means unlabelled on purpose.
ex <- fread("plots/primary_ivw_ldsc_12cohort_fuma_manhattan.csv")[locus == "extra"]
for (i in which(is.na(L$pos_grch38))) {
  z <- ex[CHR == L$chr[i] & abs(BP - L$pos_hg19[i]) < 1.5e6]
  if (!nrow(z)) next
  z <- z[which.min(abs(z$BP - L$pos_hg19[i]))]
  set(L, i, c("pos_grch38", "anchor", "label", "drawn", "status", "known_by"),
      list(z$BP, "hand-placed peak", z$label, z$drawn, fifelse(is.na(z$known_by) | z$known_by == "", "novel", "known"), z$known_by))
}
# unlabelled on purpose: not counted as novel loci
L[drawn == FALSE | is.na(label) | label == "", status := "not counted (unlabelled)"]
w(L, "fuma_genomic_risk_loci.csv")

# ---- lead and independent significant SNPs --------------------------------------------------------
w(fread(file.path(S2G, "leadSNPs.txt"))[, .(locus = GenomicLocus, lead_rsID = rsID, chr, pos_hg19 = pos, p,
                                            nIndSigSNPs)], "fuma_lead_snps.csv")
ind <- fread(file.path(S2G, "IndSigSNPs.txt"))
w(ind[, intersect(c("GenomicLocus", "rsID", "chr", "pos", "p", "nSNPs", "nGWASSNPs"), names(ind)), with = FALSE],
  "fuma_independent_significant_snps.csv")

# ---- mapped genes (eQTL mapping; positional mapping was off) --------------------------------------
w(genes[, .(locus = GenomicLocus, symbol, ensg, chr, start_hg19 = start, end_hg19 = end, type, pLI,
            eqtlMapSNPs, eqtlMapminP, eqtlMapminQ, eqtlMapts, eqtlDirection, minGwasP)][order(chr, start_hg19)],
  "fuma_mapped_genes.csv")

# ---- GWAS Catalog associations of the candidate SNPs (kidney-stone and related traits first) ------
gc <- fread(file.path(S2G, "gwascatalog.txt"))
gc <- gc[, .(locus = GenomicLocus, IndSigSNP, catalog_snp = snp, chr, bp_hg19 = bp, trait = Trait, first_author = FirstAuth,
             year = substr(Date, 1, 4), pmid = PMID, reported_gene = ReportedGene, mapped_gene = MappedGene, p = P, or_beta = OrBeta)]
gc[, stone_or_mineral := grepl("kidney stone|nephrolith|urolith|calcul|calcium|phosph|urate|uric|vitamin d|magnes|glomerular|kidney",
                               trait, ignore.case = TRUE)]
w(gc[order(-stone_or_mineral, locus, p)], "fuma_gwascatalog_overlaps.csv")

# ---- MAGMA ----------------------------------------------------------------------------------------
mg <- fread(file.path(S2G, "magma.genes.out"))[!is.na(P)]
mg[, `:=`(threshold = 0.05 / .N)][, bonferroni := P < threshold]
tie <- mg[bonferroni == TRUE, .N, by = P][order(-N)][1]
mg[, magma_fixed_p := bonferroni & P == tie$P & tie$N > 5]   # MAGMA's fixed value where its approximation fails
w(mg[order(P), .(symbol = SYMBOL, ensg = GENE, chr = CHR, start_hg19 = START, stop_hg19 = STOP, nsnps = NSNPS, z = ZSTAT, p = P,
                 bonferroni, magma_fixed_p)], "magma_genes_all.csv")
w(mg[bonferroni == TRUE][order(P), .(symbol = SYMBOL, chr = CHR, nsnps = NSNPS, z = ZSTAT, p = P, magma_fixed_p)],
  "magma_genes_significant.csv")

gs <- gsa(file.path(S2G, "magma.gsa.out")); gs[, threshold := 0.05 / .N][, bonferroni := P < threshold]
# leading genes of each significant set: its members ordered by MAGMA gene p
sg <- readLines(file.path(S2G, "magma.gsa.sets.genes.out")); cur <- NA_character_; mem <- list()
for (l in sg) {
  if (grepl("^# _SET[0-9]+_ +VARIABLE = ", l)) { cur <- sub(" \\(set\\)$", "", sub("^# _SET[0-9]+_ +VARIABLE = ", "", l)); next }
  if (grepl("^_SET[0-9]+_ +ENSG", l)) mem[[length(mem) + 1]] <- list(set = cur, ensg = strsplit(trimws(l), " +")[[1]][2])
}
mem <- rbindlist(mem)[mg[, .(ensg = GENE, SYMBOL, P, bonferroni)], on = "ensg", nomatch = 0][order(set, P)]
# n_sig_genes: members that pass the MAGMA gene-based Bonferroni threshold
lead <- mem[, .(n_members_tested = .N, n_sig_genes = sum(bonferroni), pct_sig_genes = round(100 * mean(bonferroni), 1),
                leading_genes = paste(head(SYMBOL, 8), collapse = ";")), by = set]
gsx <- merge(gs[, .(set = FULL_NAME, ngenes = NGENES, beta = BETA, beta_std = BETA_STD, se = SE, p = P, bonferroni)],
             lead, by = "set", all.x = TRUE)[order(p)]
gsx[, n_sets_tested := nrow(gs)]
w(gsx[bonferroni == TRUE], "magma_genesets_significant.csv")
w(gsx[order(p)][1:200], "magma_genesets_top200.csv")

tis <- rbind(gsa(file.path(S2G, "magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out"))[, level := "54 tissues"],
             gsa(file.path(S2G, "magma_exp_gtex_v8_ts_general_avg_log2TPM.gsa.out"))[, level := "30 general tissue types"], fill = TRUE)
tis[, threshold := 0.05 / .N, by = level][, bonferroni := P < threshold]
w(tis[order(level, P), .(level, tissue = gsub("_", " ", VARIABLE), ngenes = NGENES, beta = BETA, se = SE, p = P, bonferroni)],
  "magma_tissue_gtex_v8.csv")

# ---- GENE2FUNC ------------------------------------------------------------------------------------
g2 <- fread(file.path(G2F, "GS.txt"))
w(g2[adjP < 0.05][order(p), .(category = Category, gene_set = GeneSet, n_genes = N_genes, n_overlap = N_overlap, p, adj_p = adjP,
                              genes)], "gene2func_genesets_fdr.csv")
w(g2[Category == "GWAScatalog" & adjP < 0.05][order(p), .(trait = GeneSet, n_genes = N_genes, n_overlap = N_overlap, p, adj_p = adjP,
                                                          genes)], "gene2func_gwascatalog_traits_fdr.csv")
deg <- rbind(fread(file.path(G2F, "gtex_v8_ts_general_DEG.txt"))[, level := "30 general tissue types"],
             fread(file.path(G2F, "gtex_v8_ts_DEG.txt"))[, level := "54 tissues"])
w(deg[order(level, Category, p), .(level, direction = Category, tissue = gsub("_", " ", GeneSet), n_genes = N_genes,
                                   n_overlap = N_overlap, p, adj_p = adjP)], "gene2func_tissue_deg.csv")
file.copy(file.path(S2G, "params.config"), file.path(OUT, "snp2gene_params.config"), overwrite = TRUE)
file.copy(file.path(G2F, "summary.txt"), file.path(OUT, "gene2func_summary.txt"), overwrite = TRUE)

writeLines(c(
  sprintf("# FUMA results: primary occurrence GWAS (%s-cohort IVW meta, LDSC-corrected)", COHORTS),
  "",
  sprintf("SNP2GENE job %s (FUMA v1.8.2, MAGMA v1.08, GWAS Catalog e0_r2022-11-29; N = %s; 1000 Genomes Phase 3 ALL;", S2G_JOB, N_GWAS),
  sprintf("lead p < 5e-8, r2 0.6 / 0.1, loci merged within 250 kb; MHC excluded; eQTL mapping) and GENE2FUNC job %s", G2F_JOB),
  "(input: SNP2GENE's mapped genes). Written by `14_fuma_results.R`; nothing is recomputed.",
  "",
  "- **Positions**: FUMA's are hg19 (`*_hg19`). `fuma_genomic_risk_loci.csv` adds each locus's GRCh38 anchor and span,",
  "  its Manhattan label and known/novel call (known = a published kidney-stone signal within 250 kb: Lovegrove 2025,",
  "  Cao 2025 or the GWAS Catalog; manually reviewed). `status` = 'not counted (unlabelled)' for the loci left unlabelled;",
  "  they are not counted as novel. Loci whose lead has no GRCh38 rsID take the Manhattan's hand-placed peak.",
  "- **MAGMA genes**: Bonferroni over all genes tested. `magma_fixed_p` = TRUE marks the genes reported with an identical",
  "  p and Z (MAGMA's fixed value where its approximation fails for very strong genes); do not rank these by p.",
  "- **MAGMA gene sets**: `leading_genes` = the set's members in order of MAGMA gene p (top 8).",
  "- **GENE2FUNC**: hypergeometric tests on the mapped genes, FDR (Benjamini-Hochberg). Its tissue (DEG) test does not adjust",
  "  for gene density, so MAGMA's tissue analysis is the one to report."), file.path(OUT, "README.md"))
cat("\nwrote", OUT, "\n")
