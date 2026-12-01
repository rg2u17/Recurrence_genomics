# LDpred2-auto on the Updated MA with UK Biobank left out (EUR IVW of All of Us EUR + FinnGen R12 + MVP EUR,
# LDSC-corrected), for scoring UK Biobank: the UK Biobank counterpart of the All of Us leave-AoU-out score
# (08_ldpred2_weights.ipynb Part C). Same LD reference (Prive HapMap3, European UKB, with blocks), SD QC, n_eff
# from NEFF, 30 chains with p_init log-spaced 1e-4 to 0.2, shrink 0.95, no sign jumps, chain filter and mean of
# the kept chains. Uses summary statistics and the public LD reference only.
# In : newma_xukb_ldsc_eur_ldpred2.txt.gz (from summary_stats/prs_weights), in the working directory
# Out: ldpred2_newma_xukb_ldsc_eur_weights.txt (CHR POS A1 A0 BETA, GRCh38, A1 = effect allele) and
#      ldpred2_params_newma_xukb.csv (h2, p, chains), in the working directory
# Run: on the UK Biobank RAP (>= 64 GB RAM, >= 80 GB disk, e.g. mem3_ssd1_v2_x16), in the working directory
#      holding the input: Rscript 06_fit_ldpred2_newma_xukb_rap.R, then bash 07_score_newma_xukb_rap.sh
for (.p in c("bigsnpr", "data.table", "dplyr", "tidyr", "vctrs", "tibble", "R.utils"))
  if (!requireNamespace(.p, quietly = TRUE)) install.packages(.p, repos = "https://cloud.r-project.org")
suppressMessages({ library(bigsnpr); library(data.table); library(dplyr) })

SS_NAME <- "newma_xukb_ldsc_eur_ldpred2.txt.gz"
SS <- SS_NAME
if (is.na(SS) || !file.exists(SS)) stop(SS_NAME, " not found -- place it in the working directory")
COUNTS <- c(cases = 21145 + 12999 + 33224, controls = 279706 + 486185 + 401930)   # AoU EUR + FinnGen R12 + MVP EUR
WORK   <- normalizePath(Sys.getenv("WORK", "ldpred2_work"), mustWork = FALSE)
OUT_W  <- "ldpred2_newma_xukb_ldsc_eur_weights.txt"
OUT_P  <- "ldpred2_params_newma_xukb.csv"
NCORES <- max(1L, parallel::detectCores() - 2L)
LDREF_MAP_URL <- "https://ndownloader.figshare.com/files/36360900"   # map.rds
LDREF_ZIP_URL <- "https://ndownloader.figshare.com/files/36363087"   # ldref_with_blocks.zip, 7.7 GB
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)

# one BLAS thread per worker (as 04_fit_ldpred2_local.R / 08_ldpred2_weights.ipynb)
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
try(bigparallelr::set_blas_ncores(1), silent = TRUE)
options(default.nproc.blas = NULL)
.blas_n <- tryCatch(utils::getFromNamespace("default_nproc_blas", "bigparallelr")(), error = function(e) NA)
if (isTRUE(.blas_n == 1)) options(default.nproc.blas = 1) else options(bigstatsr.check.parallel.blas = FALSE)

# ---- LD reference (downloaded once into WORK) ----
LDREF <- file.path(WORK, "ldref"); dir.create(LDREF, showWarnings = FALSE)
map_rds <- file.path(LDREF, "map.rds")
if (!file.exists(map_rds)) system2("curl", c("-sSL", "-o", shQuote(map_rds), LDREF_MAP_URL))
if (!length(list.files(LDREF, pattern = "chr22\\.rds$", recursive = TRUE))) {
  zip <- file.path(LDREF, "ldref_with_blocks.zip")
  if (!file.exists(zip) || file.size(zip) < 7.5e9) {
    message("downloading the LD reference (7.7 GB) ...")
    system2("curl", c("-sSL", "-C", "-", "-o", shQuote(zip), LDREF_ZIP_URL))
  }
  utils::unzip(zip, exdir = LDREF); file.remove(zip)
}
ld_path <- function(chr) {
  f <- list.files(LDREF, pattern = paste0("chr", chr, "\\.rds$"), recursive = TRUE, full.names = TRUE)
  if (length(f) != 1) stop("expected one LD file for chr", chr, ", found ", length(f)); f
}
map_ldref <- readRDS(map_rds); map_ldref$pos <- map_ldref$pos_hg38      # the meta is GRCh38

# ---- summary statistics: CHR POS A1 A2 BETA SE NEFF (A1 = effect allele) ----
ss <- fread(SS)[is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(NEFF)]
sumstats <- data.frame(chr = as.integer(sub("^chr", "", ss$CHR)), pos = as.integer(ss$POS),
                       a1 = toupper(ss$A1), a0 = toupper(ss$A2), beta = ss$BETA, beta_se = ss$SE, n_eff = ss$NEFF)
sumstats <- sumstats[!is.na(sumstats$chr) & sumstats$chr %in% 1:22, ]
n_all <- nrow(sumstats)
cat(sprintf("GWAS: %s variants | %s cases, %s controls\n", format(n_all, big.mark = ","),
            format(COUNTS[["cases"]], big.mark = ","), format(COUNTS[["controls"]], big.mark = ",")))
sumstats <- sumstats[vctrs::vec_in(sumstats[, c("chr", "pos")], data.frame(chr = map_ldref$chr, pos = map_ldref$pos)), ]
info_snp <- tidyr::drop_na(tibble::as_tibble(snp_match(sumstats, map_ldref)), beta, beta_se, n_eff, af_UKBB, ld)

# SD QC against the reference panel
sd_ldref <- with(info_snp, sqrt(2 * af_UKBB * (1 - af_UKBB)))
sd_ss    <- with(info_snp, 2 / sqrt(n_eff * beta_se^2 + beta^2))
is_bad   <- sd_ss < (0.5 * sd_ldref) | sd_ss > (sd_ldref + 0.1) | sd_ss < 0.05 | sd_ldref < 0.05
df_beta  <- info_snp[!is_bad, ]
print(data.frame(step = c("GWAS variants", "at HapMap3 positions", "matched to the LD reference", "removed by SD QC", "used by LDpred2"),
                 n = c(n_all, nrow(sumstats), nrow(info_snp), sum(is_bad), nrow(df_beta))), row.names = FALSE)
if (nrow(df_beta) < 2e5) stop("only ", nrow(df_beta), " variants left after QC")

# genome-wide LD as one SFBM
tmp <- tempfile(tmpdir = WORK)
for (chr in 1:22) {
  ind.chr  <- which(df_beta$chr == chr)
  ind.chr3 <- match(df_beta$`_NUM_ID_`[ind.chr], which(map_ldref$chr == chr))
  corr_chr <- readRDS(ld_path(chr))[ind.chr3, ind.chr3]
  if (chr == 1) corr <- as_SFBM(corr_chr, tmp, compact = TRUE) else corr$add_columns(corr_chr, nrow(corr))
}
cat(sprintf("LD matrix on disk: %.1f GB\n", file.size(corr$sbk) / 1024^3))

# LDpred2-auto
ldsc <- with(df_beta, snp_ldsc(ld, ld_size = nrow(map_ldref), chi2 = (beta / beta_se)^2, sample_size = n_eff, ncores = NCORES))
print(ldsc)
h2_init <- if (is.finite(ldsc[["h2"]]) && ldsc[["h2"]] > 0) ldsc[["h2"]] else 0.01
set.seed(1)
multi_auto <- snp_ldpred2_auto(corr, df_beta, h2_init = h2_init, vec_p_init = seq_log(1e-4, 0.2, length.out = 30),
                               allow_jump_sign = FALSE, shrink_corr = 0.95, ncores = NCORES)
range_chain <- sapply(multi_auto, function(auto) diff(range(auto$corr_est)))
keep <- which(range_chain > (0.95 * quantile(range_chain, 0.95, na.rm = TRUE)))
if (!length(keep)) stop("no LDpred2-auto chain passed the convergence filter")
beta_auto <- rowMeans(sapply(multi_auto[keep], function(auto) auto$beta_est))
unlink(c(corr$sbk, paste0(tmp, "*")))

w <- data.frame(CHR = df_beta$chr, POS = df_beta$pos, A1 = df_beta$a1, A0 = df_beta$a0, BETA = beta_auto)
w <- w[is.finite(w$BETA) & w$BETA != 0, ]
fwrite(w, OUT_W, sep = "\t")
cat(sprintf("wrote %s weights -> %s\n", format(nrow(w), big.mark = ","), OUT_W))
params <- data.frame(source = "newma_xukb_ldsc_eur",
  gwas = "Updated MA, UK Biobank left out, EUR IVW (AoU EUR + FinnGen R12 + MVP EUR), LDSC-corrected",
  target = "UK Biobank", ld_reference = "Prive HapMap3, European UKB, with blocks",
  n_cases = COUNTS[["cases"]], n_controls = COUNTS[["controls"]], gwas_variants = n_all, matched_ldref = nrow(info_snp),
  removed_sd_qc = sum(is_bad), n_variants = nrow(df_beta), ldsc_h2 = ldsc[["h2"]], ldsc_h2_se = ldsc[["h2_se"]],
  ldsc_intercept = ldsc[["int"]], chains = length(multi_auto), chains_kept = length(keep),
  h2_auto = stats::median(sapply(multi_auto[keep], `[[`, "h2_est")),
  p_auto  = stats::median(sapply(multi_auto[keep], `[[`, "p_est")))
print(t(params)); write.csv(params, OUT_P, row.names = FALSE)
cat("\nnext: bash 07_score_newma_xukb_rap.sh   (the LD reference in", WORK, "can be deleted)\n")
