# LDpred2-auto on KSD vs no-KSD (occurrence) GWAS summary statistics, for scoring UK Biobank:
#   eur  All of Us v9 European GWAS (chr*_eur.KSD.glm.logistic.hybrid.gz, plink2 --glm)
#   ukb  UK Biobank European WGS GWAS (plink_wgs_ksd_no_ksd_gwas_add.txt.gz, plink2 --glm, OR);
#        in-sample when scoring UK Biobank
# Uses summary statistics and the public LD reference only (Prive et al., HapMap3, European UK Biobank LD
# with independent blocks; figshare 19213299, downloaded once into WORK); needs ~64 GB RAM and ~40 GB disk.
# Same LD reference, QC, chains and convergence filter as 08_ldpred2_weights.ipynb.
# Out: ldpred2_aou_eur_weights.txt, ldpred2_ukb_eur_weights.txt (CHR POS A1 A0 BETA, GRCh38,
#      A1 = effect allele; read by 05_score_ldpred2_rap.sh from the working directory, else from the project)
#      and ldpred2_params_aou_to_ukb.csv (h2, p, chains), all in the working directory
# Run: on the UK Biobank RAP, Rscript 04_fit_ldpred2_local.R (in the working directory holding the GWAS files)
SOURCES <- c("eur", "ukb")                # fitted in this order; drop one to skip it
COUNTS  <- list(eur    = c(cases = 21145, controls = 279706),
                ukb    = c(cases = 11344, controls = 468977))
WORK    <- "ldpred2_work"
OUT_W   <- function(src) c(eur    = "ldpred2_aou_eur_weights.txt",
                           ukb    = "ldpred2_ukb_eur_weights.txt")[[src]]
OUT_P   <- "ldpred2_params_aou_to_ukb.csv"
NCORES <- max(1L, parallel::detectCores() - 2L)
LDREF_MAP_URL <- "https://ndownloader.figshare.com/files/36360900"   # map.rds
LDREF_ZIP_URL <- "https://ndownloader.figshare.com/files/36363087"   # ldref_with_blocks.zip, 7.7 GB

for (.p in c("bigsnpr", "data.table", "dplyr", "tidyr", "vctrs", "tibble"))
  if (!requireNamespace(.p, quietly = TRUE)) install.packages(.p, repos = "https://cloud.r-project.org")
suppressMessages({ library(bigsnpr); library(data.table); library(dplyr) })
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
dir.create(dirname(OUT_P), showWarnings = FALSE, recursive = TRUE)

# bigstatsr refuses ncores > 1 while BLAS is itself multi-threaded. One BLAS thread
# in every worker (inherited through the environment), else switch the check off.
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1")
try(bigparallelr::set_blas_ncores(1), silent = TRUE)
options(default.nproc.blas = NULL)
.blas_n <- tryCatch(utils::getFromNamespace("default_nproc_blas", "bigparallelr")(),
                    error = function(e) NA)
if (isTRUE(.blas_n == 1)) options(default.nproc.blas = 1) else
  options(bigstatsr.check.parallel.blas = FALSE)

# ---- LD reference (downloaded once) ----------------------------------------
LDREF <- file.path(WORK, "ldref")
dir.create(LDREF, showWarnings = FALSE)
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
  if (length(f) != 1) stop("expected one LD file for chr", chr, ", found ", length(f))
  f
}

map_ldref <- readRDS(map_rds)
map_ldref$pos <- map_ldref$pos_hg38                  # both GWAS are GRCh38
for (.p in "R.utils") if (!requireNamespace(.p, quietly = TRUE))   # fread on .gz
  install.packages(.p, repos = "https://cloud.r-project.org")

# ---- GWAS summary statistics -> chr pos a1 a0 beta beta_se n_eff -------------
# n_eff for a binary trait, per variant: 4 * N * phi * (1 - phi), phi = case fraction.
read_gwas <- function(src) {
  phi <- COUNTS[[src]][["cases"]] / sum(COUNTS[[src]])
  if (src == "ukb") {
    # plink2 --glm logistic, ADD rows only; A1 = effect allele, OMITTED = the other; OR -> log-odds.
    # fread mangles "#CHROM" / "LOG(OR)_SE" the same way R does: X.CHROM / LOG.OR._SE.
    ss <- fread("plink_wgs_ksd_no_ksd_gwas_add.txt.gz")
    names(ss) <- make.names(sub("^#", "X.", names(ss)))
    if ("TEST" %in% names(ss))    ss <- ss[TEST == "ADD"]
    if ("ERRCODE" %in% names(ss)) ss <- ss[ERRCODE %in% c(".", "")]
    ss <- ss[is.finite(OR) & OR > 0 & is.finite(LOG.OR._SE) & LOG.OR._SE > 0]
    data.frame(chr = suppressWarnings(as.integer(sub("^chr", "", ss$X.CHROM))), pos = as.integer(ss$POS),
               a1 = ss$A1, a0 = ss$OMITTED, beta = log(ss$OR), beta_se = ss$LOG.OR._SE,
               n_eff = 4 * ss$OBS_CT * phi * (1 - phi))
  } else {
    fs <- sprintf("chr%d_eur.KSD.glm.logistic.hybrid.gz", 1:22)
    if (!all(file.exists(fs))) stop("missing: ", paste(basename(fs[!file.exists(fs)]), collapse = ", "))
    ss <- rbindlist(lapply(fs, fread, select = c("#CHROM", "POS", "A1", "OMITTED", "TEST",
                                                  "OBS_CT", "BETA", "SE", "ERRCODE")))
    setnames(ss, "#CHROM", "CHROM")
    # A1 = effect allele (REF in some rows, ALT in others), OMITTED = the other; BETA = log-odds
    ss <- ss[TEST == "ADD" & ERRCODE %in% c(".", "") & is.finite(BETA) & is.finite(SE) & SE > 0]
    data.frame(chr = suppressWarnings(as.integer(sub("^chr", "", ss$CHROM))), pos = as.integer(ss$POS),
               a1 = ss$A1, a0 = ss$OMITTED, beta = ss$BETA, beta_se = ss$SE,
               n_eff = 4 * ss$OBS_CT * phi * (1 - phi))
  }
}

fit_one <- function(src) {
  cat(sprintf("\n================ %s ================\n", src))
  sumstats <- read_gwas(src)
  sumstats <- sumstats[!is.na(sumstats$chr) & sumstats$chr %in% 1:22 & is.finite(sumstats$n_eff), ]
  .miss <- setdiff(1:22, unique(sumstats$chr))
  if (length(.miss)) stop(src, " GWAS has no variants on chr ", paste(.miss, collapse = ","))
  n_all <- nrow(sumstats)
  cat(sprintf("GWAS: %s variants | %s cases, %s controls | n_eff at full N %.0f\n",
              format(n_all, big.mark = ","), format(COUNTS[[src]][["cases"]], big.mark = ","),
              format(COUNTS[[src]][["controls"]], big.mark = ","),
              4 / (1 / COUNTS[[src]][["cases"]] + 1 / COUNTS[[src]][["controls"]])))

  # HapMap3 positions only BEFORE snp_match: it refuses to run under 20% matched.
  sumstats <- sumstats[vctrs::vec_in(sumstats[, c("chr", "pos")],
                                     data.frame(chr = map_ldref$chr, pos = map_ldref$pos)), ]
  info_snp <- tibble::as_tibble(snp_match(sumstats, map_ldref))
  info_snp <- tidyr::drop_na(info_snp, beta, beta_se, n_eff, af_UKBB, ld)

  # QC: summary-statistic SD against the reference-panel SD
  sd_ldref <- with(info_snp, sqrt(2 * af_UKBB * (1 - af_UKBB)))
  sd_ss    <- with(info_snp, 2 / sqrt(n_eff * beta_se^2 + beta^2))
  is_bad   <- sd_ss < (0.5 * sd_ldref) | sd_ss > (sd_ldref + 0.1) | sd_ss < 0.05 | sd_ldref < 0.05
  df_beta  <- info_snp[!is_bad, ]
  print(data.frame(step = c("GWAS variants", "at HapMap3 positions", "matched to the LD reference",
                            "removed by SD QC", "used by LDpred2"),
                   n = c(n_all, nrow(sumstats), nrow(info_snp), sum(is_bad), nrow(df_beta))),
        row.names = FALSE)
  if (nrow(df_beta) < 2e5) stop(src, ": only ", nrow(df_beta), " variants left after QC")

  # genome-wide LD as one SFBM
  tmp <- tempfile(tmpdir = WORK)
  for (chr in 1:22) {
    ind.chr  <- which(df_beta$chr == chr)
    ind.chr2 <- df_beta$`_NUM_ID_`[ind.chr]
    ind.chr3 <- match(ind.chr2, which(map_ldref$chr == chr))
    corr_chr <- readRDS(ld_path(chr))[ind.chr3, ind.chr3]
    if (chr == 1) corr <- as_SFBM(corr_chr, tmp, compact = TRUE) else corr$add_columns(corr_chr, nrow(corr))
  }
  cat(sprintf("LD matrix on disk: %.1f GB\n", file.size(corr$sbk) / 1024^3))

  # LDpred2-auto
  ldsc <- with(df_beta, snp_ldsc(ld, ld_size = nrow(map_ldref), chi2 = (beta / beta_se)^2,
                                 sample_size = n_eff, ncores = NCORES))
  print(ldsc)
  h2_init <- if (is.finite(ldsc[["h2"]]) && ldsc[["h2"]] > 0) ldsc[["h2"]] else 0.01
  set.seed(1)
  multi_auto <- snp_ldpred2_auto(corr, df_beta, h2_init = h2_init,
                                 vec_p_init = seq_log(1e-4, 0.2, length.out = 30),
                                 allow_jump_sign = FALSE, shrink_corr = 0.95, ncores = NCORES)
  range_chain <- sapply(multi_auto, function(auto) diff(range(auto$corr_est)))
  keep <- which(range_chain > (0.95 * quantile(range_chain, 0.95, na.rm = TRUE)))
  if (!length(keep)) stop(src, ": no LDpred2-auto chain passed the convergence filter")
  beta_auto <- rowMeans(sapply(multi_auto[keep], function(auto) auto$beta_est))
  unlink(c(corr$sbk, paste0(tmp, "*")))                 # free the disk before the next source

  # weights: GRCh38 position + alleles; IDs are matched on the RAP.
  # beta is relative to df_beta$a1 (snp_match re-signs to the reference alleles).
  w <- data.frame(CHR = df_beta$chr, POS = df_beta$pos, A1 = df_beta$a1, A0 = df_beta$a0, BETA = beta_auto)
  w <- w[is.finite(w$BETA) & w$BETA != 0, ]
  fwrite(w, OUT_W(src), sep = "\t")
  cat(sprintf("wrote %s weights -> %s\n", format(nrow(w), big.mark = ","), OUT_W(src)))

  data.frame(
    source = src,
    gwas = c(eur    = "All of Us v9 KSD vs no KSD, European (plink2 --glm)",
             ukb    = "UK Biobank European WGS KSD vs no KSD (plink2 --glm)")[[src]],
    target = "UK Biobank", in_sample_ukb = src == "ukb", ld_reference = "Prive HapMap3, European UKB, with blocks",
    n_cases = COUNTS[[src]][["cases"]], n_controls = COUNTS[[src]][["controls"]],
    gwas_variants = n_all, matched_ldref = nrow(info_snp), removed_sd_qc = sum(is_bad),
    n_variants = nrow(df_beta), ldsc_h2 = ldsc[["h2"]], ldsc_h2_se = ldsc[["h2_se"]],
    ldsc_intercept = ldsc[["int"]], chains = length(multi_auto), chains_kept = length(keep),
    h2_auto = stats::median(sapply(multi_auto[keep], `[[`, "h2_est")),
    p_auto  = stats::median(sapply(multi_auto[keep], `[[`, "p_est")))
}

params <- do.call(rbind, lapply(SOURCES, fit_one))
print(params)
write.csv(params, OUT_P, row.names = FALSE)
cat("\nupload", paste(basename(sapply(SOURCES, OUT_W)), collapse = ", "),
    "to the RAP and run 05_score_ldpred2_rap.sh there.\n")
