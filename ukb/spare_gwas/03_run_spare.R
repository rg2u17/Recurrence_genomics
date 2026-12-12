# UK Biobank SPARE GWAS, step 3 of 3: the recurrent-event scan, with the same settings as the All of
# Us runner (aou/notebooks/03_spare_gwas.ipynb) so the summary statistics can be meta-analysed.
# Runs on the RAP (JupyterLab R kernel or RStudio) after steps 1 and 2.
# In : obj_null_ukb_<anc>.rds (step 1) and ukb_spare_chr{1..22}.bed/.bim/.fam (step 2), fetched from
#      spare_gwas_ukb/ with dx download.
# Output: spare_ukb_<anc>_chr{1..22}.txt (per chromosome), combined into spare_ukb_<anc>.txt.gz: per-variant
# SPARE summary statistics (Chr, SNP = chr:pos:REF:ALT, A1, A2, BP, MAF, pSPA, pMG, log_HR_approx, ...);
# aggregate results, uploaded to spare_gwas_ukb/.
# Run: Rscript 03_run_spare.R

suppressMessages({ library(data.table); library(parallel) })
if (!requireNamespace("SPARE", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("JasperHof/SPARE")
}
suppressMessages(library(SPARE))

PROJ_FOLDER <- "spare_gwas_ukb"   # RAP project folder holding the outputs of steps 1 and 2
ANC      <- "eur"
MIN_MAF  <- 0.01           # as AoU
SPARE_MEM_MB <- 8192      # SPARE.bed's working memory per chromosome
LOCAL_BED <- file.path(tempdir(), "bed")   # BEDs are downloaded here: SPARE re-reads them, and the
                                           # network mount (/mnt/project) is slow and fragile for that
# Parallel chromosomes capped by MEMORY, not just cores: 22 x 8 GB at once would
# exhaust most instances. Allow ~1.5x SPARE's working memory per job.
.mem_mb <- as.numeric(gsub("[^0-9]", "", grep("^MemAvailable", readLines("/proc/meminfo"), value = TRUE))) / 1024   # kB -> MB
stopifnot(is.finite(.mem_mb), .mem_mb > 0)
CORES    <- max(1L, min(detectCores() - 1L, floor(.mem_mb / (1.5 * SPARE_MEM_MB)), 22L))
cat(sprintf("running up to %d chromosomes at once (%.0f GB available)\n", CORES, .mem_mb / 1024))

# Fetched with dx download, not read from /mnt/project: the mount is a snapshot
# from session start, so files written since (step 1's model, step 2's BEDs) may
# be missing from it.
.dx_get <- function(remote, dest) {
  if (file.exists(dest)) return(invisible(dest))
  if (system2("dx", c("download", shQuote(remote), "-o", shQuote(dest), "-f"), stdout = FALSE) != 0)
    stop("could not download ", remote)
  invisible(dest)
}
.proj <- paste0("/", PROJ_FOLDER)
null_rds <- sprintf("obj_null_ukb_%s.rds", ANC)     # local copy if step 1 ran in this session
obj.null <- readRDS(.dx_get(paste0(.proj, "/", null_rds), null_rds))
dir.create(LOCAL_BED, showWarnings = FALSE, recursive = TRUE)
for (chr in 1:22) for (ext in c(".bed", ".bim", ".fam")) {
  f <- sprintf("ukb_spare_chr%d%s", chr, ext)
  .dx_get(paste0(.proj, "/bed/", f), file.path(LOCAL_BED, f))
}
# step 2 must have written numeric chromosome codes (--output-chr 26)
stopifnot(grepl("^[0-9]+\t", readLines(file.path(LOCAL_BED, "ukb_spare_chr1.bim"), n = 1)))

# One chromosome per worker (forked; Linux).
run_chr <- function(chr) {
  out <- sprintf("spare_ukb_%s_chr%d", ANC, chr)
  t0 <- Sys.time()
  SPARE.bed(bedfile = file.path(LOCAL_BED, sprintf("ukb_spare_chr%d", chr)),
            gIDs = obj.null$IDs, obj.null = obj.null, output.file = out,
            min.maf = MIN_MAF, missing.cutoff = 0.05, p.cutoff = 0.001,
            memory = SPARE_MEM_MB, maxchunksize = 5e5)
  sprintf("chr%d: %.1f min", chr, as.numeric(Sys.time() - t0, units = "mins"))
}
res <- mclapply(1:22, function(c) tryCatch(run_chr(c), error = function(e) paste0("chr", c, " FAILED: ", conditionMessage(e))),
                mc.cores = CORES)
print(unlist(res))
if (any(grepl("FAILED", unlist(res)))) stop("one or more chromosomes failed -- see above")

# ---- combine, check, compress --------------------------------------------------
ss <- rbindlist(lapply(1:22, function(c) fread(sprintf("spare_ukb_%s_chr%d.txt", ANC, c))))
pcol <- if ("pSPA" %in% names(ss)) "pSPA" else "pMG"
p <- ss[[pcol]]; p <- p[is.finite(p) & p > 0 & p <= 1]
lambda <- median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
cat(sprintf("UKB SPARE (%s): %s variants | lambda_GC %.3f | p < 5e-8: %d | p < 1e-5: %d | min p %.2g\n",
            toupper(ANC), format(nrow(ss), big.mark = ","), lambda, sum(p < 5e-8), sum(p < 1e-5), min(p)))
f <- sprintf("spare_ukb_%s.txt", ANC)
fwrite(ss, f, sep = "\t"); system2("gzip", c("-f", f))
system2("dx", c("rm", "-a", shQuote(paste0("spare_gwas_ukb/", f, ".gz"))), stdout = FALSE, stderr = FALSE)
if (system2("dx", c("upload", paste0(f, ".gz"), "--path", "spare_gwas_ukb/", "--parents", "--brief")) != 0)
  stop("dx upload failed")
cat(sprintf("wrote and uploaded %s.gz (aggregate results)\n", f))
