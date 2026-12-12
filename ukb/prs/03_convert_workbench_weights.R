# Converts the All of Us LDpred2-auto weights fitted on the Researcher Workbench (08_ldpred2_weights.ipynb,
# Parts C and D) to the layout 05_score_ldpred2_rap.sh reads. afr / amr / eas were fitted with 1000 Genomes
# LD of the same ancestry.
# In : ldpred2_aou_{eur,afr,amr,eas}_weights_workbench.txt (aggregate weights: ID A1 BETA,
#      ID = chrN:pos:REF:ALT): the workbench bucket's data/ldpred2/ldpred2_aou_<anc>_weights.txt, saved
#      under this name and uploaded to the RAP
# Out: ldpred2_aou_{eur,afr,amr,eas}_weights.txt (CHR POS A1 A0 BETA, GRCh38)
# Run: on the UK Biobank RAP, Rscript 03_convert_workbench_weights.R (in the working directory holding the inputs)
suppressMessages(library(data.table))
for (src in c("eur", "afr", "amr", "eas")) {
  f_in  <- sprintf("ldpred2_aou_%s_weights_workbench.txt", src)
  f_out <- sprintf("ldpred2_aou_%s_weights.txt", src)
  if (!file.exists(f_in)) { cat(src, ": ", basename(f_in), " not found -- download it from the workbench first\n", sep = ""); next }
  w  <- fread(f_in)
  id <- tstrsplit(w$ID, ":", fixed = TRUE)            # chrN : pos : REF : ALT
  ref <- toupper(id[[3]]); alt <- toupper(id[[4]]); a1 <- toupper(w$A1)
  ok <- a1 == ref | a1 == alt
  out <- data.table(CHR = as.integer(sub("^chr", "", id[[1]])), POS = as.integer(id[[2]]),
                    A1 = a1, A0 = ifelse(a1 == alt, ref, alt), BETA = as.numeric(w$BETA))[ok]
  fwrite(out, f_out, sep = "\t")
  cat(sprintf("%s: %s weights -> %s (%d dropped: A1 not REF or ALT)\n",
              src, format(nrow(out), big.mark = ","), basename(f_out), sum(!ok)))
}
