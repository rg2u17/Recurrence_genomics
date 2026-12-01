# Pre-specified look-up: occurrence loci tested in the All of Us recurrence GWAS (uncorrected pooled SPARE scan),
# per locus at Bonferroni 0.05/n, with the sign test and the weighted slope over all loci (R/gwas_lookup.R).
# Outputs (DIR_FIGURES/gwas/): loci_meta_xaou_ivw_ldsc.csv, loci_meta_12cohort_ivw_ldsc_fuma.csv (the locus sets),
# newma_occ_loci_in_recurrence.csv (per locus), newma_occ_loci_in_recurrence_tests.csv and _tests_noUMOD.csv.
# Run from summary_stats/reporting/: Rscript table_occurrence_loci_in_recurrence.R
source("R/gwas_helpers.R")
source("R/gwas_lookup.R")

fwrite(xaou_ldsc_leads, file.path(OUT, "loci_meta_xaou_ivw_ldsc.csv"))
fwrite(nm_ldsc_fuma, file.path(OUT, "loci_meta_12cohort_ivw_ldsc_fuma.csv"))
fwrite(NEWMA_REC, file.path(OUT, "newma_occ_loci_in_recurrence.csv"))
fwrite(NEWMA_REC_TEST, file.path(OUT, "newma_occ_loci_in_recurrence_tests.csv"))
fwrite(NEWMA_REC_NOUMOD, file.path(OUT, "newma_occ_loci_in_recurrence_tests_noUMOD.csv"))
