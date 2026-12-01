## config_icd_pair.R: the ICD-pair UK Biobank recurrence definition (each hospital ICD code paired
## with its own date by array position). Sourced after config.R when ML_SIDE_CONFIG=config_icd_pair.R.
## Reads the grid-analysis hand-offs in icd_pair/ and writes the *_icd_pair folders, both in the working
## directory.
cfg$REC_DIR      <- "icd_pair"
cfg$INPUTS_DIR   <- "inputs_icd_pair"   # local copy of the hand-offs
cfg$CACHE_DIR    <- "cache_icd_pair"
cfg$ML_CACHE_DIR <- "ml_cache_icd_pair"
cfg$OUT_DIR      <- "outputs_icd_pair"
cfg$DL_CKPT_DIR  <- file.path("outputs_icd_pair", "dl_checkpoints")
# Prediction instability runs outside the knit (R/run_instability_set.R).
cfg$RUN_INSTABILITY <- FALSE
# PRS threshold fixed at p < 0.001 for both definitions.
cfg$PRS_FIXED_THRESHOLD <- "0.001"
