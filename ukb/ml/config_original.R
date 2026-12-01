## config_original.R: the original UK Biobank recurrence definition.
## Sourced after config.R when ML_SIDE_CONFIG=config_original.R. Reads the grid-analysis
## hand-offs in original/ and writes the *_original folders, both in the working directory.
cfg$REC_DIR      <- "original"
cfg$INPUTS_DIR   <- "inputs_original"   # local copy of the hand-offs
cfg$CACHE_DIR    <- "cache_original"
cfg$ML_CACHE_DIR <- "ml_cache_original"
cfg$OUT_DIR      <- "outputs_original"
cfg$DL_CKPT_DIR  <- file.path("outputs_original", "dl_checkpoints")
# Prediction instability runs outside the knit (R/run_instability_set.R).
cfg$RUN_INSTABILITY     <- FALSE
# PRS threshold fixed at p < 0.001 for both definitions.
cfg$PRS_FIXED_THRESHOLD <- "0.001"
