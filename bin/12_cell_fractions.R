#!/usr/bin/env Rscript
# 12_cell_fractions.R -- seven blood-cell fractions per sample with EpiDISH (RPC,
# centDHSbloodDMC.m reference; Teschendorff et al. 2017), from the beta values
# that 12_prepare_ml_inputs.py writes at the reference CpGs.
#   Rscript bin/12_cell_fractions.R DATA_DIR
# writes DATA_DIR/cell_fractions_epidish_rpc.csv; with --export-ref, writes the
# reference matrix to DATA_DIR/epidish_centDHSbloodDMC.csv for the Python step.
suppressMessages(library(EpiDISH))
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]
data(centDHSbloodDMC.m)
if ("--export-ref" %in% args) {
  write.csv(centDHSbloodDMC.m, file.path(d, "epidish_centDHSbloodDMC.csv"))
  quit(save = "no")
}
B <- as.matrix(read.csv(file.path(d, "beta_refprobes.csv"), row.names = 1, check.names = FALSE))
set.seed(1)
fr <- epidish(beta.m = B, ref.m = centDHSbloodDMC.m, method = "RPC")$estF
write.csv(fr, file.path(d, "cell_fractions_epidish_rpc.csv"))
cat("EpiDISH", as.character(packageVersion("EpiDISH")), ":", nrow(fr), "samples,",
    nrow(B), "of", nrow(centDHSbloodDMC.m), "reference CpGs\n")
