message("### D2 per-iteration feature selection ###")

library(methylKit)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
iter <- suppressWarnings(as.integer(args[1]))
if (length(args) < 1L || is.na(iter) || iter < 1L) {
  stop("Supply a positive iteration number as the first argument.")
}

workdir <- Sys.getenv(
  "CH2_WORKDIR",
  unset = normalizePath(getwd(), winslash = "/", mustWork = FALSE)
)
tmpdir <- file.path(workdir, "tmp")
feature_dir <- file.path(workdir, "output", "featureSelection")

corrected_file <- file.path(
  tmpdir,
  paste0("hatch_trainingSamples_PQLseqOutput_DiffMeth_Corrected_iter", iter, ".RDS")
)
methDiffObj <- readRDS(corrected_file)
methDiffData <- getData(methDiffObj)

required_columns <- c("chr", "start", "end", "qvalue", "meth.diff")
if (!all(required_columns %in% names(methDiffData))) {
  stop("Corrected differential-methylation data is missing required columns.")
}

top_qVals <- methDiffData %>%
  slice_min(order_by = qvalue, prop = 0.001) %>%
  mutate(CpG_pos = paste0(chr, ".", start, ".", end))

top_diffMeth <- methDiffData %>%
  mutate(diffMeth = abs(meth.diff)) %>%
  slice_max(order_by = diffMeth, prop = 0.001) %>%
  mutate(CpG_pos = paste0(chr, ".", start, ".", end))

stageOneFeatures <- intersect(top_qVals$CpG_pos, top_diffMeth$CpG_pos)
dir.create(feature_dir, recursive = TRUE, showWarnings = FALSE)
feature_file <- file.path(
  feature_dir,
  paste0("hatch_trainingSamples_filteredSites_iter", iter, ".csv")
)
write.csv(
  data.frame(CpG_pos = stageOneFeatures),
  feature_file,
  row.names = FALSE
)

message(
  "Selected ", length(stageOneFeatures),
  " stage-one features for iteration ", iter, "; saved to ", feature_file
)
