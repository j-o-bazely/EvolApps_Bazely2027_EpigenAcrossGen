
###          A. Generate LOGGO Training Subsets                 ###

## Date: 30.10.2026
## Author: James B

## Description:
##  This script generates training subsets for Leave-One-Maternal-
##  Group-Out (LOGGO) DMS identification.
##  Each iteration excludes one maternal group and its associated
##  hatchlings from the DMA training dataset.


#### Environment Preparation ####

library(dplyr)

## Set paths ##
workdir <- Sys.getenv(
  "CH2_WORKDIR",
  unset = normalizePath(getwd(), winslash = "/", mustWork = FALSE)
)

iterdir <- file.path(workdir, "tmp", "iterationData")
dir.create(iterdir, recursive = TRUE, showWarnings = FALSE)


#### Generate LOGGO Subsets ####

## Load metadata ##
meta <- read.csv(
  file.path(iterdir, "hatch_masterSplit_training_metadata.csv")
)

## Create metadata for hatchlings ##
meta_clean_hatch <- meta |>
  dplyr::select(
    Sample,
    Mother,
    maternal_infection_status,
    parasiteFactor
  )

## Create unique metadata for mothers ##
meta_clean_mother <- meta_clean_hatch |>
  distinct(Mother, .keep_all = TRUE) |>
  arrange(Mother)

#### Data Integrity Checks ####

## Check: Are sample IDs unique? ##
if (anyDuplicated(meta_clean_hatch$Sample)) {
  stop("ERROR: Duplicate sample IDs detected in metadata.")
}

## Check: Are maternal group IDs present? ##
if (anyNA(meta_clean_hatch$Mother)) {
  stop("ERROR: Missing maternal group IDs detected.")
}

## Check: Is infection status consistent within mothers? ##
mother_status_check <- meta_clean_hatch |>
  group_by(Mother) |>
  summarise(
    n_status = n_distinct(maternal_infection_status),
    .groups = "drop"
  )

if (any(mother_status_check$n_status > 1)) {
  stop("ERROR: Inconsistent infection status within maternal groups.")
}


#### Generate LOGGO Training Subsets ####

## Define iterations ##
iterations <- seq_len(nrow(meta_clean_mother))

## Initialise iteration lookup ##
LOGGO_lookup <- data.frame(
  Iteration = iterations,
  Heldout_Mother = meta_clean_mother$Mother[iterations]
)

## Generate training subsets ##
for (iteration in iterations) {

  ## Identify maternal group to exclude ##
  heldout_mother <- meta_clean_mother$Mother[iteration]

  ## Generate training subset ##
  training_subset <- meta_clean_hatch |>
    filter(Mother != heldout_mother)

  #### Data Integrity Checks ####

  ## Check: Are all remaining maternal groups represented? ##
  if (n_distinct(training_subset$Mother) !=
      nrow(meta_clean_mother) - 1) {
    stop(paste(
      "ERROR: Incorrect number of maternal groups in iteration",
      iteration
    ))
  }

  ## Check: Has the held-out maternal group been excluded? ##
  if (heldout_mother %in% training_subset$Mother) {
    stop(paste(
      "ERROR: Held-out maternal group remains in training data",
      "for iteration", iteration
    ))
  }

  #### Write Training Metadata ####

  ## Save training metadata ##
  write.csv(
    training_subset,
    file.path(
      iterdir,
      paste0("hatch_trainingSamples_metadata_iter", iteration, ".csv")
    ),
    row.names = FALSE
  )
}

#### Save LOGGO Lookup ####

## Save iteration-to-maternal-group lookup ##
write.csv(
  LOGGO_lookup,
  file.path(iterdir, "LOGGO_iteration_lookup.csv"),
  row.names = FALSE
)
