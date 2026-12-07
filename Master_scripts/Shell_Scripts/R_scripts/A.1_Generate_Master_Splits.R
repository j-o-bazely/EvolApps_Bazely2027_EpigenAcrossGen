###          A. Generate Training & Validation Splits               ###

## Date: 29.10.2026
## Author: James B

## Description:
##  This script dictates the samples which will make up the training
##  and validation subsets for each iteration.


#### Environment Preparation ####
library(dplyr)

## Set paths ##
workdir <- Sys.getenv(
  "CH2_WORKDIR",
  unset = normalizePath(getwd(), winslash = "/", mustWork = FALSE)
)

iterdir <- file.path(workdir, "tmp", "iterationData")
dir.create(iterdir, recursive = TRUE, showWarnings = FALSE)


#### Generate Training and Validation Splits ####

## Load metadata ##
meta <- read.csv(file.path(workdir, "input", "hatch_metadata.csv"))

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
  distinct(Mother, .keep_all = TRUE)

## Check: Are sample IDs unique? ##
if (anyDuplicated(meta_clean_hatch$Sample)) {
  stop("ERROR: Duplicate sample IDs detected in metadata.")
}


#### Generate Splits ####

## Set seed for reproducibility ##
set.seed(123)

## Identify mothers by infection status ##
infected_mothers <- which(
    meta_clean_mother$maternal_infection_status == "yes"
)

uninfected_mothers <- which(
    meta_clean_mother$maternal_infection_status == "no"
)

## Randomly select 2 mothers from each status for validation ##
validation_index <- c(
    sample(infected_mothers, 2),
    sample(uninfected_mothers, 2)
)

## Assign remaining mothers to training ##
train_index <- setdiff(
    seq_len(nrow(meta_clean_mother)),
    validation_index
)

## Retrieve mother IDs ##
train_mothers <- meta_clean_mother$Mother[train_index]
validation_mothers <- meta_clean_mother$Mother[validation_index]

## Retrieve associated hatchlings ##
train <- meta_clean_hatch[
    meta_clean_hatch$Mother %in% train_mothers,,
    drop = FALSE
    ]

validation <- meta_clean_hatch[
    meta_clean_hatch$Mother %in% validation_mothers,,
    drop = FALSE
    ]


#### Data Integrity Checks ####

## Check: Do sample IDs overlap? ##
if (length(intersect(train$Sample, validation$Sample)) > 0) {
stop(
  paste(
    "ERROR: Overlapping sample IDs detected in iteration",
    iteration
  )
)
}

## Check: Do mother IDs overlap? ##
if (length(intersect(train$Mother, validation$Mother)) > 0) {
stop(
  paste(
    "ERROR: Overlapping mother IDs detected in iteration",
    iteration
  )
)
}

## Check: Are both target classes represented? ##
if (
length(unique(train$parasiteFactor)) < 2 ||
length(unique(validation$parasiteFactor)) < 2
) {
stop(
  paste(
    "ERROR: Both parasiteFactor classes are not represented",
    "in training and validation data for iteration",
    iteration
  )
)
}


#### Write Metadata ####

## Save training metadata ##
write.csv(
  train,
  file.path(
    paste0(iterdir,"/hatch_masterSplit_training_metadata.csv")),
  row.names = FALSE)


## Save validation metadata ##
write.csv(
  validation,
  file.path(
    paste0(iterdir, "/hatch_masterSplit_validation_metadata.csv")),
  row.names = FALSE
  )
