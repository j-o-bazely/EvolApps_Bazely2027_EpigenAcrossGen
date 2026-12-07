message("### D3 consensus DMS filtering ###")

####  Environment Preparation  ####
## Load libraries ##
library(methylKit)
library(dplyr)

## Set directories ##
workdir <- Sys.getenv(
  "CH2_WORKDIR",
  unset = normalizePath(getwd(), winslash = "/", mustWork = FALSE)
)
feature_dir <- file.path(workdir, "output", "featureSelection")
output_dir <- file.path(feature_dir, "finalFeatures")

## Set path to reference DMS ##
refDMS <- '~/JamesBazely_phdCode/Ch2/workDir/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_DMS.csv'

## Load per-iteration variance-filtered DMS ##
iterations <- seq_len(25)
feature_files <- file.path(
  feature_dir,
  paste0("hatch_trainingSamples_filteredSites_iter", iterations, ".csv")
)
filtered_sites <- lapply(feature_files, function(file) {
  sites <- read.csv(file, stringsAsFactors = FALSE)$CpG_pos
  if (is.null(sites) || anyNA(sites) || any(!nzchar(sites))) {
    stop("Invalid CpG_pos values in ", file)
  }
  unique(as.character(sites))
})

## Identify frequency of DMS across iterations ##
filtered_sites_frequency <- table(unlist(filtered_sites, use.names = FALSE))

## Keep only those sites which appear in every iteration ##
robust_sites <- names(filtered_sites_frequency[filtered_sites_frequency == 25])

####  Object Preparation  ####
## Load metadata for training samples ##
training_metadata <- read.csv(
  file.path(
    workdir,
    "tmp",
    "iterationData",
    "hatch_masterSplit_training_metadata.csv"
  ),
  stringsAsFactors = FALSE
)

## Prepare metadata ##
required_metadata <- c("Sample", "maternal_infection_status")
training_metadata$Sample <- as.character(training_metadata$Sample)

## Load methylBase object for training data ##
trainingData <- readRDS(file.path(
  workdir,
  "tmp",
  "hatch_masterSplit_trainingSamples_uniteObj.RDS"
))

## Generate percent methylation object ##
trainingDataPercMeth <- percMethylation(trainingData, rowids = TRUE)

## Save object ##
saveRDS(trainingDataPercMeth, 
        file.path(
          workdir,
          "tmp",
          "hatch_masterSplit_trainingSamples_percMeth.RDS"
        ))

####  Variance Filtering  ####

## Identify uninfected samples ##
no_samples <- training_metadata$Sample[
  training_metadata$maternal_infection_status == "no"
]

## Identify infected samples ##
yes_samples <- training_metadata$Sample[
  training_metadata$maternal_infection_status == "yes"
]

## subset for potential DMS biomarkers ##
feature_data <- as.data.frame(
  trainingDataPercMeth[robust_sites, , drop = FALSE]
)

feature_data$CpG_pos <- rownames(feature_data)

## Calculate per-treatment variance at these positions ##
feature_data$Variance_no <- apply(
  feature_data[, no_samples, drop = FALSE],
  1,
  var,
  na.rm = TRUE
)
feature_data$Variance_yes <- apply(
  feature_data[, yes_samples, drop = FALSE],
  1,
  var,
  na.rm = TRUE
)

## Identify sites in the bottom 50% of variance ##
no_var <- dplyr::slice_min(
  feature_data,
  order_by = Variance_no,
  prop = 0.5,
  with_ties = FALSE,
  na_rm = TRUE
)$CpG_pos

yes_var <- dplyr::slice_min(
  feature_data,
  order_by = Variance_yes,
  prop = 0.5,
  with_ties = FALSE,
  na_rm = TRUE
)$CpG_pos

## find the intersect of these two groups ##
variance_filtered_sites <- intersect(no_var, yes_var)
if (length(variance_filtered_sites) == 0L) {
  stop("No all-fold DMS remain after variance filtering.")
}

## Load in & prepare reference DMS ##
refDMS_data <- read.csv(refDMS, stringsAsFactors = FALSE, check.names = FALSE)
refDMS_data$DMS <- paste0(refDMS_data$chr, '.', refDMS_data$start, '.', refDMS_data$end)

## Find refined DMS before variance filtering ##
refDMS_sites_preVarFilt <- intersect(robust_sites, refDMS_data$DMS)
refDMS_sites_preVarFilt

## Find refined DMS after variance filtering ##
refDMS_sites_postVarFilt <- intersect(variance_filtered_sites, refDMS_data$DMS)
refDMS_sites_postVarFilt


####  Prepare Finalised Feature Objects ####

## Load validation data ##
validationData <- readRDS(file.path(
  workdir,
  "tmp",
  "hatch_masterSplit_validationSamples_uniteObj.RDS"
))

## Prepare percent methylation data ##
validationDataPercMeth <- percMethylation(validationData, rowids = TRUE)

## Create output directory 
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


#### Save Objects ####
####    CpG CSVs  ####
## Save required objects ##

##    Potential DMS   ##
write.csv(
  data.frame(CpG_pos = robust_sites),
  file.path(output_dir, "hatch_masterSplit_potentialDMS.csv"),
  row.names = FALSE
)

##    Potential DMS variance filtered   ##
write.csv(
  data.frame(CpG_pos = variance_filtered_sites),
  file.path(output_dir, "hatch_masterSplit_potentialDMS_varianceFiltered.csv"),
  row.names = FALSE
)

##    Refined DMS   ##
write.csv(
  data.frame(CpG_pos = refDMS_sites_preVarFilt),
  file.path(output_dir, "hatch_masterSplit_refinedDMS.csv"),
  row.names = FALSE
)

##    Refined DMS variance filtered   ##
write.csv(
  data.frame(CpG_pos = refDMS_sites_postVarFilt),
  file.path(output_dir, "hatch_masterSplit_refinedDMS_varianceFiltered.csv"),
  row.names = FALSE
)

####  Perc Meth Data ####

##    Potential DMS   ##
write.csv(
  trainingDataPercMeth[robust_sites, , drop = FALSE],
  file.path(
    output_dir,
    "hatch_masterSplit_trainingSamples_potentialDMS_percMeth.csv"
  ),
  row.names = TRUE
)
write.csv(
  validationDataPercMeth[robust_sites, , drop = FALSE],
  file.path(
    output_dir,
    "hatch_masterSplit_validationSamples_potentialDMS_percMeth.csv"
  ),
  row.names = TRUE
)


##    Potential DMS variance filtered   ##
write.csv(
  trainingDataPercMeth[variance_filtered_sites, , drop = FALSE],
  file.path(
    output_dir,
    "hatch_masterSplit_trainingSamples_potentialDMS_varianceFiltered_percMeth.csv"
  ),
  row.names = TRUE
)
write.csv(
  validationDataPercMeth[variance_filtered_sites, , drop = FALSE],
  file.path(
    output_dir,
    "hatch_masterSplit_validationSamples_potentialDMS_varianceFiltered_percMeth.csv"
  ),
  row.names = TRUE
)


##    Refined DMS   ##
write.csv(
  trainingDataPercMeth[refDMS_sites_preVarFilt, , drop = FALSE],
  file.path(
    output_dir,
    "hatch_masterSplit_trainingSamples_refinedDMS_percMeth.csv"
  ),
  row.names = TRUE
)
write.csv(
  validationDataPercMeth[refDMS_sites_preVarFilt, , drop = FALSE],
  file.path(
    output_dir,
    "hatch_masterSplit_validationSamples_refinedDMS_percMeth.csv"
  ),
  row.names = TRUE
)


##    Refined DMS variance filtered   ##
write.csv(
  trainingDataPercMeth[refDMS_sites_postVarFilt, , drop = FALSE],
  file.path(
    output_dir,
    "hatch_masterSplit_trainingSamples_refinedDMS_varianceFiltered_percMeth.csv"
  ),
  row.names = TRUE
)
write.csv(
  validationDataPercMeth[refDMS_sites_postVarFilt, , drop = FALSE],
  file.path(
    output_dir,
    "hatch_masterSplit_validationSamples_refinedDMS_varianceFiltered_percMeth.csv"
  ),
  row.names = TRUE
)
