####  Ch2.1_dataPreparation.R ####

## Date: 30.03.2026 ##

## Created by: J. Bazely ##

## Description:     ##
##  This code takes in the raw data used for this study and prepares the data   ##
##  for downstream object generation and analysis                               ##



####  Environment Preparation   ####
## Generate required variables ##
workdir <- '~/JamesBazely_phdCode/Ch2/workDir/'                                 
sharedDir <- '/data/SBCS-EizaguirreLab/Turtle_WGBS/04_Bismark_Methylation_Calls/destranded_methylation_calls/Whole_Genome/'

## Load libraries ##
library(methylKit)
library(tidyverse)

####    Data Preparation                        ####
####      Adult Data Preparation                    ####
## Load metadata ##
meta <- read.csv(file.path(datadir, 'combinedMetadata.csv'))
meta_adults <- meta[!duplicated(meta$Mother), ]

## Create vector of adult samples used in this study ##
adultSampleList <- unique(meta$Mother)

## Set paths to the aligned methylation bam files of these samples ##
allBamFiles = list.files(path= sharedDir,
                      pattern = ".CpG_merged.cov.gz",
                      full.names = T,
                      recursive = F)

## Keep only paths to adult files ##
file_ids <- sub(".CpG_merged.cov.gz", "", basename(allBamFiles))
adultBamFiles <- allBamFiles[match(adultSampleList, file_ids)]

## Create names vector for treatment ##
adultInfectionStatus <- ifelse(meta_adults$Cloacal_Parasites == "yes", 1, 0)
names(adultInfectionStatus) <- meta_adults$Mother

## Check that the order of bam files, sample IDs and infection status all match prior to object generation ##
identical(names(adultInfectionStatus), sub(".CpG_merged.cov.gz", "", basename(adultBamFiles)))
identical(names(adultInfectionStatus), adultSampleList)


## Load in bam files into methylRawDB object using methRead ##
adult_methRead_minCov5 <- methRead(location = as.list(adultBamFiles), 
                                   sample.id = as.list(adultSampleList),
                                   assembly = 'CarCar_QM_v1_2021_12_Scaff_With_Chr0.fasta',
                                   pipeline = "bismarkCoverage", 
                                   treatment = adultInfectionStatus,
                                   context = "CpG", 
                                   resolution = "base",
                                   mincov = 5
)

## Filter for low site coverage, which we set at < 5X, and PCR bias -> 99.9th percentile ##
adultMethRead_minCov5_filtered <- filterByCoverage(adult_methRead_minCov5, 
                                                   lo.count=5, 
                                                   lo.perc=NULL,
                                                   hi.count=NULL,
                                                   hi.perc=99.9
                                                   )

## Normalise coverage values. This helps stop variation in coverage from affecting calculated methylation levels at a CpG ##
adultMethRead_minCov5_filtered_normal <- normalizeCoverage(adultMethRead_minCov5_filtered)

## Generate methylBase object for downstream analysis ##
adultUniteCov_100 <- methylKit::unite(adultMethRead_minCov5_filtered_normal,
                                      destrand=FALSE,
                                      mc.cores = 12,
                                      save.db = FALSE
)

##  Convert 1 / 2 treatment to 0 / 1 ##
#adultUniteCov_100@treatment <- ifelse(adultUniteCov_100@treatment == 2, 1, 0)

## Save object to file ##
saveRDS(adultUniteCov_100, paste0(workdir, 'dataObjects/adultUnite_100_minCov5_filtered_normal.RDS'))



####      Hatchling Data Preparation                ####
## Load metadata ##
meta <- read.csv(file.path(datadir, 'combinedMetadata.csv'))

## Create vector of hatchling samples used in this study ##
hatchSampleList <- meta$Sample

## Set paths to the aligned methylation bam files of these samples ##
allBamFiles = list.files(path= sharedDir,
                         pattern = ".CpG_merged.cov.gz",
                         full.names = T,
                         recursive = T)

## Keep only paths to adult files ##
file_ids <- sub(".CpG_merged.cov.gz", "", basename(allBamFiles))
hatchBamFiles <- allBamFiles[match(hatchSampleList, file_ids)]

## Create names vector for treatment ##
hatchInfectionStatus <- ifelse(meta$Cloacal_Parasites == "yes", 1, 0)
names(hatchInfectionStatus) <- meta$Sample

## Check that the order of bam files, sample IDs and infection status all match prior to object generation ##
identical(names(hatchInfectionStatus), sub(".CpG_merged.cov.gz", "", basename(hatchBamFiles)))
identical(names(hatchInfectionStatus), hatchSampleList)


## Load in bam files into methylRawDB object using methRead
hatch_methRead_minCov5 <- methRead(location = as.list(hatchBamFiles), 
                                   sample.id = as.list(hatchSampleList),
                                   assembly = 'CarCar_QM_v1_2021_12_Scaff_With_Chr0.fasta',
                                   pipeline = "bismarkCoverage", 
                                   treatment = hatchInfectionStatus,
                                   context = "CpG", 
                                   resolution = "base",
                                   mincov = 5
)

saveRDS(hatch_methRead_minCov5, paste0(workdir, 'dataObjects/hatch_methRead_minCov5.RDS'))

## Filter for low site coverage, which we set at < 5X, and PCR bias -> 99.9th percentile ##
hatchMethRead_minCov5_filtered <- filterByCoverage(hatch_methRead_minCov5, 
                                                   lo.count=5, 
                                                   lo.perc=NULL,
                                                   hi.count=NULL,
                                                   hi.perc=99.9
)


## Clean ##
rm(hatch_methRead_minCov5)
gc()


## Normalise coverage values. This helps stop variation in coverage from affecting calculated methylation levels at a CpG ##
hatchMethRead_minCov5_filtered_normal <- normalizeCoverage(hatchMethRead_minCov5_filtered)

## Clean ##
rm(hatchMethRead_minCov5_filtered)
gc()


## Generate methylBase object for downstream analysis ##
hatchUniteCov_100minSmallestGroup <- methylKit::unite(hatchMethRead_minCov5_filtered_normal,
                                      destrand=FALSE,
                                      mc.cores = 1,
                                      min.per.group=as.integer(min(table(meta$Cloacal_Parasites))))

## Clean ##
rm(hatchMethRead_minCov5_filtered_normal)
gc()


##  Convert 1 / 2 treatment to 0 / 1 ##
hatchUniteCov_100minSmallestGroup@treatment <- ifelse(hatchUniteCov_100minSmallestGroup@treatment == 2, 1, 0)

## Save object to file ##
saveRDS(hatchUniteCov_100minSmallestGroup, paste0(workdir, 'dataObjects/hatchUnite_100minSmallestGroup_minCov5_filtered_normal.RDS'))



##    Generate place holder diff meth object    ##
##  Load Whole-genome methylBase object for downstream differential methylation analysis using PQLseq  ##
if(!exists(hatchUniteCov_100minSmallestGroup)){
  readRDS(file = paste0(workdir, 'dataObjects/hatchUnite_100minSmallestGroup_minCov5_filtered_normal.RDS'))
}

## Run differential methylation ##
MethDiff_hatch <- calculateDiffMethDSS(hatchUniteCov_100minSmallestGroup, mc.cores = 12)

## Save differential methylation object ##
saveRDS(MethDiff_hatch, paste0(workdir, 'analysisObjects/hatchDiffMethObject.RDS'))

