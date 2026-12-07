####  Ch2.4a_differentialMethylation_adults.R ####

## Date: 7.04.2026 ##

## Created by: J. Bazely ##

## Description:     ##
##  This code generates the data object required for downstream differential methylation analysis     ##
##  between mothers                                                                                   ##

####    Environment Preparation   ####
## Set directory paths ##
workdir <- '~/JamesBazely_phdCode/Ch2/workDir/'                               
datadir <- '/gpfs/scratch/bty500/exampleDataFolder'      

## Load required packages ##
library(methylKit)
library(tidyverse)

####    Data Preparation          ####
## Load methylBase object ##
adultUniteCov_100 <- readRDS(paste0(workdir, 'dataObjects/adultUnite_100_minCov5_filtered_normal.RDS'))

## Run differential methylation analysis ##
adult_100_diffMethAnalysis <- calculateDiffMethDSS(adultUniteCov_100,
                                                   adjust = 'SLIM',
                                                   mc.cores = 12)

## Save differential methylation analysis output ##
saveRDS(adult_100_diffMethAnalysis, paste0(workdir, 'dataObjects/adult_100_diffMethAnalysis.RDS'))

####    Object Generation: q0.01         ####
## Load diffMeth object ##
if(!exists('adult_100_diffMethAnalysis')){
  adult_100_diffMethAnalysis <- readRDS(paste0(workdir, 'dataObjects/adult_100_diffMethAnalysis.RDS'))
}

## Filter for sites with a q value under 0.01 ##
adult_100_diffMeth_q0.01 <-  methylKit::getData(adult_100_diffMethAnalysis) %>%
  filter(qvalue < 0.01)

## Filter for sites with more than 10% methylation difference between treatments ##
adult_100_diffMeth_q0.01_10perc <- adult_100_diffMeth_q0.01 %>%
  dplyr::filter(abs(meth.diff) > 10)

## Save DMS object ##
saveRDS(adult_100_diffMeth_q0.01_10perc, paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.01_10perc_DMS.RDS'))

## clean environment ##
gc()

##      GRange objects             ##
## Load methylBase object ##
if(!exists('adultUniteCov_100')){
  adultUniteCov_100 <- readRDS(paste0(workdir, 'dataObjects/adultUnite_100_minCov5_filtered_normal.RDS'))
}

## Generate GRanges object for all CpG ##
adultUnitecov_100_granges <- GRanges(
  seqnames = adultUniteCov_100$chr,
  ranges   = IRanges(start = adultUniteCov_100$start,
                     end   = adultUniteCov_100$end),
  strand   = adultUniteCov_100$strand
)

## Save Granges object ##
saveRDS(adultUnitecov_100_granges, paste0(workdir, 'dataObjects/adultUnite_100_minCov5_filtered_normal_GRange.RDS'))

## Generate GRanges object for DMS ##
adult_100_diffMeth_q0.01_10perc_granges <- GRanges(
  seqnames = adult_100_diffMeth_q0.01_10perc$chr,
  ranges = IRanges(start = adult_100_diffMeth_q0.01_10perc$start,
                   end = adult_100_diffMeth_q0.01_10perc$end),
  strand = adult_100_diffMeth_q0.01_10perc$strand
)
## Save Granges object ##
saveRDS(adult_100_diffMeth_q0.01_10perc_granges, paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.01_10perc_granges.RDS'))


##      Percent Methylation Matrix     ##
## Subset for DMS ##
adult_DMS_methylBaseObj <- selectByOverlap(adultUniteCov_100, adult_100_diffMeth_q0.01_10perc_granges)

## Generate percent methylation object ##
adult_100_diffMeth_q0.01_10perc_percMeth <- percMethylation(adult_DMS_methylBaseObj, rowids = TRUE)

## Save DMS percent methylation object ##
saveRDS(adult_100_diffMeth_q0.01_10perc_percMeth, paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.01_10perc_percMeth.RDS'))


####    Object Generation: q0.05         ####
## Load diffMeth object ##
if(!exists('adult_100_diffMethAnalysis')){
  adult_100_diffMethAnalysis <- readRDS(paste0(workdir, 'dataObjects/adult_100_diffMethAnalysis.RDS'))
}

## Filter for sites with a q value under 0.05 ##
adult_100_diffMeth_q0.05 <-  methylKit::getData(adult_100_diffMethAnalysis) %>%
  filter(qvalue < 0.05)

## Filter for sites with more than 10% methylation difference between treatments ##
adult_100_diffMeth_q0.05_10perc <- adult_100_diffMeth_q0.05 %>%
  dplyr::filter(abs(meth.diff) > 10)

## Save DMS object ##
saveRDS(adult_100_diffMeth_q0.05_10perc, paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.05_10perc_DMS.RDS'))

## clean environment ##
gc()

##      GRange objects             ##
## Load methylBase object ##
if(!exists('adultUniteCov_100')){
  adultUniteCov_100 <- readRDS(paste0(workdir, 'dataObjects/adultUnite_100_minCov5_filtered_normal.RDS'))
}

## Generate GRanges object for all CpG ##
adultUnitecov_100_granges <- GRanges(
  seqnames = adultUniteCov_100$chr,
  ranges   = IRanges(start = adultUniteCov_100$start,
                     end   = adultUniteCov_100$end),
  strand   = adultUniteCov_100$strand
)

## Save Granges object ##
saveRDS(adultUnitecov_100_granges, paste0(workdir, 'dataObjects/adultUnite_100_minCov5_filtered_normal_GRange.RDS'))

## Generate GRanges object for DMS ##
adult_100_diffMeth_q0.05_10perc_granges <- GRanges(
  seqnames = adult_100_diffMeth_q0.05_10perc$chr,
  ranges = IRanges(start = adult_100_diffMeth_q0.05_10perc$start,
                   end = adult_100_diffMeth_q0.05_10perc$end),
  strand = adult_100_diffMeth_q0.05_10perc$strand
)

## Save Granges object ##
saveRDS(adult_100_diffMeth_q0.05_10perc_granges, paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.05_10perc_granges.RDS'))


##      Percent Methylation Matrix     ##
## Subset for DMS ##
adult_DMS_methylBaseObj <- selectByOverlap(adultUniteCov_100, adult_100_diffMeth_q0.05_10perc_granges)

## Generate percent methylation object ##
adult_100_diffMeth_q0.05_10perc_percMeth <- percMethylation(adult_DMS_methylBaseObj, rowids = TRUE)

## Save DMS percent methylation object ##
saveRDS(adult_100_diffMeth_q0.05_10perc_percMeth, paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.05_10perc_percMeth.RDS'))


