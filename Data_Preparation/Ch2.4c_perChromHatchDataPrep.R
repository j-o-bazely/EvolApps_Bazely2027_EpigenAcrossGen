### Ch2.EXTRA_perChromHatchDataPrep.R ###

########################################################################################################################################

# Created by Charley, 22nd Sept 2023
# Adapted by James, 26th August 2025

# Creates methylBase objects per chromosome for hatchlings in infection maternal effects study (n=116)

# To be submitted as script on Apocrita in an array by chromosome across entire genome
# It is executed by a parent script that provides two arguments (--args):
# 1. the chromosome number (which is the job array number)
# 2. the number of cores available ($NSLOTS)


########################################################################################################################################

###############################
###### Prep environment #######
###############################

start_time <- Sys.time()
print(paste0("############### Started at ", start_time, " ###############"))


####### Pull arguments set in parent bash submission script ######

args <- commandArgs(trailingOnly = T)

# Set desired chromosome/s using task array ID, as specified in parent bash script
# Chrom number (i.e. array task ID) must be 1st arg in parent bash script
# Note this is SGE_TASK_ID - 1 because we have chromosomes 0-28 but the array must start at 1 -> (1:29)

print("Arg1 and Arg2:")
print(args)
chr = as.numeric(args[1])-1

# Set number of cores available (= 2nd argument ${NSLOTS} in parent bash script)
Num_cores = args[2]

for(i in 0:4){
  
  start_time <- Sys.time()
  print(paste0("############### Started at ", start_time, " ###############"))
  
  print(i)
  chr = i
  
  
  print(paste0("##### Starting chromosome ", chr, " at ", Sys.time(), " #####")) 
  
  
  ####### Load packages ######
  
  library(methylKit)
  library(readxl)
  library(plyr)
  library(dplyr)
  
  
  ####### Set directories ######
  dataPath <- file.path("/data/SBCS-EizaguirreLab/Turtle_WGBS/04_Bismark_Methylation_Calls/destranded_methylation_calls")
  metadataPath <- file.path('/gpfs/scratch/bty500/exampleDataFolder')
  
  # Set chromosome specific output directories
  OUTDIR=file.path("~/JamesBazely_phdCode/Ch2/workDir/dataObjects")
  
  # Save in different folders named after chroms
  OUTDIR_UniteCov <- file.path(OUTDIR, "By_Chrom", paste0("chr", chr))
  
  # Create output directories (showWarnings = F so R doesn't tell you if they already exist)
  dir.create(path=file.path(OUTDIR_UniteCov), recursive = T, showWarnings = F )
  
  
  ########################################################################################################################################
  
  ###############################
  # Create methylRawList object #
  ###############################
  
  
  # This step reads in the methylation call file into a methylRawList object
  # which stores methylation information per sample for each covered base
  
  # For BismarkCov files
  # NB. These were created by destranding CytosineReport files using Robin's merge_CpGs.py script
  # https://github.com/rcristofari/penguin-tools/blob/master/merge_CpG.py
  # All sites where 0 coverage per CpG have been filtered out already 
  
  
  ###### Add metadata ######
  
  print("##### Reading metadata #####")
  
  # Check metadata
  print("Printing head of metadata:")
  head(metadata)
  
  
  ###### Load Bismark meth call files ######
  
  # NB. Can take a while
  
  print("##### Creating methylRawList object with min coverage filter of 5X #####")
  
  ## Load metadata ##
  meta <- read.csv(file.path(metadataPath, 'combinedMetadata.csv'))
  
  ## Create vector of hatchling samples used in this study ##
  hatchSampleList <- meta$Sample
  
  ## Set paths to the aligned methylation bam files of these samples ##
  allBamFiles = list.files(path= dataPath,
                           pattern = paste0("chr", chr, ".CpG_merged.cov.gz" ),,
                           full.names = T,
                           recursive = T)
  
  ## Keep only paths to hatchling files ##
  file_ids <- sub(".CpG_merged.cov.gz", "", basename(allBamFiles))
  hatchBamFiles <- allBamFiles[match(paste0(hatchSampleList, '_chr', chr), file_ids)]
  
  head(hatchBamFiles)
  
  ## Create names vector for treatment ##
  hatchInfectionStatus <- ifelse(meta$Cloacal_Parasites == "yes", 1, 0)
  names(hatchInfectionStatus) <- meta$Sample
  
  ## Check that the order of bam files, sample IDs and infection status all match prior to object generation ##
  print(identical(names(hatchInfectionStatus), sub(paste0('_chr', chr, ".CpG_merged.cov.gz"), "", basename(hatchBamFiles))))
  print(identical(names(hatchInfectionStatus), hatchSampleList))
  
  
  ###### Make a methylRawList object ######
  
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
  
  
  print("##### Finished #####")
  
  
  ########################################################################################################################################
  
  ###############################
  ## Filtering and normalising ##
  ###############################
  
  
  ####### Filter based on coverage ######
  
  # It's standard practice to filter samples based on coverage.
  # Discard bases with very high coverage, as it could be due to PCR bias
  # Discard bases with low coverage, as we want high enough to increase statistical power and be confident in meth values (already done)
  
  print("##### Filtering methylRawList object by maximum >99.9% and minimum <5X coverage #####")
  
  filt.myobj.mincov5=filterByCoverage(hatch_methRead_minCov5, lo.count=5, lo.perc=NULL,
                                      hi.count=NULL, hi.perc=99.9)
  
  print("##### Finished #####")
  
  
  ####### Normalise coverage #######
  
  # Not necessarily needed if coverage is similar across samples, but good to do in case
  # Together with removing extreme coverage, will help reduce the bias in  statistical tests 
  # that might occur due to systematic over-sampling of reads in certain samples
  
  print("##### Normalising coverage #####")
  
  normFil.myobj.mincov5=normalizeCoverage(filt.myobj.mincov5)
  
  print("##### Finished #####")
  
  
  ####### Remove files that are no longer needed to save memory #######
  rm(hatch_methRead_minCov5)
  rm(filt.myobj.mincov5)
  
  
  ########################################################################################################################################
  
  #####################
  ### Merge samples ###
  #####################
  
  # In order to do further analysis, we need to get the bases covered by reads in all samples.
  # We will merge all samples into a methylBase object for all base-pair locations covered in all samples.
  
  #######  Create methylBase object for CpG present in 100% of the smaller group, and at least that many in the larger group ####### 
  
  print("##### Creating uniteCovALL object with CpG present in 100% of the smaller group, and at least that many in the larger group for normFil.myobj.mincov5 #####")
  
  uniteCovMinSmallestGroup = methylKit::unite(normFil.myobj.mincov5,
                                              destrand=FALSE,
                                              mc.cores = 12,
                                              min.per.group=as.integer(min(table(meta$Cloacal_Parasites))))
  
  uniteCovMinSmallestGroup = as(uniteCovMinSmallestGroup,"methylBase")
  
  # Check
  print("Printing head of uniteCovMinSmallestGroup:")
  head(uniteCovMinSmallestGroup)
  
  print("No. of rows in uniteCovMinSmallestGroup is:")
  nrow(uniteCovMinSmallestGroup)
  
  
  # Save
  print("##### Saving #####")
  
  saveRDS(uniteCovMinSmallestGroup, file = file.path(OUTDIR_UniteCov, paste0("chr", chr, "_uniteCovMinSmallestGroup.RDS")))
  
  print("##### Finished saving #####")
  
  # Remove to save space
  #rm(uniteCovMinSmallestGroup)
  
  ########################################################################################################################################
  
  end_time <- Sys.time()
  
  print(paste0("############### All finished for chromosome ", chr, " at ", end_time, " ###############"))
  
  runtime <- end_time - start_time
  
  print("Total run time:")
  print(runtime)
  
  rm(list = ls())
  gc()
}


####        whole-genome percent methylation object       ####
## Create list to store perc meth objects ##
percMethList <- list()

## Loop ##
for(i in 0:28){
  ## Load single chrom methylBase object ##
  chr <- paste0('chr', i)
  chromMethylBaseObj <- readRDS(file = file.path(paste0('~/JamesBazely_phdCode/Ch2/workDir/dataObjects/By_Chrom/', chr, '/', chr, '_uniteCovMinSmallestGroup.RDS')))
  
  ## Generate percent methylation object ##
  chromPercMethObj <- percMethylation(chromMethylBaseObj, rowids = TRUE)
  
  ## Save object ##
  saveRDS(chromPercMethObj, paste0('~/JamesBazely_phdCode/Ch2/workDir/dataObjects/By_Chrom/', chr, '/hatch_', chr, '_percMeth.RDS'))
  
  ## Add to list ##
  percMethList[[chr]] <- as.data.frame(chromPercMethObj)
  
  ## Print iteration ##
  print(paste0('chrom ', chr, ' finished!'))
}

head(percMethList$chr0)

## Merge into single whole-genome object ##
hatch_percMeth_wholeGenome <- do.call(rbind, percMethList)
head(hatch_percMeth_wholeGenome)
str(hatch_percMeth_wholeGenome)
saveRDS(hatch_percMeth_wholeGenome, file = file.path('~/JamesBazely_phdCode/Ch2/workDir/dataObjects/Whole_Genome/hatch_wholeGenome_percMeth.RDS'))

## Clean environment ##
rm(list = c('percMethList', 'hatch_percMeth_wholeGenome'))
gc()


####        whole-genome differential methylation object        ####
## NOTE: Make sure p and q values for this object are NOT used downstream. Diff.meth values should be the only used value ##

## Create list ot store diff meth objects ##
diffMethList <- list()

## Loop ##
for(i in 0:28){
  ## Load single chrom methylBase object ##
  chr <- paste0('chr', i)
  chromMethylBaseObj <- readRDS(file = file.path(paste0('~/JamesBazely_phdCode/Ch2/workDir/dataObjects/By_Chrom/', chr, '/', chr, '_uniteCovMinSmallestGroup.RDS')))
  
  ## Generate differential methylation object ##
  chromDiffMethObj <- calculateDiffMethDSS(chromMethylBaseObj, mc.cores = 12)
  
  ## Save object ##
  saveRDS(chromDiffMethObj, paste0('~/JamesBazely_phdCode/Ch2/workDir/dataObjects/By_Chrom/', chr, '/hatch_', chr, '_diffMeth.RDS'))
  
  ## Add to list ##
  diffMethList[[chr]] <- methylKit::getData(chromDiffMethObj)
  
  ## Print iteration ##
  print(paste0('chrom ', chr, ' finished!'))
}

## Merge into single whole-genome object ##
hatch_diffMeth_wholeGenome <- do.call(rbind, diffMethList)
head(hatch_diffMeth_wholeGenome)
str(hatch_diffMeth_wholeGenome)
saveRDS(hatch_diffMeth_wholeGenome, file = file.path('~/JamesBazely_phdCode/Ch2/workDir/dataObjects/Whole_Genome/hatch_wholeGenome_diffMeth.RDS'))

