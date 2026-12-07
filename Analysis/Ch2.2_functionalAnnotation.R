####  Ch2.2_functionalAnnotation.R ####

## Date: 1.04.2026 ##

## Created by: J. Bazely ##

## Description:     ##
##  This code annotates genome-wide methylation data with genomic context (intronic / exonic / intergenic / promoter) ##
####  Environment preparation   ####
workdir <- '/data/home/bty500/JamesBazely_phdCode/Ch2/workDir/'

####  Data Preparation          ####
####    Adult                   ####
## Load data object ##
adult_methylBaseObj <- readRDS(paste0(workdir, 'dataObjects/adultUnite_100_minCov5_filtered_normal.RDS'))
                               
## Generate percent methylation object ##
adult_percMethObj <- percMethylation(adult_methylBaseObj, rowids = TRUE)

## Load required annotation files ##
myannotGff3 <- rtracklayer::readGFF(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/gff3s/CarCar_QM_v1.21.12_Sc_Chr0_LO.gff3'))
mybed12 <- readTranscriptFeatures(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/bed12s/CarCar_QM_v1.21.12_Sc_Chr0_LO.bed12'),
                                  remove.unusual = FALSE,
                                  up.flank = 1500,
                                  down.flank = 500,
                                  unique.prom=FALSE
)

## Annotate global perc meth object with gene context ##
annotFunc <- function(bedFile, percMethObj){
  ## remove "ID=" and everything after ";" to keep only gene ID in bed12 file ##
  getName <- function(x) {sub(";.*", "", sub(".*ID=", "", x))}
  
  for (i in 1:length(bedFile)){
    bedFile[[i]]$name <- getName(bedFile[[i]]$name)
  }
  
  ## Get dataframe ready for conversion to GRanges object ##
  CpG <- rownames(percMethObj)
  
  ## Pull necessary substrings from site names ##
  Chromosome <- sub("\\..*$", "", CpG)                # everything before first "."
  start <- sub("^[^.]+\\.([^.]+)\\..*$", "\\1", CpG) # everything between first and second "."
  end <- start
  
  ## Create dataframe for GRange object generation
  hatchMeth <- data.frame(
    seqnames = Chromosome,
    start = as.integer(start), # ISSUE: don't use as.numeric here, storing values as doubles leads to 64-bit double-precision floating-point number issues!
    end = as.integer(start)
  )
  
  # Create GRanges object
  GRangeOBJ <- makeGRangesFromDataFrame(hatchMeth, keep.extra.columns = TRUE)
  
  ## Annotate GRanges object with gene features using bed12 file  ##
  A = annotateWithGeneParts(target = as(GRangeOBJ,"GRanges"), feature = bedFile)
  
  ## Add gene context to CpG info
  annotatedDF <- as.data.frame(A@members)
  annotatedDF <- cbind(annotatedDF, hatchMeth)
  
  annotatedDF <- annotatedDF %>%
    mutate(
      geneContext = case_when(prom == 1 ~ 'promoter',
                              exon == 1 ~ 'exon',
                              intron == 1 ~ 'intron',
                              prom == 0 & exon == 0 & intron == 0 ~ 'intergenic'
      ),
      CpG_ID = paste0(seqnames, '.', start, '.', end)
    ) 
  
}
adult_annotatedDF <- annotFunc(mybed12, adult_percMethObj)

## Merge annotation with % matrix ##
adultGlobalPercMethWithAnnot <- adult_percMethObj %>%
  as.data.frame(.) %>%
  rownames_to_column(var = 'CpG_ID') %>%
  left_join(., adult_annotatedDF, by = 'CpG_ID')

## Save object ##
saveRDS(adultGlobalPercMethWithAnnot, paste0(workdir, 'analysisObjects/adultGlobalPercMethWithAnnot.RDS'))




####    Hatchlings               ####
## Load data object ##
hatch_methylBaseObj <- readRDS(paste0(workdir, 'dataObject/hatchUnite_100minSmallestGroup_minCov5_filtered_normal.RDS'))

## Generate percent methylation object ##
hatch_percMethObj <- percMethylation(hatch_methylBaseObj, rowids = TRUE)

## Load required annotation files ##
myannotGff3 <- rtracklayer::readGFF(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/gff3s/CarCar_QM_v1.21.12_Sc_Chr0_LO.gff3'))
mybed12 <- readTranscriptFeatures(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/bed12s/CarCar_QM_v1.21.12_Sc_Chr0_LO.bed12'),
                                  remove.unusual = FALSE,
                                  up.flank = 1500,
                                  down.flank = 500,
                                  unique.prom=FALSE
)

## Annotate global perc meth object with gene context ##
annotFunc <- function(bedFile, percMethObj){
  ## remove "ID=" and everything after ";" to keep only gene ID in bed12 file ##
  getName <- function(x) {sub(";.*", "", sub(".*ID=", "", x))}
  
  for (i in 1:length(bedFile)){
    bedFile[[i]]$name <- getName(bedFile[[i]]$name)
  }
  
  ## Get dataframe ready for conversion to GRanges object ##
  CpG <- rownames(percMethObj)
  
  ## Pull necessary substrings from site names ##
  Chromosome <- sub("\\..*$", "", CpG)                # everything before first "."
  start <- sub("^[^.]+\\.([^.]+)\\..*$", "\\1", CpG) # everything between first and second "."
  end <- start
  
  ## Create dataframe for GRange object generation
  hatchMeth <- data.frame(
    seqnames = Chromosome,
    start = as.integer(start), # ISSUE: don't use as.numeric here, storing values as doubles leads to 64-bit double-precision floating-point number issues!
    end = as.integer(start)
  )
  
  # Create GRanges object
  GRangeOBJ <- makeGRangesFromDataFrame(hatchMeth, keep.extra.columns = TRUE)
  
  ## Annotate GRanges object with gene features using bed12 file  ##
  A = annotateWithGeneParts(target = as(GRangeOBJ,"GRanges"), feature = bedFile)
  
  ## Add gene context to CpG info
  annotatedDF <- as.data.frame(A@members)
  annotatedDF <- cbind(annotatedDF, hatchMeth)
  
  annotatedDF <- annotatedDF %>%
    mutate(
      geneContext = case_when(prom == 1 ~ 'promoter',
                              exon == 1 ~ 'exon',
                              intron == 1 ~ 'intron',
                              prom == 0 & exon == 0 & intron == 0 ~ 'intergenic'
      ),
      CpG_ID = paste0(seqnames, '.', start, '.', end)
    ) 
  
}

annotatedDF <- annotFunc(mybed12, hatch_percMethObj)

## Merge annotation with % matrix ##
hatchGlobalPercMethWithAnnot <- hatch_percMethObj %>%
  as.data.frame(.) %>%
  rownames_to_column(var = 'CpG_ID') %>%
  left_join(., annotatedDF, by = 'CpG_ID')

## Save object ##
saveRDS(hatchGlobalPercMethWithAnnot, '/gpfs/scratch/bty500/hatchAnalysisObjects/hatchGlobalPercMethWithAnnot.RDS')

