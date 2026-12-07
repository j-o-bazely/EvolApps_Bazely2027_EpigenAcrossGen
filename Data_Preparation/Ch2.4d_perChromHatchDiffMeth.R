####  Ch2.EXTRA_perChromHatchDiffMeth.R   ####

## Date: 7.04.2026 ##

## Created by: C. Yen ##
## Adapted by: J. Bazely ##

# Script running PQLSeq as an array by chromosome
# Manual: https://cran.hafro.is/web/packages/PQLseq/PQLseq.pdf 
# Paper: https://academic.oup.com/bioinformatics/article/35/3/487/5055584 

# NB. Changes required to prevent this package from setting off ITS alarms for using too many cores
# Solution provided by Sam Lawson @ ITS, 22/07/2024:
# Edit the PQLseq function: Change to FORKING mode: cl <- makeCluster(numCore, type = "FORK", outfile = "par_log.txt")
# Add to the top of this R script:
# 1) Add Sys.setenv(MKL_NUM_THREADS = 1)
# 2) Install RhpcBLASctl and run library(RhpcBLASctl); blas_set_num_threads(1); omp_set_num_threads(1)

########################################################################################################################################

###############################
###### Prep environment #######
###############################

library(foreach)
library(doParallel)
library(parallel)
library(Rcpp)
library(RcppArmadillo)
library(PQLseq)
library(tidyverse)
library(RhpcBLASctl) # To deal with alarming nodes issue

####### Set multi-threading parameters to avoid alarming nodes ######

Sys.setenv(MKL_NUM_THREADS = 1)
blas_set_num_threads(1)
omp_set_num_threads(1)

####### Set directories ######
## Set working directory ##
setwd("~/JamesBazely_phdCode/Ch2/workDir/")

####### Pull arguments set in parent bash submission script ######
args <- commandArgs(trailingOnly = T)
print("Arg1 and Arg2:")
print(args)
chr = as.numeric(args[1])-1
cores = as.numeric(args[2])


## Set paths ##
workdir      <- getwd()
datadir      <- paste0(workdir, '/dataObjects/')
covDir       <- paste0(datadir, "By_Chrom/coverage/")
numCsDir     <- paste0(datadir, "By_Chrom/numCs/")
PQLseqFitDir <- paste0(datadir, "By_Chrom/fit/")

####### Load custom function ######

# Required to prevent over-threading
# Also altered package code to auto-detect no. of cores to use with nslots -> don't need to supply as additional argument
source("~/JamesBazely_phdCode/Ch2/scripts/Custom_PQLseq_Function.R")

# Set up environment for custom function: 
# https://stackoverflow.com/questions/24331690/modify-package-function
environment(custom_pqlseq) <- asNamespace('PQLseq')
assignInNamespace("pqlseq", custom_pqlseq, ns = "PQLseq")


start_time <- Sys.time()
print(paste0("##### Starting chromosome ", chr, " at ", Sys.time(), " #####")) 

########################################################################################################################################

###################
###### Run ########
###################

### Load files ###
print("##### Reading files #####")

# Load methylation count input files
numCs_df <- readRDS(file.path(numCsDir, paste0("PQLseq_Input_NumCs_SLK063_ragtag_chr", chr, ".RDS" )))

print("Head of numCs_df:")
head(numCs_df)
print(paste0("No. of rows: ", nrow(numCs_df)))

coverage_df <- readRDS(file.path(covDir, paste0("PQLseq_Input_Coverage_SLK063_ragtag_chr", chr, ".RDS" )))

print("Head of coverage_df:")
head(coverage_df)
print(paste0("No. of rows: ", nrow(coverage_df)))

# Load genetic relatedness matrix
relatedness_mat <- read.table(file.path(datadir, "genRelMat.txt"))

print("Head of relatedness matrix:")
head(relatedness_mat)

print("##### Adding Phenotypes vector #####")
treatment.no <- read.table(file.path(datadir, "phenoInputTrt.txt"), header = F)

print("Phenotypes:")
print(treatment.no)

### Run PQLseq ###
print("##### Running PQLseq in BMM mode #####")

fit = custom_pqlseq(RawCountDataSet = numCs_df ,
                    Phenotypes = treatment.no ,
                    RelatednessMatrix = relatedness_mat ,
                    LibSize = coverage_df ,
                    fit.model = "BMM",
                    verbose=TRUE,
                    numCore = cores
                    )


print("Head of fit:")
print(head(fit))
print(paste0("No. of rows: ", nrow(fit)))

### Save ###
print("##### Saving #####")
saveRDS(fit, file.path(PQLseqFitDir, paste0("PQLseq_fit_chr", chr, ".RDS")))

print(paste0("Saved fit table to: ", PQLseqFitDir))

########################################################################################################################################

end_time <- Sys.time()

print(paste0("############### All finished for chromosome ", chr, " at ", end_time, " ###############"))

runtime <- end_time - start_time

print("Total run time:")
print(runtime)


