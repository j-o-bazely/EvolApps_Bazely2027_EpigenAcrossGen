##      Ch2.4b_differentialMethylation_hatch.R ####

## Date: 7.04.2026 ##

## Created by: C. Yen ##
## Adapted by: J. Bazely ##

## Description:     ##
##  This code generates the data object required for downstream differential methylation analysis     ##
##  between hatchlings                                                                                ##

####  Environment Preparation                   ####
## Set directory paths ##
workdir <- '~/JamesBazely_phdCode/Ch2/workDir'                               
datadir <- '/gpfs/scratch/bty500/exampleDataFolder'    
pqlObjDir <- paste0(workdir, '/dataObjects/By_Chrom/fit/')

## Load required packages ##
library(foreach)
library(doParallel)
library(parallel)
library(Rcpp)
library(RcppArmadillo)
library(PQLseq)
library(tidyverse)
library(RhpcBLASctl)

####  Data Preparation                          ####
## Create functions required for data preparation ##
##    Function for preparing methylated read count tables    ##
PrepNumCsFun <- function(list_of_dfs) {
  for (i in seq_along(list_of_dfs)) {
    # Delete chr column
    list_of_dfs[[i]] <- list_of_dfs[[i]] %>% dplyr::select(-chr)
    
    # Remove columns containing "coverage" in their name
    col_names <- colnames(list_of_dfs[[i]]) # Delete all coverage columns
    cols_to_delete <- grep("^coverage", col_names)
    list_of_dfs[[i]] <- list_of_dfs[[i]][, -cols_to_delete] # Remove identified column
    
    # Rename coverage column names with just number, so it matches between the two input files
    # Could use sample.id, but easier to spot anything out of order with numbers
    list_of_dfs[[i]] <- list_of_dfs[[i]] %>% rename_with(~str_remove(., "^numCs"))
    colnames(list_of_dfs[[i]]) <- paste0("ind", colnames(list_of_dfs[[i]]))
  }
  return(list_of_dfs)
}

##    Function for preparing site coverage tables ##
PrepCoverageFun <- function(list_of_dfs) {
  for (i in seq_along(list_of_dfs)) {
    # Delete chr column
    list_of_dfs[[i]] <- list_of_dfs[[i]] %>% dplyr::select(-chr)
    
    # Delete all numCs columns
    col_names <- colnames(list_of_dfs[[i]]) # Delete all coverage columns
    cols_to_delete <- grep("^numCs", col_names)
    list_of_dfs[[i]] <- list_of_dfs[[i]][, -cols_to_delete] # Remove identified column
    
    # Rename coverage column names with just number, so it matches between the two input files
    # Could use sample.id, but easier to spot anything out of order with numbers
    list_of_dfs[[i]] <- list_of_dfs[[i]] %>% rename_with(~str_remove(., "coverage"))
    colnames(list_of_dfs[[i]]) <- paste0("ind", colnames(list_of_dfs[[i]]))
    
    # # Save row names for adding back in, as next step removes them
    row_names <- rownames(list_of_dfs[[i]])
    
    # # If doing count transformation: add +2 to the no. of reads for every value
    # list_of_dfs[[i]] <- as.data.frame(lapply(list_of_dfs[[i]], function(x) if(is.numeric(x)) x + 2 else x))
    
    # # Add row names back in
    # rownames(list_of_dfs[[i]]) <- row_names
  }
  return(list_of_dfs)
}

##    Function to calculate SLIM adjusted p values    ##
SLIMfunc<-function(rawp,STA=.1,Divi=10,Pz=0.05,B=100,Bplot=FALSE)
{
  ####################
  m <- length(rawp) 
  
  ########################
  alpha_mtx=NULL;#
  pi0s_est_COM=NULL;
  SzCluster_mtx=NULL;
  P_pi1_mtx=NULL;
  pi1_act_mtx=NULL;
  Dist_group=NULL;
  Num_mtx=NULL;
  Gamma=NULL;
  PI0=NULL;
  
  #############
  ##observed points
  lambda_ga=seq(0,1,0.001);
  gamma_ga=sapply(lambda_ga,f1,rawp=rawp);
  Gamma=c(Gamma,gamma_ga);
  alpha_mtx=c(alpha_mtx,gamma_ga[which(lambda_ga==0.05)]);
  
  
  ###esimation
  pi0_mtx=NULL;
  x.axis=NULL;
  y.axis=NULL;
  itv=(1-STA)/Divi;
  for (i in 1:Divi)##10 for uniform data
  {
    cutoff=STA+(i/Divi)*(1-STA);##10 for uniform data
    lambda=seq(cutoff-itv,cutoff,itv/10);
    gamma_mtx=sapply(lambda,f1,rawp=rawp);
    LModel=lm(gamma_mtx~lambda);
    pi0_mtx=c(pi0_mtx,coefficients(LModel)[2]);
  }
  
  
  ##################################
  ########searching
  N_COM=NULL;
  N_rawp=NULL;
  maxFDR_mtx=NULL;
  quapoint_mtx=NULL; 
  if (B<=1) B=100;
  quapoint_mtx=seq(0.01,0.99,1/B);
  for (k in 1:length(quapoint_mtx))
  {
    qua_point=quapoint_mtx[k];
    
    pi0_combLR=min(quantile(pi0_mtx,qua_point),1);#mean(pi0_mtx);#median();# qua_point=0.78 for desreasing distribution;
    ##0.4 for uniform or normal distribution;
    pi0_est=pi0_combLR;
    
    ###########Calculate independent index of raw p vlaues
    PI0=rbind(PI0,pi0_mtx);
    
    pi0s_est_COM=c(pi0s_est_COM,pi0_est);
    ##Condition1
    P_pi1=sort(rawp)[max(length(rawp)*(1-pi0_est),1)];##
    P_pi1_mtx=c(P_pi1_mtx,P_pi1);
    
    pi0=pi0_est;
    if (is.null(Pz)) Pz=0.05;
    maxFDR=Pz*pi0/(1-(1-Pz)*pi0);
    maxFDR_mtx=c(maxFDR_mtx,maxFDR);
    
    qvalues_combLR=QValuesfun(rawp,pi0);
    qvalue_cf=maxFDR;
    selected=which(qvalues_combLR<qvalue_cf);
    Sel_qvalues_combLR=selected;
    
    pi1_act_mtx=c(pi1_act_mtx,length(Sel_qvalues_combLR)/length(rawp));
    N_COM=c(N_COM,list(Sel_qvalues_combLR));
    Num_mtx=c(Num_mtx,length(Sel_qvalues_combLR));
  }
  length(N_COM)
  length(quapoint_mtx)
  
  ####doing judging
  ##by max FDR
  pi1s_est_COM=1-pi0s_est_COM;
  Diff=sum(rawp<=Pz)/length(rawp)-pi1_act_mtx;
  
  ###
  loc=which.min(abs(Diff));
  Diff.loc=Diff[loc];
  selQuantile=quapoint_mtx[loc];
  pi0_Est=min(1,pi0s_est_COM[loc]);
  maxFDR.Pz=Pz*pi0_Est/(1-(1-Pz)*pi0_Est);
  
  if(Bplot)
  {
    windows();
    par(mfrow=c(1,2));
    hist(rawp,main="Histogram of p-value");
    gamma_ga=sapply(lambda_ga,f1,rawp=rawp);
    plot(lambda_ga,gamma_ga,type="l",main="Relationship of p- and q value",xlab=expression(lambda),ylab=expression(gamma),cex.lab=1.45,cex.axis=1.42)
    #par(xaxp=c(0,1,10));
    #axis(1);
    ##qvalues
    qValues=QValuesfun(rawp,pi0=pi0_Est);
    gammaq_ga=sapply(lambda_ga,f1,rawp=qValues);
    lines(lambda_ga,gammaq_ga,col="blue",lwd=2,lty="dashed")
    abline(v=Pz,col="black",lwd=2,lty="dotdash")
    abline(v=maxFDR.Pz,col="blue",lwd=2,lty="dotdash")
    text(0.75,0.6,labels=paste("L=",round(abs(Diff.loc),4),sep=""));
    leg=list(bquote("CPD of p-value"),bquote("CPD of q-value"),bquote("Pmax"==.(Pz)),bquote("FDRmax"==.(round(maxFDR.Pz,2))));
    legend("bottomright",legend=as.expression(leg),lwd=2,lty=c("solid","dashed","dotdash","dotdash"),col=c("black","blue","black","blue"));
  }
  
  return(list(pi0_Est=pi0_Est,selQuantile=selQuantile));
}
f1 <- function(cutoff,rawp){sum(rawp<cutoff)/length(rawp)*100};

##    Function to calculate q values    ##
QValuesfun<-function(rawp,pi0)
{
  order_rawp=sort(rawp);
  qvalues=pi0*length(order_rawp)*order_rawp/c(1:length(order_rawp));
  temp=cummin(qvalues[seq(length(qvalues),1,-1)])
  qvalues=temp[seq(length(temp),1,-1)];
  qvalues=qvalues[order(order(rawp))]
}

## Load data object ##
#hatch_methylBaseObj <- readRDS(paste0(workdir, 'dataObjects/hatchUnite_100minSmallestGroup_minCov5_filtered_normal.RDS'))

list_chr_df <- list()

for(i in 0:28){
  chr = paste0('chr', i)
  
  listName <- paste0('SLK063_ragtag_', chr)
  
  ## Load methylBase object ##
  hatch_methylBaseObj <- readRDS(file = file.path(paste0('~/JamesBazely_phdCode/Ch2/workDir/dataObjects/By_Chrom/', chr, '/', chr, '_uniteCovMinSmallestGroup.RDS')))
  
  ## Convert methylBase object to dataframe for easier data wrangling ##
  uniteCov_df <- as.data.frame(methylKit::getData(hatch_methylBaseObj))
  
  ## Add site names as rownames ##
  rownames(uniteCov_df) <- paste(uniteCov_df$chr, uniteCov_df$start, sep = ".")
  
  ## Remove unnecessary columns ##
  uniteCov_df <- uniteCov_df %>% dplyr::select(-start, -end, -strand)
  
  ## Remove redundant numTs column ##
  col_names <- colnames(uniteCov_df)
  cols_to_delete <- grep("^numTs", col_names)
  uniteCov_df <- uniteCov_df[, -cols_to_delete]
  
  ## To increase efficiency and memory demand, we run PQLseq per chromosome ## 
  uniteCov_df$chr <- as.factor(uniteCov_df$chr)
  
  list_chr_df[[listName]] <- uniteCov_df
}

## Check structure of data post-split ##
str(list_chr_df)
names(list_chr_df)

## Convert methylBase object to dataframe for easier data wrangling ##
uniteCov_df <- as.data.frame(methylKit::getData(hatch_methylBaseObj))

## Add site names as rownames ##
rownames(uniteCov_df) <- paste(uniteCov_df$chr, uniteCov_df$start, sep = ".")

## Remove unnecessary columns ##
uniteCov_df <- uniteCov_df %>% dplyr::select(-start, -end, -strand)

## Remove redundant numTs column ##
col_names <- colnames(uniteCov_df)
cols_to_delete <- grep("^numTs", col_names)
uniteCov_df <- uniteCov_df[, -cols_to_delete]

## To increase efficiency and memory demand, we split data and run PQLseq per chromosome ## 
uniteCov_df$chr <- as.factor(uniteCov_df$chr)
list_chr_df <- split(uniteCov_df, uniteCov_df$chr)

## Check structure of data post-split ##
str(list_chr_df)
names(list_chr_df)

####  Data Analysis                             ####
####    Prepare count tables per-chromosome     ####
list_chr_df_numCs <- list_chr_df
list_chr_df_numCs <- PrepNumCsFun(list_chr_df_numCs)

## Save each chromosome to a separate file  ##
lapply(names(list_chr_df_numCs), function(i)
  saveRDS(list_chr_df_numCs[[i]], file.path(workdir, paste0("dataObjects/By_Chrom/numCs/PQLseq_Input_NumCs_", i , ".RDS"))))

####    Prepare coverage tables per-chromosome  ####
list_chr_df_coverage <- list_chr_df
list_chr_df_coverage <- PrepCoverageFun(list_chr_df_coverage)

## Save each chromosome to a separate file ##
lapply(names(list_chr_df_coverage), function(i)
  saveRDS(list_chr_df_coverage[[i]], file.path(workdir, paste0("dataObjects/By_Chrom/coverage/PQLseq_Input_Coverage_", i , ".RDS"))))



####    Prepare theoretical count matrix        ####
# Read in metadata csv #
meta <- read.csv(file.path(datadir, 'combinedMetadata.csv')) %>%
  dplyr::rename('ind_num' = 'X.1')

# Create matrix with r=0 for all elements
gen_df <- as.data.frame(matrix(c(0), ncol = 116, nrow=116))
rownames(gen_df) <- meta$Sample
colnames(gen_df) <- meta$Sample
row_names <- rownames(gen_df)
col_names <- colnames(gen_df)

# If maternal ID in metadata matches (siblings), fill cell with 0.5
unique_mat_ids <- unique(meta$Mother) # Get unique values of "mat_id" from the metadata data frame

# Run loop:
# For each maternal ID, pull out all sample IDs with this maternal ID
for (id in unique_mat_ids) {
  sample_ids_to_replace <- meta[meta$Mother == id, ] %>% pull(Sample)
  
  # For each row and each column, if the row name and column name is in sample_ids_to_replace, fill cell with 0.5
  for (row_name in row_names) {
    for (col_name in col_names) {
      if (row_name %in% sample_ids_to_replace && col_name %in% sample_ids_to_replace) {
        gen_df[row_name, col_name] <- 0.5
      }
    }
  }
}

# If row name and column name are the same (i.e. same sample ID), fill cell with 1
for (row_name in row_names) {
  if (row_name %in% col_names) {
    gen_df[row_name, row_name] <- 1 
  }
}

# View
gen_df

# Rename column and rows to ind_name
rownames(gen_df) <- meta$ind_num
colnames(gen_df) <- meta$ind_num
rownames(gen_df) <- paste0("ind", rownames(gen_df))
colnames(gen_df) <- paste0("ind", colnames(gen_df))

# Convert to matrix
gen_matrix <- as.matrix(gen_df)

# Save
write.table(gen_matrix,
            file.path(workdir, "dataObjects/genRelMat.txt"),
            row.names=TRUE,
            col.names=TRUE,
            sep = " ",
            quote = FALSE
            )




####    Prepare phenotype vector                ####
## Load chr28 methylBase object to pull treatment vector ##
chr28_hatch_methylBaseObj <- readRDS(file = file.path(paste0('~/JamesBazely_phdCode/Ch2/workDir/dataObjects/By_Chrom/chr28/chr28_uniteCovMinSmallestGroup.RDS')))

## Take treatment as vector ##
trtVec <- chr28_hatch_methylBaseObj@treatment

## Save treatment vector ##
write.table(trtVec,
            file = file.path(workdir, "dataObjects/phenoInputTrt.txt"),
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)


####    Run PQLseq per-chromosome               ####
    ## SEE Ch2.EXTRA_perChromHatchDataPrep.R  ##
####    Merge per-chromosome PQLseq objects     ####
##  Instantiate lists  ##
List_fit <- list()
List_dfs_fit <- list() 

## Loop through each file and add to DF list ##
chrom_number <- 1:28
chrom_number <- append(chrom_number, '0', after=28)
chroms <- c(paste0("chr", chrom_number))

prefix <- "PQLseq_fit_" # File prefix

for (chr in chroms) {
  print(chr)
  List_fit[[ chr ]] <- readRDS(file.path(paste0(pqlObjDir, prefix, chr, ".RDS")))
  List_dfs_fit[[ chr ]] <- List_fit[[ chr ]]
}

## Bind list into DF ##
df_AllChrms <- do.call(rbind, List_dfs_fit)

## Ensure rownames are suitable for downstream analysis ##
rownames(df_AllChrms) <- gsub("^.*?\\.","", rownames(df_AllChrms)) # Remove everything before first period


####    Run SLIM multiple testing correction    ####
## Pull p values from PQLseq object ##
pvals <- df_AllChrms$pvalue

## Run slim correction on p values ##
qvals = {QValuesfun(pvals,
                    SLIMfunc(pvals,STA=.1,Divi=10,Pz=0.05,B=100,Bplot=FALSE)$pi0_Est)
}

## Add q values to table ##
slim_output <- df_AllChrms
slim_output$qvalue <- qvals

## Add q values to PQLseq output ##
slim_output <- df_AllChrms
slim_output$qvalue <- qvals

####    Merge PQLseq and methdiff objects       ####
##  Load methylDiff object  ##
methdiff_df <- readRDS(file.path('~/JamesBazely_phdCode/Ch2/workDir/dataObjects/Whole_Genome/hatch_wholeGenome_diffMeth.RDS'))

##  Prepare object for merging  ##
#methdiff_df <- as.data.frame(methylKit::getData(methdiff)) 
methdiff_df <- methdiff_df %>% dplyr::select( -pvalue, -qvalue) 
methdiff_df$siteloc <- paste(methdiff_df$chr, methdiff_df$start, sep = ".") # Add genomic location column
rownames(methdiff_df) <- methdiff_df$siteloc

##  Prepare SLIM-adj. PQLseq object for merging  ##
slim_output$siteloc <- rownames(slim_output)  # Add genomic location column
slim_output <- slim_output %>%
  dplyr::rename('SLIMqval' = 'qvalue') %>%
  dplyr::rename('SLIMpval' = 'pvalue')

##  Reorder two objects to ensure genomic order is identical prior to merging ##
reorder_idx <- match(methdiff_df$siteloc, slim_output$siteloc) 
sum(is.na(reorder_idx)) # Check
slim_output_reorder <- slim_output[reorder_idx,] 
identical(rownames(methdiff_df), rownames(slim_output_reorder)) # Check: TRUE

##  Merge the two ordered objects ##
merged_df <- add_column(methdiff_df, pvalue = slim_output_reorder$SLIMpval, .before = "meth.diff")
merged_df <- add_column(merged_df, qvalue = slim_output_reorder$SLIMqval, .before = "meth.diff")

##  Filter columns which failed to converge in PQLseq ##
merged_df$converged <- slim_output_reorder$converged # Add converged col
merged_df_converged <- merged_df[merged_df$converged == "TRUE",] # Filter out FALSE
nrow(merged_df_converged[merged_df_converged$qvalue == "0",]) # Check if any q=0 values left: 0, all good

##  Remove unnecessary columns  ##
merged_df$siteloc <- NULL
merged_df$converged <- NULL

### Convert back into methylDiff object by adding metadata ###
new_methdiff <- new(Class = "methylDiff", merged_df_converged,
                    sample.ids=methdiff@sample.ids,
                    assembly=methdiff@assembly,
                    context=methdiff@context,
                    treatment=methdiff@treatment,
                    destranded=methdiff@destranded,
                    resolution=methdiff@resolution,
                    names=methdiff@names,
                    row.names=rownames(merged_df_converged) # New row names with chr.pos
)



####    Subset for DMS    (q=0.05)                  ####
##  Select sites which pass DMS threshold (diff > 10 + q<0.05)  ##
PQL_DMS_10pc_q0.05_no0q  <-  merged_df_converged %>%
  filter(abs(meth.diff) > 10) %>%
  filter(qvalue <= 0.05)

##  Create analysis objects for DMS ##
##    GRanges object ##
##      Create vector of DMS with just contig name and position in contig   ##
myPos = paste(PQL_DMS_10pc_q0.05_no0q$chr, PQL_DMS_10pc_q0.05_no0q$end)
df <- data.frame(chr=sapply(strsplit(myPos, " "), `[`, 1),
                 start=sapply(strsplit(myPos, " "), `[`, 2),
                 end=sapply(strsplit(myPos, " "), `[`, 2))

##      Generate GRanges object     ###
GRanges_PQL_DMS <- makeGRangesFromDataFrame(df)

##    methylBase object ##
##      Load whole-genome methylBase object     ##
hatch_methylBaseALL <- readRDS(file.path(workdir, '/dataObjects/Whole_Genome/hatchUnite_100minSmallestGroup_minCov5_filtered_normal.RDS'))

##      Subset using GRanges object     ##
hatch_methylBaseDM <- selectByOverlap(hatch_methylBaseALL,GRanges_PQL_DMS)

## Generate percent methylation object ##
PQL_DMS_10pc_q0.05_no0q_percMeth <- percMethylation(hatch_methylBaseDM, rowids = TRUE)

##      Save objects      ##
saveRDS(PQL_DMS_10pc_q0.05_no0q, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.05_10perc_DMS.RDS'))
saveRDS(GRanges_PQL_DMS, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.05_10perc_granges.RDS'))
saveRDS(hatch_methylBaseDM, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.05_10perc_methylBase.RDS'))
saveRDS(PQL_DMS_10pc_q0.05_no0q_percMeth, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.05_10perc_percMeth.RDS'))

####    Subset for DMS    (q=0.01)                  ####
##  Select sites which pass DMS threshold (diff > 10 + q<0.01)  ##
PQL_DMS_10pc_q0.01_no0q  <-  merged_df_converged %>%
  filter(abs(meth.diff) > 10) %>%
  filter(qvalue <= 0.01)

##  Create analysis objects for DMS ##
##    GRanges object ##
##      Create vector of DMS with just contig name and position in contig   ##
myPos = paste(PQL_DMS_10pc_q0.01_no0q$chr, PQL_DMS_10pc_q0.01_no0q$end)
df <- data.frame(chr=sapply(strsplit(myPos, " "), `[`, 1),
                 start=sapply(strsplit(myPos, " "), `[`, 2),
                 end=sapply(strsplit(myPos, " "), `[`, 2))

##      Generate GRanges object     ###
GRanges_PQL_DMS <- makeGRangesFromDataFrame(df)

##    methylBase object ##
##      Load whole-genome methylBase object     ##
hatch_methylBaseALL <- readRDS(file.path(workdir, '/dataObjects/Whole_Genome/hatchUnite_100minSmallestGroup_minCov5_filtered_normal.RDS'))

##      Subset using GRanges object     ##
hatch_methylBaseDM <- selectByOverlap(hatch_methylBaseALL,GRanges_PQL_DMS)

## Generate percent methylation object ##
PQL_DMS_10pc_q0.01_no0q_percMeth <- percMethylation(hatch_methylBaseDM, rowids = TRUE)

##      Save objects      ##
saveRDS(PQL_DMS_10pc_q0.01_no0q, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_DMS.RDS'))
saveRDS(GRanges_PQL_DMS, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_granges.RDS'))
saveRDS(hatch_methylBaseDM, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_methylBase.RDS'))
saveRDS(PQL_DMS_10pc_q0.01_no0q_percMeth, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_percMeth.RDS'))




