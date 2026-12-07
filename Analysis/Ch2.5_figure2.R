####  Ch2.5_figure2.R ####

## Date: 16.04.2026 ##

## Created by: C.  Yen   ##
## Adapted by: J. Bazely ##

## Description:     ##
##  This code generates a Manhattan plot for adult and hatchling DMS,           ##
##  runs a PCA using adult and hatchling DMS                                    ##
##  and generates a manhattan plot of DMS genomic locations                     ##

####  Environment Preparation   ####
## Set directory paths ##
workdir <- '~/JamesBazely_phdCode/Ch2/workDir'                               
datadir <- '/gpfs/scratch/bty500/exampleDataFolder'                                                                  

## Load required packages ##
library(tidyverse)
library(ggpubr)
library(genomation)

## Load metadata ##
meta <- read.csv(file.path(workdir, 'dataObjects/metadata/combinedMetadata.csv'))
meta_adults <- meta[!duplicated(meta$Mother), ]
rownames(meta_adults) <- NULL

####  Data Analysis: Adults - PCA [OLD] ####
## Load required objects ##
adult_100_diffMeth_q0.01_10perc_percMeth <- readRDS(paste0(workdir, '/dataObjects/adult_100_diffMeth_q0.01_10perc_percMeth.RDS'))

## Prepare adult df for PCA ##
adult_100_diffMeth_q0.01_10perc_percMeth_t <- adult_100_diffMeth_q0.01_10perc_percMeth %>%
  as.matrix(.) %>%
  t(.)

## Remove zero variance sites ##
adult_100_diffMeth_q0.01_10perc_percMeth_t_noZeroVar <- adult_100_diffMeth_q0.01_10perc_percMeth_t[,apply(adult_100_diffMeth_q0.01_10perc_percMeth_t, 2, var) != 0] 

## Run PCA on DMS ##
PCA_adult_DMS <- prcomp(
  x = adult_100_diffMeth_q0.01_10perc_percMeth_t_noZeroVar,
  scale. = TRUE
)

## Find percentage variance explained ##
adultImportance <- summary(PCA_adult_DMS)
adultImportance$importance[1:2,1:2]

## Pull PC co-ordinates ##
pca_adult_DMS_coords <- as.data.frame(PCA_adult_DMS$x)

## Attach metadata ##
pca_adult_DMS_coords <- pca_adult_DMS_coords %>%
  rownames_to_column(var = 'Mother') %>%
  left_join(., meta_adults, by = 'Mother') %>%
  dplyr::rename('Parasite Status' = 'Cloacal_Parasites')

head(pca_adult_DMS_coords)

pca_adult_DMS_coords$`Parasite Status` <- gsub('yes', 'Infected Mothers', pca_adult_DMS_coords$`Parasite Status`)
pca_adult_DMS_coords$`Parasite Status` <- gsub('no', 'Uninfected Mothers', pca_adult_DMS_coords$`Parasite Status`)


## Plot DMS
pca_adult_DMS_plot <- ggplot(
  data = pca_adult_DMS_coords,
  aes(x = PC1, y = PC2, colour = `Parasite Status`, label = Mother)
) +
  geom_point(size = 3, alpha = 0.8) +
  scale_colour_manual(
    values = c(
      "Uninfected Mothers" = "#FAB0B4",
      "Infected Mothers"   = "#FF5F7C"
    )
  ) +
  stat_ellipse() +
  xlab(paste0('PC1 (', round(adultImportance$importance[2]*100, 1), '%)'))+
  ylab(paste0('PC2 (', round(adultImportance$importance[5]*100, 1), '%)'))+
  theme_pubr() +
  labs(
    title = 'C'
  ) +
  theme(
    plot.title = element_text(size = 20, face = 'bold'),
    plot.caption = element_text(hjust = 0.5, size = 12),
    axis.title = element_text(size = 14, face = 'bold'),
    legend.position = "none"
  )+
  geom_label()

## Print plot to console ##
pca_adult_DMS_plot


##  PERMANOVA of PCA results  ##
## Pull PC co-ordinates ##
pca_coords_adultDMS <- as.data.frame(PCA_adult_DMS$x)
cluster_factor <- meta_adults %>%
  column_to_rownames(var = 'Mother') %>%
  dplyr::select(Cloacal_Parasites)

cluster_factor <- as.vector(cluster_factor$Cloacal_Parasites)

## Generate distance measures ##
dist_matrix_adultDMS <- dist(pca_coords_adultDMS) 

## Check homogeneity of data dispersion ##
disp <- betadisper(dist_matrix_adultDMS, cluster_factor)
permutest(disp)

plot(disp)
boxplot(disp)

## Run permanova to test significance of relationshipe between infection & clustering ##
set.seed(42)
permanova_result <- adonis2(dist_matrix_adultDMS ~ cluster_factor, data = meta_adults)
permanova_result

              
####  Data Analysis: Adults - PCA [NEW:6.12.26] ####
## Load required objects ##
adult_100_diffMeth_q0.01_10perc_percMeth <- readRDS(
  paste0(workdir, '/dataObjects/adult_100_diffMeth_q0.01_10perc_percMeth.RDS')
)

## Prepare methylation matrix ##
adult_100_diffMeth_q0.01_10perc_percMeth_t <- adult_100_diffMeth_q0.01_10perc_percMeth %>%
  as.matrix() %>%
  t()

adult_100_diffMeth_q0.01_10perc_percMeth_t <- as.data.frame(
  adult_100_diffMeth_q0.01_10perc_percMeth_t
)

## Match metadata to methylation matrix ##
meta_adults <- meta_adults %>%
  dplyr::slice(
    match(rownames(adult_100_diffMeth_q0.01_10perc_percMeth_t), Mother)
  )

stopifnot(
  identical(
    rownames(adult_100_diffMeth_q0.01_10perc_percMeth_t),
    meta_adults$Mother
  )
)

## Set infection status ##
cluster_factor <- meta_adults$Cloacal_Parasites

## Generate distance matrix ##
dist_matrix_adultDMS <- dist(
  adult_100_diffMeth_q0.01_10perc_percMeth_t,
  method = 'euclidean'
)

## Check homogeneity of data dispersion ##
disp <- betadisper(dist_matrix_adultDMS, cluster_factor)

permutest(disp)

plot(disp)
boxplot(disp)

## Run PERMANOVA ##
set.seed(42)

permanova_result <- adonis2(
  dist_matrix_adultDMS ~ cluster_factor,
  data = meta_adults,
  permutations = 999
)

permanova_result



####  Data Analysis: Adults - Manhattan ####
####  Part 1: DMS annotation  ####
## Load percent methylation object ##
adult_100_diffMeth_q0.01_10perc_percMeth <- readRDS(paste0(workdir, '/dataObjects/adult_100_diffMeth_q0.01_10perc_percMeth.RDS'))

## Load required annotation files ##
myannotGff3 <- rtracklayer::readGFF(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/gff3s/CarCar_QM_v1.21.12_Sc_Chr0_LO.gff3'))
bedFile <- readTranscriptFeatures(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/bed12s/CarCar_QM_v1.21.12_Sc_Chr0_LO.bed12'),
                                  remove.unusual = FALSE,
                                  up.flank = 1500,
                                  down.flank = 500,
                                  unique.prom=FALSE
)

## remove "ID=" and everything after ";" to keep only gene ID in bed12 file ##
getName <- function(x) {sub(";.*", "", sub(".*ID=", "", x))}

for (i in 1:length(bedFile)){
  bedFile[[i]]$name <- getName(bedFile[[i]]$name)
}

## Get dataframe ready for conversion to GRanges object ##
CpG <- rownames(adult_100_diffMeth_q0.01_10perc_percMeth)

## Pull necessary substrings from site names ##
Chromosome <- sub("\\..*$", "", CpG)                # everything before first "."
start <- sub("^[^.]+\\.([^.]+)\\..*$", "\\1", CpG) # everything between first and second "."
end <- start

## Create dataframe for GRange object generation
DMSmeth <- data.frame(
  seqnames = Chromosome,
  start = as.integer(start), # ISSUE: don't use as.numeric here, storing values as doubles leads to 64-bit double-precision floating-point number issues!
  end = as.integer(start)
)

# Create GRanges object
GRangeOBJ <- makeGRangesFromDataFrame(DMSmeth, keep.extra.columns = TRUE)

## Annotate GRanges object with gene features using bed12 file  ##
A = annotateWithGeneParts(target = as(GRangeOBJ,"GRanges"), feature = bedFile)

## Add gene context to CpG info
#annotatedDF <- as.data.frame(A@members)
#annotatedDF <- cbind(annotatedDF, hatchMeth)

#annotatedDF <- annotatedDF %>%
#  mutate(
#    geneContext = case_when(prom == 1 ~ 'promoter',
#                            exon == 1 ~ 'exon',
#                            intron == 1 ~ 'intron',
#                            prom == 0 & exon == 0 & intron == 0 ~ 'intergenic'
#    ),
#    CpG_ID = paste0(seqnames, '.', start, '.', end)
#  ) 


# Assign the feature type to GRangeOBJ
# NB. Need to match names(myannotBed12), otherwise you get issues in next step when splitting annotation by genic vs intergenic
# Using info in A@members, replace rows where there are promoters, exons, introns or intergenic as appropriate
GRangeOBJ$featureType = ifelse(A@members[,1]==1, "promoters",
                               ifelse(A@members[,2]==1, "exons",
                                      ifelse(A@members[,3]==1, "introns", "intergenic")))

##

##
### Assign gene identities to DMS sites ###
##

## Case 1: the feature is GENIC -> get the annotation by intersection with bed file ##

# As DMS is on a gene (promoter, intron or exon), we now don't filter by distance from TSS for all DMS beforehand, otherwise 
# you could have a DMS at the end of a large gene that could be filtered out by accident

# Subset GRangesOBJ to retain DMS sites on genes only
GRangeOBJ1=GRangeOBJ[!GRangeOBJ$featureType %in% "intergenic"]

# Add empty column called geneInfo to fill with gene IDs
GRangeOBJ1$feature.name <- NA

add_geneInfo_genic <- function(x, GRangeOBJ, bedFile){
  ov = GenomicRanges::findOverlaps(
    bedFile[[x]],
    GRangeOBJ[GRangeOBJ$featureType %in% x,])
  ## Add gene annotation to subject GRanges (i.e. left join)
  mcols(GRangeOBJ[GRangeOBJ$featureType %in% x,])[subjectHits(ov), "feature.name"] = mcols(bedFile[[x]])[queryHits(ov), "name"]
  return(GRangeOBJ)
}

GRangeOBJ_ex = add_geneInfo_genic("exons", GRangeOBJ1, bedFile) # Add gene names for sites on exons
GRangeOBJ_ex_in = add_geneInfo_genic("introns", GRangeOBJ_ex, bedFile) # Add gene names for sites on introns
GRangeOBJ_genic = add_geneInfo_genic("promoters", GRangeOBJ_ex_in, bedFile) # Add gene names for sites on promoters

### Case 2: the feature is INTERGENIC: get the annotation by proximity to nearest TSS
# Heckwolf 2020: To be associated to a gene, the DMS had to be either inside the gene or,
# if intergenic, not further than 10 kb away from the TSS.

# Subset GRangesOBJ to retain intergenic sites only
GRangeOBJ2=GRangeOBJ[GRangeOBJ$featureType %in% "intergenic"]

a = annotateWithGeneParts(target = as(GRangeOBJ2,"GRanges"), feature = bedFile)

# Filter out sites that are further than 10 kb away from the TSS
rows2rm = which((a@dist.to.TSS$dist.to.feature>10000 | a@dist.to.TSS$dist.to.feature< -10000) &
                  rowSums(a@members) %in% 0)
if (is_empty(rows2rm)){  GRangeOBJ2 = GRangeOBJ2
} else { GRangeOBJ2 = GRangeOBJ2[-rows2rm,] }

# Re-annotate the subsetted object
b = annotateWithGeneParts(as(GRangeOBJ2,"GRanges"), bedFile)

# Get genes associated with these TSS
c = getAssociationWithTSS(b)

# Add these gene ID associations to GRangeOBJ2
GRangeOBJ2$feature.name=c$feature.name
GRangeOBJ_intergenic <- GRangeOBJ2

## Merge the 2 cases back together into single GRangesOBJ and clean up ##

# Merge
myGRangeOBJ=c(GRangeOBJ_genic, GRangeOBJ_intergenic)

annotDF = merge(myGRangeOBJ %>% data.frame() %>% dplyr::rename(chrom = seqnames), # Rename myGRangeOBJ column seqnames to chrom
                data.frame(subset(myannotGff3, ID %in% myGRangeOBJ$feature.name)) %>% # Subset annotGff3 for only genes associated to DMS in myGRangeOBJ
                  dplyr::select(c("ID", "Note","Ontology_term", "start","end","strand", "Parent"))  %>% # Extract only  desired fields then rename
                  dplyr::rename(feature.name=ID, start.gene = start, end.gene = end), by="feature.name")

annotDF <- annotDF %>%
  dplyr::rename(chr = chrom)


## Check that positions match! ##

## Remove columns for original pos/chrom after checking it still matches! ##
myGRangeOBJ$original_pos <- NULL
myGRangeOBJ$original_chrom <- NULL

#grepl('Calglandulin (Bothrops insularis OX=8723)', geneList)
#geneList2 <- gsub('Similar to ', '', geneList)
#geneList3 <- gsub(':.*', '', geneList2)
#geneList4 <- gsub('Protein of unknown function', '', geneList3)
#geneList5 <- paste0(geneList4, collapse=',')
#geneList5
#head(test)

## Add annotation info to percent methylation object ##
adult_DMS_percMethObj2 <- as.data.frame(adult_100_diffMeth_q0.01_10perc_percMeth) %>%
  rownames_to_column(var = 'DMSloc')

annotDF$DMSloc <- paste0(annotDF$chr, '.', annotDF$start, '.', annotDF$end)


adult_DMS_percMethObj_annot <- left_join(
  annotDF, adult_DMS_percMethObj2, by = 'DMSloc'
)

## Pull relevant information ##
str(adult_DMS_percMethObj_annot)
head(adult_DMS_percMethObj_annot)

str(adult_DMS_percMethObj_annot)
table(adult_DMS_percMethObj_annot$featureType)

adult_DMG <- unlist(adult_DMS_percMethObj_annot$Note)

adult_DMG <- gsub('Similar to ', '', adult_DMG)
adult_DMG <- gsub(':.*', '', adult_DMG)
cat(adult_DMG, sep = ',')


## Save annotated object ##
saveRDS(adult_DMS_percMethObj_annot, paste0(workdir, '/dataObjects/adult_100_diffMeth_q0.01_10perc_geneAnnotatedPercMeth.RDS'))



####  Part 2: Manhattan Plot  ####
## Load metadata ##
meta <- read.csv(file.path(workdir, 'dataObjects/combinedMetadata.csv'))
meta_adults <- meta[!duplicated(meta$Mother), ]

## 
adult_DMS_percMethObj_annot_t <- adult_DMS_percMethObj2 %>%
  column_to_rownames(var = 'DMSloc') %>%
  t(.) %>%
  as.data.frame(.) %>%
  rownames_to_column(var = 'Mother') %>%
  left_join(., meta_adults, by = 'Mother')

## Subset infected adults by DMS ##
infectedPercMeth <- adult_DMS_percMethObj_annot_t %>%
  filter(Cloacal_Parasites == 'yes') %>%
  column_to_rownames(var = 'Mother') %>%
  dplyr::select(-c(X.1, 
                   Sample,
                   Relocation,
                   Depth,
                   X,
                   Amount_cloacal_p, 
                   Other_Parasites, 
                   parasiteFactor,
                   Cloacal_Parasites)
  ) %>%
  t() %>%
  as.data.frame() %>%
  mutate(paraMeanMeth = unname(rowMeans(.))) %>%
  rownames_to_column(var = 'rownames') %>%
  mutate(chr   = gsub("\\..*", "", rownames),
         start = gsub(".*\\.", "", rownames),
         end   = gsub(".*\\.", "", rownames)
  ) %>%
  column_to_rownames(var = 'rownames')


## Subset uninfected adults by DMS ##
uninfectedPercMeth <- adult_DMS_percMethObj_annot_t %>%
  filter(Cloacal_Parasites == 'no') %>%
  column_to_rownames(var = 'Mother') %>%
  dplyr::select(-c(X.1, 
                   Sample,
                   Relocation,
                   Depth,
                   X,
                   Amount_cloacal_p, 
                   Other_Parasites, 
                   parasiteFactor,
                   Cloacal_Parasites)
  ) %>%
  t() %>%
  as.data.frame() %>%
  mutate(noParaMeanMeth = unname(rowMeans(.))) %>%
  rownames_to_column(var = 'rownames') %>%
  mutate(chr   = gsub("\\..*", "", rownames),
         start = gsub(".*\\.", "", rownames),
         end   = gsub(".*\\.", "", rownames)
  ) %>%
  column_to_rownames(var = 'rownames')


## Merge dataframes, keep only mean meths ##
meanPercMethPerTreat <- cbind(infectedPercMeth, uninfectedPercMeth) %>%
  dplyr::select(c(paraMeanMeth, noParaMeanMeth)) %>%
  rownames_to_column(var = 'rownames') %>%
  mutate(chr   = gsub("\\..*", "", rownames),
         start = gsub(".*\\.", "", rownames),
         end   = gsub(".*\\.", "", rownames),
         direction = ifelse(paraMeanMeth > noParaMeanMeth, 'HYPER', 'HYPO')
  ) %>%
  column_to_rownames(var = 'rownames')


head(meanPercMethPerTreat)

## Load assembly data ##
AssemDIR <- "/data/SBCS-EizaguirreLab/Turtle_Genome/00_Final_Assemblies"
df_chrms <- read.table(file.path("/data/SBCS-EizaguirreLab/Turtle_Genome/00_Final_Assemblies/CarCar_QM_v1.21.12_Sc_Chr0.fasta.fai") ) %>% dplyr::rename(
  chr = V1,
  Length = V2,
  Start = V3) %>%
  mutate(chrom_nr = as.numeric(gsub("SLK063_ragtag_chr", "", chr)),)%>% 
  arrange(chrom_nr) %>%
  mutate(gstart=lag(Length,default=0) %>% cumsum(),
         gend=gstart+Length, 
         type=LETTERS[2-(chrom_nr%%2)],
         gmid=(gstart + ((gend - gstart) / 2)  ) )


## Merge with DMS data ##
meanPercMethPerTreat_cumPos <- meanPercMethPerTreat %>%
  merge(x = ., by.x = c('chr'),
        df_chrms[ , c('chr', 'gstart')], by.y = c('chr')) %>%
  mutate(cumPos = as.integer(start)+gstart)

## Join annotated sites to generate labels ##
meanPercMethPerTreat_cumPos$start <- as.integer(meanPercMethPerTreat_cumPos$start)
meanPercMethPerTreat_cumPos <- left_join(meanPercMethPerTreat_cumPos, annotDF, by = c('chr', 'start')) %>%
  mutate(highestSite = if_else(
    paraMeanMeth > noParaMeanMeth, 'PARA', 'NOPARA'
  ))

## Create column indicating the correct point to label on the manhattan plot ##
## Then, use str_replace_all to coerce gene names into correct form
meanPercMethPerTreat_cumPos_withLabels <- meanPercMethPerTreat_cumPos %>%
  mutate(
    labelYpos = if_else(highestSite == "PARA", paraMeanMeth, noParaMeanMeth),
    labels = str_replace_all(Note, c(
      "Similar to " = "",
      " .*" = "",
      ":*" = "",
      "NULL" = "",
      "Protein" = ""
    ))
  )

##  Alternating colours for chromosome blocks  ##
chromCols=c("white","grey")

# For smaller chromosomes, x labels overlap. Make custom list of labels to add to x axis
x=12:22
my_labels = c(0:10, x[!x%%2] ) # list is 0-10 and every other number in x

# also want the midpoints of the chromosomes we label to specify x axis tick location
my_breaks = df_chrms %>%
  dplyr::filter(chrom_nr %in% my_labels) %>%
  dplyr::select(gmid) %>%
  as.vector() # must match label IDs

my_breaks <- my_breaks$gmid

### For methylation difference of DMS only ###
# Add lines at 10%md and 20%md to show cut offs
manhattanMethDiff <- ggplot() + # Chromosome shading
  geom_rect(data = df_chrms, aes(xmin = gstart, xmax = gend, ymin = -Inf, ymax = Inf, fill = type), alpha = .25, show.legend = FALSE) + 
  scale_fill_manual(name = "type", values = chromCols) + # Hyper / hypomethylation lines 
  geom_hline(yintercept = 25, color = 'grey', linetype = 'dashed') + 
  geom_hline(yintercept = 50, color = 'grey', linetype = 'dashed') + 
  geom_hline(yintercept = 75, color = 'grey', linetype = 'dashed') + # Lines between % DMS for treatment and control # 
  geom_linerange(data = meanPercMethPerTreat_cumPos, aes(x = cumPos, ymin = paraMeanMeth, ymax = noParaMeanMeth), linewidth = 1, alpha = 0.25, linetype = 'dashed') + 
  #scale_linetype_manual(values = c('HYPER' = 'solid', 'HYPO' = 'dotted'))+ # Infected data points # 
  geom_point(data = meanPercMethPerTreat_cumPos_withLabels, aes(x = cumPos, y = paraMeanMeth, color = "Infected"), size = 3.5) + 
  geom_point(data = meanPercMethPerTreat_cumPos_withLabels, aes(x = cumPos, y = noParaMeanMeth, color = "Uninfected"), size = 3.5) + # Labels # 
  geom_label_repel( data = meanPercMethPerTreat_cumPos_withLabels, aes(x = cumPos, y = labelYpos, label = labels), size = 4, color = "black", fill = "white", alpha = 0.8, label.size = 0.3, box.padding = 0.3, segment.color = "black", segment.size = 1, max.overlaps = Inf, label.r = unit(0.15, "lines"), force = 2 ) + 
  scale_color_manual( name = "Infection status", values = c( "Infected" = "#FF5F7C", "Uninfected" = "#FAB0B4" ), labels = c( "Infected" = "Infected mothers", "Uninfected" = "Uninfected mothers" ) ) + 
  scale_x_continuous( breaks = my_breaks, labels = my_labels )+ 
  xlab("Chromosome") + 
  ylab('% Methylation') + 
  labs( title = 'A' ) + 
  theme_pubr(legend = 'top') + 
  theme(plot.title = element_text(size=20, face = 'bold'),
        axis.title.x = element_text(size = 14, face = 'bold'),
        axis.title.y = element_text(size = 14, face = 'bold'),
        legend.text = element_text(size = 16),
        legend.title = element_blank(),
        plot.margin = ggplot2::margin(r = 0))

##  Density plot for manhattan  ##
densityMethDiff <- ggplot(data = meanPercMethPerTreat_cumPos_withLabels)+
  geom_density(aes(x = paraMeanMeth), fill = '#FF5F7C', linewidth = 0.5)+
  geom_density(aes(x = noParaMeanMeth), fill = '#FAB0B4', alpha = 0.9, linewidth = 0.5)+
  geom_vline(xintercept = 25, color = 'grey', linetype = 'dashed') + 
  geom_vline(xintercept = 50, color = 'grey', linetype = 'dashed') + 
  geom_vline(xintercept = 75, color = 'grey', linetype = 'dashed') +
  coord_flip()+
  theme_pubr()+
  theme(
    axis.title = element_blank(),
    axis.text  = element_blank(),
    axis.ticks = element_blank(),
    axis.line  = element_blank(),   
    panel.border = element_blank(),
    plot.margin = ggplot2::margin(r = 0))

## Show plot ##
manhattanMethDiff + densityMethDiff +
  plot_layout(widths = c(5, 1)) 



## Stats: Comparison of distributions using 2-sample K-S test ##
infectedDistrib <- meanPercMethPerTreat_cumPos_withLabels$paraMeanMeth
uninfectedDistrib <- meanPercMethPerTreat_cumPos_withLabels$noParaMeanMeth

ks_test <- ks.test(infectedDistrib, uninfectedDistrib)
ks_test

plot(ecdf(infectedDistrib), xlim = range(c(infectedDistrib, uninfectedDistrib)), col = "#FF5F7C")
plot(ecdf(uninfectedDistrib), add = TRUE, lty = "dashed", col = "#FAB0B4")

## Stats: Comparison of means using wilcoxon test ##
wilcox_test <- wilcox.test(infectedDistrib, uninfectedDistrib)
wilcox_test

####    Hatchlings ####
####  Data Analysis: Hatchlings - PCA [OLD - IMPUTED] ####
## Load required objects ##
hatch_100_diffMeth_q0.01_10perc_percMeth <- readRDS(paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_percMeth.RDS'))
hatch_percMeth_imputed <- t(readRDS(paste0(workdir, '/dataObjects/Whole_Genome/hatch_wholeGenome_imputed_percMeth.RDS')))
hatch_100_diffMeth_q0.01_10perc_percMeth_noNA <- hatch_100_diffMeth_q0.01_10perc_percMeth[complete.cases(hatch_100_diffMeth_q0.01_10perc_percMeth), ]

hatchDMSloc <- readRDS(paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_DMS.RDS'))

## subset global dataframe by these DMS ##
hatch_percMeth_DMS_t_noZeroVar_noNA <- hatch_100_diffMeth_q0.01_10perc_percMeth_imputed[,colnames(hatch_100_diffMeth_q0.01_10perc_percMeth_imputed) %in% DMSloc]

## Run PCA on DMS ##
library(pcaMethods)

PCA_hatch_DMS <- ppca(
  Matrix = t(hatch_100_diffMeth_q0.01_10perc_percMeth)
)

## Find percentage variance explained ##
hatchImportance <- summary(PCA_hatch_DMS)
hatchImportance$importance[1:2, 1:2]

## Pull PC co-ordinates ##
#pca_coords_hatchDMS <- as.data.frame(PCA_hatch_DMS$x)
pca_coords_hatchDMS <- PCA_hatch_DMS@scores
colnames(pca_coords_hatchDMS) <- c('PC1', 'PC2')

## Attach metadata ##
pca_coords_hatchDMS <- as.data.frame(pca_coords_hatchDMS) %>%
  rownames_to_column(var = 'Sample') %>%
  left_join(., meta, by = 'Sample') %>%
  dplyr::rename('Parasite Status' = 'Cloacal_Parasites')

head(pca_coords_hatchDMS)

pca_coords_hatchDMS$`Parasite Status` <- gsub('yes', 'Hatchlings of Infected Mothers', pca_coords_hatchDMS$`Parasite Status`)
pca_coords_hatchDMS$`Parasite Status` <- gsub('no', 'Hatchlings of Uninfected Mothers', pca_coords_hatchDMS$`Parasite Status`)


## Plot DMS
hatchDMS_PCA <- ggplot(data = pca_coords_hatchDMS, aes(x = PC1,
                                                       y = PC2,
                                                       colour = `Parasite Status`,
                                                       shape = Depth,
                                                       label = Sample))+
  geom_point(size = 3, alpha = 0.8)+
  scale_colour_manual(
    values = c("Hatchlings of Uninfected Mothers" = "#B1D0E0", "Hatchlings of Infected Mothers" = "#2AB"))+
  stat_ellipse()+
  xlab(paste0('PC1 (', round(hatchImportance$importance[2]*100, 1), '%)'))+
  ylab(paste0('PC2 (', round(hatchImportance$importance[5]*100, 1), '%)'))+
  theme_pubr()+
  labs(title = 'D')+
  theme(
    plot.title = element_text(size = 20, face = 'bold'),
    plot.caption = element_text(hjust = 0.5, size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = 'bold'),
    legend.position = 'none'
  )+
  geom_label()

hatchDMS_PCA

##  PERMANOVA of PCA results  ##
## Pull PC co-ordinates ##
pca_coords_hatchDMS <- as.data.frame(PCA_hatch_DMS$x)
cluster_factor <- meta %>%
  column_to_rownames(var = 'Sample') %>%
  dplyr::select(Cloacal_Parasites)

cluster_factor <- as.vector(cluster_factor$Cloacal_Parasites)

## Generate distance measures ##
dist_matrix_hatchDMS <- dist(pca_coords_hatchDMS) 

## Check homogeneity of data dispersion ##
disp <- betadisper(dist_matrix_hatchDMS, cluster_factor)
permutest(disp)

plot(disp)
boxplot(disp)

## Run permanova to test significance of relationship between infection & clustering ##
set.seed(42)
permanova_result <- adonis2(dist_matrix_hatchDMS ~ cluster_factor, data = meta)
permanova_result




####  Data Analysis: Hatchlings - PCA [OLD - NOT IMPUTED] ####
## Load required objects ##
hatch_100_diffMeth_q0.01_10perc_percMeth <- readRDS(paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_percMeth.RDS'))
hatch_percMeth_imputed <- t(readRDS(paste0(workdir, '/dataObjects/Whole_Genome/hatch_wholeGenome_imputed_percMeth.RDS')))
hatch_100_diffMeth_q0.01_10perc_percMeth_noNA <- hatch_100_diffMeth_q0.01_10perc_percMeth[complete.cases(hatch_100_diffMeth_q0.01_10perc_percMeth), ]

hatchDMSloc <- readRDS(paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_DMS.RDS'))

## subset global dataframe by these DMS ##
hatch_percMeth_DMS_t_noZeroVar_noNA <- hatch_100_diffMeth_q0.01_10perc_percMeth_imputed[,colnames(hatch_100_diffMeth_q0.01_10perc_percMeth_imputed) %in% DMSloc]

## Run PCA on DMS ##
library(pcaMethods)

PCA_hatch_DMS <- prcomp(
  t(hatch_100_diffMeth_q0.01_10perc_percMeth_noNA), center = T, scale = T
)

## Find percentage variance explained ##
hatchImportance <- summary(PCA_hatch_DMS)
hatchImportance$importance[1:2, 1:2]

## Pull PC co-ordinates ##
#pca_coords_hatchDMS <- as.data.frame(PCA_hatch_DMS$x)
pca_coords_hatchDMS <- PCA_hatch_DMS@scores
colnames(pca_coords_hatchDMS) <- c('PC1', 'PC2')

## Attach metadata ##
pca_coords_hatchDMS <- as.data.frame(pca_coords_hatchDMS) %>%
  rownames_to_column(var = 'Sample') %>%
  left_join(., meta, by = 'Sample') %>%
  dplyr::rename('Parasite Status' = 'Cloacal_Parasites')

head(pca_coords_hatchDMS)

pca_coords_hatchDMS$`Parasite Status` <- gsub('yes', 'Hatchlings of Infected Mothers', pca_coords_hatchDMS$`Parasite Status`)
pca_coords_hatchDMS$`Parasite Status` <- gsub('no', 'Hatchlings of Uninfected Mothers', pca_coords_hatchDMS$`Parasite Status`)


## Plot DMS
hatchDMS_PCA <- ggplot(data = pca_coords_hatchDMS, aes(x = PC1,
                                                       y = PC2,
                                                       colour = `Parasite Status`,
                                                       shape = Depth,
                                                       label = Sample))+
  geom_point(size = 3, alpha = 0.8)+
  scale_colour_manual(
    values = c("Hatchlings of Uninfected Mothers" = "#B1D0E0", "Hatchlings of Infected Mothers" = "#2AB"))+
  stat_ellipse()+
  xlab(paste0('PC1 (', round(hatchImportance$importance[2]*100, 1), '%)'))+
  ylab(paste0('PC2 (', round(hatchImportance$importance[5]*100, 1), '%)'))+
  theme_pubr()+
  labs(title = 'D')+
  theme(
    plot.title = element_text(size = 20, face = 'bold'),
    plot.caption = element_text(hjust = 0.5, size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = 'bold'),
    legend.position = 'none'
  )+
  geom_label()

hatchDMS_PCA

##  PERMANOVA of PCA results  ##
## Pull PC co-ordinates ##
pca_coords_hatchDMS <- as.data.frame(PCA_hatch_DMS$x)
cluster_factor <- meta %>%
  column_to_rownames(var = 'Sample') %>%
  dplyr::select(Cloacal_Parasites)

cluster_factor <- as.vector(cluster_factor$Cloacal_Parasites)

## Generate distance measures ##
dist_matrix_hatchDMS <- dist(pca_coords_hatchDMS) 

## Check homogeneity of data dispersion ##
disp <- betadisper(dist_matrix_hatchDMS, cluster_factor)
permutest(disp)

plot(disp)
boxplot(disp)

## Run permanova to test significance of relationship between infection & clustering ##
set.seed(42)
permanova_result <- adonis2(dist_matrix_hatchDMS ~ cluster_factor, data = meta)
permanova_result


####  Data Analysis: Hatchlings - PCA [NEW:NEW:6.12.26 - NOT IMPUTED] ####
## Load required objects ##
hatch_100_diffMeth_q0.01_10perc_percMeth <- readRDS(
  paste0(
    workdir,
    '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_percMeth.RDS'
  )
)

## Prepare hatchling methylation matrix ##
hatch_100_diffMeth_q0.01_10perc_percMeth_t <- hatch_100_diffMeth_q0.01_10perc_percMeth %>%
  as.matrix() %>%
  t() %>%
  as.data.frame()

## Match metadata to methylation matrix ##
sample_order <- rownames(hatch_100_diffMeth_q0.01_10perc_percMeth_t)

meta_hatch <- meta %>%
  dplyr::slice(match(sample_order, Sample))

stopifnot(
  !anyNA(meta_hatch$Sample),
  identical(
    rownames(hatch_100_diffMeth_q0.01_10perc_percMeth_t),
    meta_hatch$Sample
  )
)

## Set infection status ##
meta_hatch$Cloacal_Parasites <- factor(
  meta_hatch$Cloacal_Parasites
)

## Generate distance matrix ##
dist_matrix_hatchDMS <- dist(
  hatch_100_diffMeth_q0.01_10perc_percMeth_t,
  method = 'euclidean'
)

## Check homogeneity of data dispersion ##
disp <- betadisper(
  dist_matrix_hatchDMS,
  meta_hatch$Cloacal_Parasites
)

permutest(disp)

plot(disp)
boxplot(disp)

## Run PERMANOVA ##
set.seed(42)

permanova_result <- adonis2(
  dist_matrix_hatchDMS ~ Cloacal_Parasites,
  data = meta_hatch,
  permutations = 999
)

permanova_result
####  Data Analysis: Hatchlings - Manhattan ####
####  Part 1: DMS annotation  ####
## Load percent methylation object ##
hatch_100_diffMeth_q0.01_10perc_percMeth <- readRDS(paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_percMeth.RDS'))

## Load required annotation files ##
myannotGff3 <- rtracklayer::readGFF(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/gff3s/CarCar_QM_v1.21.12_Sc_Chr0_LO.gff3'))
bedFile <- readTranscriptFeatures(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/bed12s/CarCar_QM_v1.21.12_Sc_Chr0_LO.bed12'),
                                  remove.unusual = FALSE,
                                  up.flank = 1500,
                                  down.flank = 500,
                                  unique.prom=FALSE
)

## remove "ID=" and everything after ";" to keep only gene ID in bed12 file ##
getName <- function(x) {sub(";.*", "", sub(".*ID=", "", x))}

for (i in 1:length(bedFile)){
  bedFile[[i]]$name <- getName(bedFile[[i]]$name)
}

## Get dataframe ready for conversion to GRanges object ##
CpG <- rownames(hatch_100_diffMeth_q0.01_10perc_percMeth)

## Pull necessary substrings from site names ##
Chromosome <- sub("\\..*$", "", CpG)                # everything before first "."
start <- sub("^[^.]+\\.([^.]+)\\..*$", "\\1", CpG) # everything between first and second "."
end <- start

## Create dataframe for GRange object generation
DMSmeth <- data.frame(
  seqnames = Chromosome,
  start = as.integer(start), # ISSUE: don't use as.numeric here, storing values as doubles leads to 64-bit double-precision floating-point number issues!
  end = as.integer(start)
)

# Create GRanges object
GRangeOBJ <- makeGRangesFromDataFrame(DMSmeth, keep.extra.columns = TRUE)

## Annotate GRanges object with gene features using bed12 file  ##
A = annotateWithGeneParts(target = as(GRangeOBJ,"GRanges"), feature = bedFile)

## Add gene context to CpG info
#annotatedDF <- as.data.frame(A@members)
#annotatedDF <- cbind(annotatedDF, hatchMeth)

#annotatedDF <- annotatedDF %>%
#  mutate(
#    geneContext = case_when(prom == 1 ~ 'promoter',
#                            exon == 1 ~ 'exon',
#                            intron == 1 ~ 'intron',
#                            prom == 0 & exon == 0 & intron == 0 ~ 'intergenic'
#    ),
#    CpG_ID = paste0(seqnames, '.', start, '.', end)
#  ) 


# Assign the feature type to GRangeOBJ
# NB. Need to match names(myannotBed12), otherwise you get issues in next step when splitting annotation by genic vs intergenic
# Using info in A@members, replace rows where there are promoters, exons, introns or intergenic as appropriate
GRangeOBJ$featureType = ifelse(A@members[,1]==1, "promoters",
                               ifelse(A@members[,2]==1, "exons",
                                      ifelse(A@members[,3]==1, "introns", "intergenic")))

##

##
### Assign gene identities to DMS sites ###
##

## Case 1: the feature is GENIC -> get the annotation by intersection with bed file ##

# As DMS is on a gene (promoter, intron or exon), we now don't filter by distance from TSS for all DMS beforehand, otherwise 
# you could have a DMS at the end of a large gene that could be filtered out by accident

# Subset GRangesOBJ to retain DMS sites on genes only
GRangeOBJ1=GRangeOBJ[!GRangeOBJ$featureType %in% "intergenic"]

# Add empty column called geneInfo to fill with gene IDs
GRangeOBJ1$feature.name <- NA

add_geneInfo_genic <- function(x, GRangeOBJ, bedFile){
  ov = GenomicRanges::findOverlaps(
    bedFile[[x]],
    GRangeOBJ[GRangeOBJ$featureType %in% x,])
  ## Add gene annotation to subject GRanges (i.e. left join)
  mcols(GRangeOBJ[GRangeOBJ$featureType %in% x,])[subjectHits(ov), "feature.name"] = mcols(bedFile[[x]])[queryHits(ov), "name"]
  return(GRangeOBJ)
}

GRangeOBJ_ex = add_geneInfo_genic("exons", GRangeOBJ1, bedFile) # Add gene names for sites on exons
GRangeOBJ_ex_in = add_geneInfo_genic("introns", GRangeOBJ_ex, bedFile) # Add gene names for sites on introns
GRangeOBJ_genic = add_geneInfo_genic("promoters", GRangeOBJ_ex_in, bedFile) # Add gene names for sites on promoters

### Case 2: the feature is INTERGENIC: get the annotation by proximity to nearest TSS
# Heckwolf 2020: To be associated to a gene, the DMS had to be either inside the gene or,
# if intergenic, not further than 10 kb away from the TSS.

# Subset GRangesOBJ to retain intergenic sites only
GRangeOBJ2=GRangeOBJ[GRangeOBJ$featureType %in% "intergenic"]

a = annotateWithGeneParts(target = as(GRangeOBJ2,"GRanges"), feature = bedFile)

# Filter out sites that are further than 10 kb away from the TSS
rows2rm = which((a@dist.to.TSS$dist.to.feature>10000 | a@dist.to.TSS$dist.to.feature< -10000) &
                  rowSums(a@members) %in% 0)
if (is_empty(rows2rm)){  GRangeOBJ2 = GRangeOBJ2
} else { GRangeOBJ2 = GRangeOBJ2[-rows2rm,] }

# Re-annotate the subsetted object
b = annotateWithGeneParts(as(GRangeOBJ2,"GRanges"), bedFile)

# Get genes associated with these TSS
c = getAssociationWithTSS(b)

# Add these gene ID associations to GRangeOBJ2
GRangeOBJ2$feature.name=c$feature.name
GRangeOBJ_intergenic <- GRangeOBJ2

## Merge the 2 cases back together into single GRangesOBJ and clean up ##

# Merge
myGRangeOBJ=c(GRangeOBJ_genic, GRangeOBJ_intergenic)

annotDF = merge(myGRangeOBJ %>% data.frame() %>% dplyr::rename(chrom = seqnames), # Rename myGRangeOBJ column seqnames to chrom
                data.frame(subset(myannotGff3, ID %in% myGRangeOBJ$feature.name)) %>% # Subset annotGff3 for only genes associated to DMS in myGRangeOBJ
                  dplyr::select(c("ID", "Note","Ontology_term", "start","end","strand", "Parent"))  %>% # Extract only  desired fields then rename
                  dplyr::rename(feature.name=ID, start.gene = start, end.gene = end), by="feature.name")

annotDF <- annotDF %>%
  dplyr::rename(chr = chrom)

annotDF$Ontology_term

## Check that positions match! ##

## Remove columns for original pos/chrom after checking it still matches! ##
myGRangeOBJ$original_pos <- NULL
myGRangeOBJ$original_chrom <- NULL

#grepl('Calglandulin (Bothrops insularis OX=8723)', geneList)
#geneList2 <- gsub('Similar to ', '', geneList)
#geneList3 <- gsub(':.*', '', geneList2)
#geneList4 <- gsub('Protein of unknown function', '', geneList3)
#geneList5 <- paste0(geneList4, collapse=',')
#geneList5
#head(test)

## Add annotation info to percent methylation object ##
hatch_DMS_percMethObj2 <- as.data.frame(hatch_100_diffMeth_q0.01_10perc_percMeth) %>%
  rownames_to_column(var = 'DMSloc')

annotDF$DMSloc <- paste0(annotDF$chr, '.', annotDF$start, '.', annotDF$end)


hatch_DMS_percMethObj_annot <- left_join(
  annotDF, hatch_DMS_percMethObj2, by = 'DMSloc'
)

## Pull relevant information ##
str(hatch_DMS_percMethObj_annot)
head(hatch_DMS_percMethObj_annot)

str(hatch_DMS_percMethObj_annot)
table(hatch_DMS_percMethObj_annot$featureType)

hatch_DMG <- unlist(hatch_DMS_percMethObj_annot$Note)

hatch_DMG <- gsub('Similar to ', '', hatch_DMG)
hatch_DMG <- gsub(':.*', '', hatch_DMG)
cat(hatch_DMG, sep = ',')


## Save annotated object ##
saveRDS(hatch_DMS_percMethObj_annot, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_geneAnnotatedPercMeth.RDS'))



####  Part 2: Manhattan Plot  ####

## Load metadata ##
meta <- read.csv(file.path(workdir, 'dataObjects/combinedMetadata.csv'))

## 
hatch_DMS_percMethObj_annot_t <- hatch_DMS_percMethObj2 %>%
  column_to_rownames(var = 'DMSloc') %>%
  t(.) %>%
  as.data.frame(.) %>%
  rownames_to_column(var = 'Sample') %>%
  left_join(., meta, by = 'Sample')

## Subset infected hatchs by DMS ##
infectedPercMeth <- hatch_DMS_percMethObj_annot_t %>%
  filter(Cloacal_Parasites == 'yes') %>%
  column_to_rownames(var = 'Sample') %>%
  dplyr::select(-c(X.1, 
                   Mother,
                   Relocation,
                   Depth,
                   X,
                   Amount_cloacal_p, 
                   Other_Parasites, 
                   parasiteFactor,
                   Cloacal_Parasites)
  ) %>%
  t() %>%
  as.data.frame() %>%
  mutate(paraMeanMeth = unname(rowMeans(., na.rm = TRUE))) %>%
  rownames_to_column(var = 'rownames') %>%
  mutate(chr   = gsub("\\..*", "", rownames),
         start = gsub(".*\\.", "", rownames),
         end   = gsub(".*\\.", "", rownames)
  ) %>%
  column_to_rownames(var = 'rownames')


## Subset uninfected hatchs by DMS ##
uninfectedPercMeth <- hatch_DMS_percMethObj_annot_t %>%
  filter(Cloacal_Parasites == 'no') %>%
  column_to_rownames(var = 'Sample') %>%
  dplyr::select(-c(X.1, 
                   Mother,
                   Relocation,
                   Depth,
                   X,
                   Amount_cloacal_p, 
                   Other_Parasites, 
                   parasiteFactor,
                   Cloacal_Parasites)
  ) %>%
  t() %>%
  as.data.frame() %>%
  mutate(noParaMeanMeth = unname(rowMeans(., na.rm = TRUE))) %>%
  rownames_to_column(var = 'rownames') %>%
  mutate(chr   = gsub("\\..*", "", rownames),
         start = gsub(".*\\.", "", rownames),
         end   = gsub(".*\\.", "", rownames)
  ) %>%
  column_to_rownames(var = 'rownames')


## Merge dataframes, keep only mean meths ##
meanPercMethPerTreat <- cbind(infectedPercMeth, uninfectedPercMeth) %>%
  dplyr::select(c(paraMeanMeth, noParaMeanMeth)) %>%
  rownames_to_column(var = 'rownames') %>%
  mutate(chr   = gsub("\\..*", "", rownames),
         start = gsub(".*\\.", "", rownames),
         end   = gsub(".*\\.", "", rownames),
         direction = ifelse(paraMeanMeth > noParaMeanMeth, 'HYPER', 'HYPO')
  ) %>%
  column_to_rownames(var = 'rownames')

head(meanPercMethPerTreat)

## Load assembly data ##
AssemDIR <- "/data/SBCS-EizaguirreLab/Turtle_Genome/00_Final_Assemblies"
df_chrms <- read.table(file.path("/data/SBCS-EizaguirreLab/Turtle_Genome/00_Final_Assemblies/CarCar_QM_v1.21.12_Sc_Chr0.fasta.fai") ) %>% dplyr::rename(
  chr = V1,
  Length = V2,
  Start = V3) %>%
  mutate(chrom_nr = as.numeric(gsub("SLK063_ragtag_chr", "", chr)),)%>% 
  arrange(chrom_nr) %>%
  mutate(gstart=lag(Length,default=0) %>% cumsum(),
         gend=gstart+Length, 
         type=LETTERS[2-(chrom_nr%%2)],
         gmid=(gstart + ((gend - gstart) / 2)  ) )


## Merge with DMS data ##
meanPercMethPerTreat_cumPos <- meanPercMethPerTreat %>%
  merge(x = ., by.x = c('chr'),
        df_chrms[ , c('chr', 'gstart')], by.y = c('chr')) %>%
  mutate(cumPos = as.integer(start)+gstart)

## Create hyper/hypo-only dataframe ##
#meanPercMethPerTreat_cumPos_notInter <- meanPercMethPerTreat_cumPos %>%
#  filter(paraMeanMeth <= 25 | paraMeanMeth >= 75 | noParaMeanMeth <= 25 | noParaMeanMeth >= 75)

## Join annotated sites to generate labels ##
meanPercMethPerTreat_cumPos$start <- as.integer(meanPercMethPerTreat_cumPos$start)
meanPercMethPerTreat_cumPos <- left_join(meanPercMethPerTreat_cumPos, annotDF, by = c('chr', 'start')) %>%
  mutate(highestSite = if_else(
    paraMeanMeth > noParaMeanMeth, 'PARA', 'NOPARA'
  ))

## Create column indicating the correct point to label on the manhattan plot ##
## Then, use str_replace_all to coerce gene names into correct form
meanPercMethPerTreat_cumPos_withLabels <- meanPercMethPerTreat_cumPos %>%
  mutate(
    labelYpos = if_else(highestSite == "PARA", paraMeanMeth, noParaMeanMeth),
    labels = str_replace_all(Note, c(
      "Similar to " = "",
      " .*" = "",
      ":*" = "",
      "NULL" = "",
      "Protein" = ""
    ))
  )

##  Alternating colours for chromosome blocks  ##
chromCols=c("white","grey")

# Colours for data points
dataCols = c('#FF5F7C', '#2ABAE5')

# For smaller chromosomes, x labels overlap. Make custom list of labels to add to x axis
x=12:22
my_labels = c(0:10, x[!x%%2] ) # list is 0-10 and every other number in x

# also want the midpoints of the chromosomes we label to specify x axis tick location
my_breaks = df_chrms %>%
  dplyr::filter(chrom_nr %in% my_labels) %>%
  dplyr::select(gmid) %>%
  as.vector() # must match label IDs

my_breaks <- my_breaks$gmid

### For methylation difference of DMS only ###
# Add lines at 10%md and 20%md to show cut offs
manhattanMethDiff <- ggplot() + # Chromosome shading
  geom_rect(data = df_chrms, aes(xmin = gstart, xmax = gend, ymin = -Inf, ymax = Inf, fill = type), alpha = .25, show.legend = FALSE) + 
  scale_fill_manual(name = "type", values = chromCols) + # Hyper / hypomethylation lines 
  geom_hline(yintercept = 25, color = 'grey', linetype = 'dashed') + 
  geom_hline(yintercept = 50, color = 'grey', linetype = 'dashed') + 
  geom_hline(yintercept = 75, color = 'grey', linetype = 'dashed') + # Lines between % DMS for treatment and control # 
  geom_linerange(data = meanPercMethPerTreat_cumPos, aes(x = cumPos, ymin = paraMeanMeth, ymax = noParaMeanMeth), linewidth = 1, alpha = 0.25, linetype = 'dashed') + 
  #scale_linetype_manual(values = c('HYPER' = 'solid', 'HYPO' = 'dotted'))+ # Infected data points # 
  geom_point(data = meanPercMethPerTreat_cumPos_withLabels, aes(x = cumPos, y = paraMeanMeth, color = "Infected"), size = 3.5) + 
  geom_point(data = meanPercMethPerTreat_cumPos_withLabels, aes(x = cumPos, y = noParaMeanMeth, color = "Uninfected"), size = 3.5) + # Labels # 
  geom_label_repel( data = meanPercMethPerTreat_cumPos_withLabels, aes(x = cumPos, y = labelYpos, label = labels), size = 4, color = "black", fill = "white", alpha = 0.8, label.size = 0.3, box.padding = 0.3, segment.color = "black", segment.size = 1, max.overlaps = Inf, label.r = unit(0.15, "lines"), force = 2 ) + 
  scale_color_manual( name = "Infection status", values = c( "Infected" = "#2AB", "Uninfected" = "#B1D0E0" ), labels = c( "Infected" = "Hatchlings of Infected Mothers", "Uninfected" = "Hatchlings of Uninfected Mothers" ) ) + 
  scale_x_continuous( breaks = my_breaks, labels = my_labels )+ 
  xlab("Chromosome") + 
  ylab('% Methylation') + 
  labs( title = 'A' ) + 
  theme_pubr(legend = 'top') + 
  theme(plot.title = element_text(size=20, face = 'bold'),
        axis.title.x = element_text(size = 14, face = 'bold'),
        axis.title.y = element_text(size = 14, face = 'bold'),
        legend.text = element_text(size = 16),
        legend.title = element_blank(),
        plot.margin = ggplot2::margin(r = 0))

##  Density plot for manhattan  ##
densityMethDiff <- ggplot(data = meanPercMethPerTreat_cumPos_withLabels)+
  geom_density(aes(x = paraMeanMeth), fill = '#2AB', linewidth = 0.5)+
  geom_density(aes(x = noParaMeanMeth), fill = '#B1D0E0', alpha = 0.9, linewidth = 0.5)+
  geom_vline(xintercept = 25, color = 'grey', linetype = 'dashed') + 
  geom_vline(xintercept = 50, color = 'grey', linetype = 'dashed') + 
  geom_vline(xintercept = 75, color = 'grey', linetype = 'dashed') +
  coord_flip()+
  theme_pubr()+
  theme(
    axis.title = element_blank(),
    axis.text  = element_blank(),
    axis.ticks = element_blank(),
    axis.line  = element_blank(),   
    panel.border = element_blank(),
    plot.margin = ggplot2::margin(r = 0))

## Show plot ##
manhattanMethDiff + densityMethDiff +
  plot_layout(widths = c(5, 1)) 


## Stats: Comparison of distributions using 2-sample K-S test ##
infectedDistrib <- meanPercMethPerTreat_cumPos_withLabels$paraMeanMeth
uninfectedDistrib <- meanPercMethPerTreat_cumPos_withLabels$noParaMeanMeth

ks_test <- ks.test(infectedDistrib, uninfectedDistrib)
ks_test

plot(ecdf(infectedDistrib), xlim = range(c(infectedDistrib, uninfectedDistrib)), col = "#2AB")
plot(ecdf(uninfectedDistrib), add = TRUE, lty = "dashed", col = "#B1D0E0")


## Stats: Comparison of means using wilcoxon test ##
wilcox_test <- wilcox.test(infectedDistrib, uninfectedDistrib)
wilcox_test











## Test other PCs ##
ggplot(pca_adult_DMS_coords, aes(x = PC1, y = PC2, colour = `Parasite Status`))+
  geom_point()

ggplot(pca_adult_DMS_coords, aes(x = PC1, y = PC3, colour = `Parasite Status`))+
  geom_point()+
  stat_ellipse()

ggplot(pca_adult_DMS_coords, aes(x = PC2, y = PC3, colour = `Parasite Status`))+
  geom_point()+
  stat_ellipse()
