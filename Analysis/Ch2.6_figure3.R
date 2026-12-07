####  Ch2.6_figure3.R      ####

## Date: 24.04.2026 ##

## Created by: C. Yen ##
## Adapted by: J. Bazely ##


####  Environment Preparation   ####
## Load libraries ##
list.of.packages <- c("tidyverse", "methylKit", "genomation", "rtracklayer", "devtools",
                      "forcats", "stringr", "purrr", "gtable") # graphical libraries

# Create function to install packages if they don't exist
ipak <- function(pkg){
  new.pkg <- pkg[!(pkg %in% installed.packages()[, "Package"])]
  if (length(new.pkg)){
    install.packages(new.pkg, dependencies = TRUE,repos = "http://cran.us.r-project.org")}
  sapply(pkg, require, character.only = TRUE)
}

ipak(list.of.packages)

library(BiocManager)

list.bioc <- c("AnnotationDbi",
               "Category", # for hypergeometric GO test
               "GenomicFeatures",## for annotation
               "GenomicRanges",
               "GOstats", # for GO analysis
               "GSEABase")  # for GO term GeneSetCollection           
ipak2 <- function(pkg){
  new.pkg <- pkg[!(pkg %in% installed.packages()[, "Package"])]
  if (length(new.pkg)){
    BiocManager::install(new.pkg)}
  sapply(pkg, require, character.only = TRUE)
}

ipak2(list.bioc)

## For GO enrichment (needs "GOstats" & "GSEABase" installed)
# install_github("asishallab/goEnrichment")
library(goEnrichment)


## Set directory paths ##
workdir <- '~/JamesBazely_phdCode/Ch2/workDir'                               
datadir <- '/gpfs/scratch/bty500/exampleDataFolder'                                                                  


####    Adult GO Enrichment Analysis      ####
## Load GFF3 annotation ##
myannotGff3 <- rtracklayer::readGFF(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/gff3s/CarCar_QM_v1.21.12_Sc_Chr0_LO.gff3'))

## Load full uniteCov object (used for background gene universe) ##
uniteCov <- readRDS(paste0(workdir, '/dataObjects/adultUnite_100_minCov5_filtered_normal.RDS'))

##  Load DMS object  ##
DMSobject <- readRDS(paste0(workdir, '/dataObjects/adult_100_diffMeth_q0.01_10perc_DMS.RDS'))


###        Data Preparation        ###
##  Create GO-annotated gene universe ##  
gene_universe <- data.frame(
  subsetByOverlaps(GRanges(myannotGff3), GRanges(uniteCov))) %>%
  filter(lengths(Ontology_term) != 0) %>%
  filter(type %in% "gene") %>%
  dplyr::select(ID, Ontology_term) %>%
  mutate(go_linkage_type = "IEA") %>%
  relocate(Ontology_term, go_linkage_type, ID) %>%
  tidyr::unnest(Ontology_term) %>%
  data.frame()


length(unique(gene_universe$ID))  # Total GO-annotated genes in universe

##  Create gene set collection  ##
goFrame <- AnnotationDbi::GOFrame(gene_universe, organism="Caretta caretta")
goAllFrame <- GOAllFrame(goFrame)
gsc_universe <- GeneSetCollection(goAllFrame, setType = GOCollection())


# Split into hyper and hypo DMS
hyperDMS <- DMSobject[DMSobject$meth.diff > 0, ]
hypoDMS <- DMSobject[DMSobject$meth.diff < 0, ]

## Extract positions of DMS to GRanges object ##

# Create vector of DMS with just contig name and position in contig
myPos_DMS = paste(DMSobject$chr, DMSobject$end)
myPos_hyper = paste(hyperDMS$chr, hyperDMS$end)
myPos_hypo = paste(hypoDMS$chr, hypoDMS$end)

# Change the Pos vector into a dataframe): called df
df_DMS <- data.frame(chr=sapply(strsplit(myPos_DMS, " "), `[`, 1),
                     start=sapply(strsplit(myPos_DMS, " "), `[`, 2),
                     end=sapply(strsplit(myPos_DMS, " "), `[`, 2))

df_hyper <- data.frame(chr=sapply(strsplit(myPos_hyper, " "), `[`, 1),
                       start=sapply(strsplit(myPos_hyper, " "), `[`, 2),
                       end=sapply(strsplit(myPos_hyper, " "), `[`, 2))

df_hypo <- data.frame(chr=sapply(strsplit(myPos_hypo, " "), `[`, 1),
                      start=sapply(strsplit(myPos_hypo, " "), `[`, 2),
                      end=sapply(strsplit(myPos_hypo, " "), `[`, 2))

##  Create GRanges object from DMS df  ##
GRanges_DMSobject_DMS <- makeGRangesFromDataFrame(df_DMS)
GRanges_DMSobject_hyper <- makeGRangesFromDataFrame(df_hyper)
GRanges_DMSobject_hypo <- makeGRangesFromDataFrame(df_hypo)

##  Combined subuniverse ##
subuniverse_DMS <- data.frame(
  subsetByOverlaps(GRanges(myannotGff3), GRanges(GRanges_DMSobject_DMS))) %>% # Subset CpGs in DMS only
  filter(lengths(Ontology_term)!=0) %>% # rm non existing GO terms
  filter(type %in% "gene")  %>% # keep all the genes with GO terms
  dplyr::select(c("ID", "Ontology_term")) %>%
  mutate(go_linkage_type = "IEA") %>% #NB: IEA but not necessarily true, but needed for further algo
  relocate("Ontology_term","go_linkage_type","ID") %>%
  tidyr::unnest(Ontology_term) %>% # 1 GO per line (was a list before in this column)
  data.frame()

## Hyper only ##
subuniverse_hyper <- data.frame(
  subsetByOverlaps(GRanges(myannotGff3), GRanges(GRanges_DMSobject_hyper))) %>% # Subset CpGs in DMS only
  filter(lengths(Ontology_term)!=0) %>% # rm non existing GO terms
  filter(type %in% "gene")  %>% # keep all the genes with GO terms
  dplyr::select(c("ID", "Ontology_term")) %>%
  mutate(go_linkage_type = "IEA") %>% #NB: IEA but not necessarily true, but needed for further algo
  relocate("Ontology_term","go_linkage_type","ID") %>%
  tidyr::unnest(Ontology_term) %>% # 1 GO per line (was a list before in this column)
  data.frame()

subuniverse_hyper$ID %>% unique %>% length # 40 genes with GO annotations in hyper DMS

## Hypo only ##
subuniverse_hypo <- data.frame(
  subsetByOverlaps(GRanges(myannotGff3), GRanges(GRanges_DMSobject_hypo))) %>% # Subset CpGs in DMS only
  filter(lengths(Ontology_term)!=0) %>% # rm non existing GO terms
  filter(type %in% "gene")  %>% # keep all the genes with GO terms
  dplyr::select(c("ID", "Ontology_term")) %>%
  mutate(go_linkage_type = "IEA") %>% #NB: IEA but not necessarily true, but needed for further algo
  relocate("Ontology_term","go_linkage_type","ID") %>%
  tidyr::unnest(Ontology_term) %>% # 1 GO per line (was a list before in this column)
  data.frame()

subuniverse_hypo$ID %>% unique %>% length # 54 genes with GO annotations in hypo DMS

##  Setup functions to run hypergeometric GO tests  ##
runTestHypGeom <- function(subuniverse, onto){
  ## Constructing a GOHyperGParams objects or KEGGHyperGParams objects from a GeneSetCollection
  ## Then run hypergeometric test:
  GO_NO_fdr <- hyperGTest(GSEAGOHyperGParams(name="GO_set",
                                             geneSetCollection = gsc_universe,
                                             geneIds = as.vector(unique(subuniverse$ID)), # gene ids for the selected gene set
                                             universeGeneIds = unique(gene_universe$ID),
                                             ontology = onto, # ("BP", "CC", or "MF")
                                             pvalueCutoff = 0.05,
                                             conditional = TRUE, # see note above
                                             testDirection = "over")) # over represented GO terms
  ## Use GOEnrich as a wrapper around GOStat for extra FDR comparison
  ## Does not solve all issues, but better than nothing. See: https://support.bioconductor.org/p/5571/
  GO_fdr <- joinGOEnrichResults(goEnrichTest(gsc=gsc_universe,
                                             gene.ids = as.vector(unique(subuniverse$ID)),# genes in selected gene set
                                             univ.gene.ids = unique(gene_universe$ID),
                                             ontologies = onto, # A string for GO to use ("BP", "CC", or "MF")
                                             pvalue.cutoff = 0.05,
                                             cond = TRUE, # see note above
                                             test.dir = "over"),# over represented GO terms
                                p.adjust.method = "fdr")        
  return(list(GO_NO_fdr=GO_NO_fdr, GO_fdr=GO_fdr))
}  
makeGO <- function(subuniverse){
  GO_MF <- runTestHypGeom(subuniverse = subuniverse, onto = "MF")
  GO_CC <- runTestHypGeom(subuniverse = subuniverse, onto = "CC")
  GO_BP <- runTestHypGeom(subuniverse = subuniverse, onto = "BP")
  ## Get percentage of genes over reppresented in universe
  dfMFperc = GO_MF$GO_NO_fdr %>% summary() %>% mutate(genePercent = Count/Size*100) %>% 
    dplyr::select(c("Term", "genePercent")) %>% dplyr::rename(GO.name=Term)
  dfCCperc = GO_CC$GO_NO_fdr %>% summary() %>% mutate(genePercent = Count/Size*100) %>% 
    dplyr::select(c("Term", "genePercent")) %>% dplyr::rename(GO.name=Term)
  dfBPperc = GO_BP$GO_NO_fdr %>% summary() %>% mutate(genePercent = Count/Size*100) %>% 
    dplyr::select(c("Term", "genePercent")) %>% dplyr::rename(GO.name=Term)
  ## Add this information to FDR corrected table
  GO_MF_all = merge(GO_MF$GO_fdr, dfMFperc)
  GO_CC_all = merge(GO_CC$GO_fdr, dfCCperc)
  GO_BP_all = merge(GO_BP$GO_fdr, dfBPperc)
  ## Merge the df MP and BP
  adult_dfGO = rbind(GO_MF_all, GO_CC_all, GO_BP_all)
  adult_dfGO = adult_dfGO %>% mutate(Term = factor(x = GO.term, levels = GO.term))
  ## Relabel GO group names
  adult_dfGO$GO.category[adult_dfGO$GO.category %in% "CC"]="Cellular components"
  adult_dfGO$GO.category[adult_dfGO$GO.category %in% "BP"]="Biological processes"
  adult_dfGO$GO.category[adult_dfGO$GO.category %in% "MF"]="Molecular functions"
  return(adult_dfGO)
}

##  Run makeGO function on subuniverses ##
adult_dfGO_DMS = makeGO(subuniverse_DMS) 
adult_dfGO_DMS$Type = "DMS"



###     Split by Hyper and Hypo     ###

# # Run makeGO function on subuniverses
adult_dfGO_DMS_hyper = makeGO(subuniverse_hyper)
adult_dfGO_DMS_hyper$Type = "Hyper"

adult_dfGO_DMS_hypo = makeGO(subuniverse_hypo)
adult_dfGO_DMS_hypo$Type = "Hypo"

adult_dfGO = merge(adult_dfGO_DMS_hyper, adult_dfGO_DMS_hypo, all = TRUE)

adult_dfGO_0.01 = merge(adult_dfGO_DMS_hyper, adult_dfGO_DMS_hypo, all = TRUE) %>%
  filter(p.value.adjusted < 0.01)

adult_dfGO_10perc <- merge(adult_dfGO_DMS_hyper, adult_dfGO_DMS_hypo, all = TRUE) %>%
  filter(genePercent > 10)

adult_dfGO$GO.name
table(adult_dfGO$Type)
table(adult_dfGO$GO.category)
table(adult_dfGO_DMS_hyper$GO.category)
table(adult_dfGO_DMS_hypo$GO.category)

adult_dfGO[adult_dfGO$GO.category == 'Biological processes',]
adult_dfGO[adult_dfGO$GO.category == 'Molecular functions',]

## Find GO term with lowest p value ##
adult_dfGO[which.min(adult_dfGO$p.value.adjusted), ]

# Save
#write.csv(dfGO, file.path(outdir, "adult_DMS_GOterms_SplitHyperHypo.csv"), row.names = F)


###      Plot Overrepresented GO Terms     ###
### Unfiltered GO plot ###

Width <- 12
Height <- 12

### Split by hyper and hypo ###
adult_GOplot <- adult_dfGO %>%
  ggplot(aes(x = Type, y = factor(GO.name))) +
  geom_point(aes(color = p.value.adjusted, size = genePercent)) +
  scale_color_viridis_c(
    name = "adj. p-value",
    option = "inferno",    
    direction = 1       
  )+
  scale_size_continuous(name = "% of genes") +
  theme_bw() + ylab("") + xlab("") +
  theme(legend.box.background = element_rect(fill = "#ebebeb", color = "#ebebeb"),
        legend.background = element_rect(fill = "#ebebeb", color = "#ebebeb"),
        legend.key = element_rect(fill = "#ebebeb", color = "#ebebeb"), 
        legend.position = "left") +  # grey box for legend
  facet_grid(fct_inorder(GO.category) ~ ., scales = "free", space = "free") +
  theme(
    strip.text.y = element_text(size = 12, angle = 0),
    strip.text = element_text(lineheight = 0.9),
    axis.text.x = element_text(size = 14, face = "bold"),  #
    axis.text.y = element_text(size = 12),                 
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14)
  ) +
  scale_y_discrete(limits = rev) +
  ggtitle('Maternal DMS GO Enrichment by Differential Methylation Direction')

print(adult_GOplot)

#Save plot 
#ggsave(filename = file.path("/data/SBCS-EizaguirreLab/James_B/cleanPHD/InfectionMaternalEffects/analysis/plots/ADULT_GO_Enrichment_ALL_DMS_PQLSeq_SplitHyperHypo_p0.05.png"), 
#       plot = adult_GOplot,
#       height = 3000,
#       width = 4000,
#       units = 'px')


### All DMS together ###
GOplot <- adult_dfGO %>%
  ggplot(aes(x = Type, y = factor(GO.name))) +
  geom_point(aes(color = p.value.adjusted, size = genePercent)) +
  scale_color_gradient(name = "adjusted\np-value", low = "#fa9e3b", high = "#0d0887") +
  scale_size_continuous(name = "% of genes") +
  theme_bw() + ylab("") + xlab("") +
  theme(strip.text.y = element_text(size = 12, angle = 0),  # bigger labels
        strip.text = element_text(lineheight = 0.9),         # better spacing
        legend.box.background = element_rect(fill = "#ebebeb", color = "#ebebeb"),
        legend.background = element_rect(fill = "#ebebeb", color = "#ebebeb"),
        legend.key = element_rect(fill = "#ebebeb", color = "#ebebeb"), 
        legend.position = "left") +  # grey box for legend
  facet_grid(fct_inorder(GO.category) ~ ., scales = "free", space = "free") +
  scale_y_discrete(limits = rev)  # reverse axis to have alphabetical order

print(GOplot)


####    Hatchling GO Enrichment Analysis      ####
## Load GFF3 annotation ##
myannotGff3 <- rtracklayer::readGFF(paste0('/data/SBCS-EizaguirreLab/Turtle_Genome/10_Annotation/06_Functional_Annotation/gff3s/CarCar_QM_v1.21.12_Sc_Chr0_LO.gff3'))

## Load full uniteCov object (used for background gene universe) ##
uniteCov <- readRDS(paste0(workdir, '/dataObjects/Whole_Genome/hatchUnite_100minSmallestGroup_minCov5_filtered_normal.RDS'))

##  Load DMS object  ##
DMSobject <- readRDS(paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_DMS.RDS'))


###        Data Preparation        ###
##  Create GO-annotated gene universe ##  
gene_universe <- data.frame(
  subsetByOverlaps(GRanges(myannotGff3), GRanges(uniteCov))) %>%
  filter(lengths(Ontology_term) != 0) %>%
  filter(type %in% "gene") %>%
  dplyr::select(ID, Ontology_term) %>%
  mutate(go_linkage_type = "IEA") %>%
  relocate(Ontology_term, go_linkage_type, ID) %>%
  tidyr::unnest(Ontology_term) %>%
  data.frame()


length(unique(gene_universe$ID))  # Total GO-annotated genes in universe

##  Create gene set collection  ##
goFrame <- AnnotationDbi::GOFrame(gene_universe, organism="Caretta caretta")
goAllFrame <- GOAllFrame(goFrame)
gsc_universe <- GeneSetCollection(goAllFrame, setType = GOCollection())


# Split into hyper and hypo DMS
hyperDMS <- DMSobject[DMSobject$meth.diff > 0, ]
hypoDMS <- DMSobject[DMSobject$meth.diff < 0, ]

## Extract positions of DMS to GRanges object ##

# Create vector of DMS with just contig name and position in contig
myPos_DMS = paste(DMSobject$chr, DMSobject$end)
myPos_hyper = paste(hyperDMS$chr, hyperDMS$end)
myPos_hypo = paste(hypoDMS$chr, hypoDMS$end)

# Change the Pos vector into a dataframe): called df
df_DMS <- data.frame(chr=sapply(strsplit(myPos_DMS, " "), `[`, 1),
                     start=sapply(strsplit(myPos_DMS, " "), `[`, 2),
                     end=sapply(strsplit(myPos_DMS, " "), `[`, 2))

df_hyper <- data.frame(chr=sapply(strsplit(myPos_hyper, " "), `[`, 1),
                       start=sapply(strsplit(myPos_hyper, " "), `[`, 2),
                       end=sapply(strsplit(myPos_hyper, " "), `[`, 2))

df_hypo <- data.frame(chr=sapply(strsplit(myPos_hypo, " "), `[`, 1),
                      start=sapply(strsplit(myPos_hypo, " "), `[`, 2),
                      end=sapply(strsplit(myPos_hypo, " "), `[`, 2))

##  Create GRanges object from DMS df  ##
GRanges_DMSobject_DMS <- makeGRangesFromDataFrame(df_DMS)
GRanges_DMSobject_hyper <- makeGRangesFromDataFrame(df_hyper)
GRanges_DMSobject_hypo <- makeGRangesFromDataFrame(df_hypo)

##  Combined subuniverse ##
subuniverse_DMS <- data.frame(
  subsetByOverlaps(GRanges(myannotGff3), GRanges(GRanges_DMSobject_DMS))) %>% # Subset CpGs in DMS only
  filter(lengths(Ontology_term)!=0) %>% # rm non existing GO terms
  filter(type %in% "gene")  %>% # keep all the genes with GO terms
  dplyr::select(c("ID", "Ontology_term")) %>%
  mutate(go_linkage_type = "IEA") %>% #NB: IEA but not necessarily true, but needed for further algo
  relocate("Ontology_term","go_linkage_type","ID") %>%
  tidyr::unnest(Ontology_term) %>% # 1 GO per line (was a list before in this column)
  data.frame()

## Hyper only ##
subuniverse_hyper <- data.frame(
  subsetByOverlaps(GRanges(myannotGff3), GRanges(GRanges_DMSobject_hyper))) %>% # Subset CpGs in DMS only
  filter(lengths(Ontology_term)!=0) %>% # rm non existing GO terms
  filter(type %in% "gene")  %>% # keep all the genes with GO terms
  dplyr::select(c("ID", "Ontology_term")) %>%
  mutate(go_linkage_type = "IEA") %>% #NB: IEA but not necessarily true, but needed for further algo
  relocate("Ontology_term","go_linkage_type","ID") %>%
  tidyr::unnest(Ontology_term) %>% # 1 GO per line (was a list before in this column)
  data.frame()

subuniverse_hyper$ID %>% unique %>% length # 40 genes with GO annotations in hyper DMS

## Hypo only ##
subuniverse_hypo <- data.frame(
  subsetByOverlaps(GRanges(myannotGff3), GRanges(GRanges_DMSobject_hypo))) %>% # Subset CpGs in DMS only
  filter(lengths(Ontology_term)!=0) %>% # rm non existing GO terms
  filter(type %in% "gene")  %>% # keep all the genes with GO terms
  dplyr::select(c("ID", "Ontology_term")) %>%
  mutate(go_linkage_type = "IEA") %>% #NB: IEA but not necessarily true, but needed for further algo
  relocate("Ontology_term","go_linkage_type","ID") %>%
  tidyr::unnest(Ontology_term) %>% # 1 GO per line (was a list before in this column)
  data.frame()

subuniverse_hypo$ID %>% unique %>% length # 54 genes with GO annotations in hypo DMS

##  Setup functions to run hypergeometric GO tests  ##
runTestHypGeom <- function(subuniverse, onto){
  ## Constructing a GOHyperGParams objects or KEGGHyperGParams objects from a GeneSetCollection
  ## Then run hypergeometric test:
  GO_NO_fdr <- hyperGTest(GSEAGOHyperGParams(name="GO_set",
                                             geneSetCollection = gsc_universe,
                                             geneIds = as.vector(unique(subuniverse$ID)), # gene ids for the selected gene set
                                             universeGeneIds = unique(gene_universe$ID),
                                             ontology = onto, # ("BP", "CC", or "MF")
                                             pvalueCutoff = 0.05,
                                             conditional = TRUE, # see note above
                                             testDirection = "over")) # over represented GO terms
  ## Use GOEnrich as a wrapper around GOStat for extra FDR comparison
  ## Does not solve all issues, but better than nothing. See: https://support.bioconductor.org/p/5571/
  GO_fdr <- joinGOEnrichResults(goEnrichTest(gsc=gsc_universe,
                                             gene.ids = as.vector(unique(subuniverse$ID)),# genes in selected gene set
                                             univ.gene.ids = unique(gene_universe$ID),
                                             ontologies = onto, # A string for GO to use ("BP", "CC", or "MF")
                                             pvalue.cutoff = 0.05,
                                             cond = TRUE, # see note above
                                             test.dir = "over"),# over represented GO terms
                                p.adjust.method = "fdr")        
  return(list(GO_NO_fdr=GO_NO_fdr, GO_fdr=GO_fdr))
}  
makeGO <- function(subuniverse){
  GO_MF <- runTestHypGeom(subuniverse = subuniverse, onto = "MF")
  GO_CC <- runTestHypGeom(subuniverse = subuniverse, onto = "CC")
  GO_BP <- runTestHypGeom(subuniverse = subuniverse, onto = "BP")
  ## Get percentage of genes over reppresented in universe
  dfMFperc = GO_MF$GO_NO_fdr %>% summary() %>% mutate(genePercent = Count/Size*100) %>% 
    dplyr::select(c("Term", "genePercent")) %>% dplyr::rename(GO.name=Term)
  dfCCperc = GO_CC$GO_NO_fdr %>% summary() %>% mutate(genePercent = Count/Size*100) %>% 
    dplyr::select(c("Term", "genePercent")) %>% dplyr::rename(GO.name=Term)
  dfBPperc = GO_BP$GO_NO_fdr %>% summary() %>% mutate(genePercent = Count/Size*100) %>% 
    dplyr::select(c("Term", "genePercent")) %>% dplyr::rename(GO.name=Term)
  ## Add this information to FDR corrected table
  GO_MF_all = merge(GO_MF$GO_fdr, dfMFperc)
  GO_CC_all = merge(GO_CC$GO_fdr, dfCCperc)
  GO_BP_all = merge(GO_BP$GO_fdr, dfBPperc)
  ## Merge the df MP and BP
  hatch_dfGO = rbind(GO_MF_all, GO_CC_all, GO_BP_all)
  hatch_dfGO = hatch_dfGO %>% mutate(Term = factor(x = GO.term, levels = GO.term))
  ## Relabel GO group names
  hatch_dfGO$GO.category[hatch_dfGO$GO.category %in% "CC"]="Cellular components"
  hatch_dfGO$GO.category[hatch_dfGO$GO.category %in% "BP"]="Biological processes"
  hatch_dfGO$GO.category[hatch_dfGO$GO.category %in% "MF"]="Molecular functions"
  return(hatch_dfGO)
}

##  Run makeGO function on subuniverses ##
hatch_dfGO_DMS = makeGO(subuniverse_DMS) 
hatch_dfGO_DMS$Type = "DMS"



###     Split by Hyper and Hypo     ###

# # Run makeGO function on subuniverses
hatch_dfGO_DMS_hyper = makeGO(subuniverse_hyper)
hatch_dfGO_DMS_hyper$Type = "Hyper"

hatch_dfGO_DMS_hypo = makeGO(subuniverse_hypo)
hatch_dfGO_DMS_hypo$Type = "Hypo"

hatch_dfGO = merge(hatch_dfGO_DMS_hyper, hatch_dfGO_DMS_hypo, all = TRUE)

hatch_dfGO_0.01 = merge(hatch_dfGO_DMS_hyper, hatch_dfGO_DMS_hypo, all = TRUE) %>%
  filter(p.value.adjusted < 0.01)

hatch_dfGO_10perc <- merge(hatch_dfGO_DMS_hyper, hatch_dfGO_DMS_hypo, all = TRUE) %>%
  filter(genePercent > 10)

hatch_dfGO$GO.name
table(hatch_dfGO$Type)
table(hatch_dfGO$GO.category)
table(hatch_dfGO_DMS_hyper$GO.category)
table(hatch_dfGO_DMS_hypo$GO.category)

hatch_dfGO[hatch_dfGO$GO.category == 'Biological processes',]
hatch_dfGO[hatch_dfGO$GO.category == 'Molecular functions',]

## Find GO term with lowest p value ##
hatch_dfGO[which.min(hatch_dfGO$p.value.adjusted), ]

# Save
#write.csv(dfGO, file.path(outdir, "hatch_DMS_GOterms_SplitHyperHypo.csv"), row.names = F)


###      Plot Overrepresented GO Terms     ###
### Unfiltered GO plot ###

Width <- 12
Height <- 12

### Split by hyper and hypo ###
hatch_GOplot <- hatch_dfGO %>%
  ggplot(aes(x = Type, y = factor(GO.name))) +
  geom_point(aes(color = p.value.adjusted, size = genePercent)) +
  scale_color_viridis_c(
    name = "adj. p-value",
    option = "inferno",    
    direction = 1       
  )+
  scale_size_continuous(name = "% of genes") +
  theme_bw() + ylab("") + xlab("") +
  theme(legend.box.background = element_rect(fill = "#ebebeb", color = "#ebebeb"),
        legend.background = element_rect(fill = "#ebebeb", color = "#ebebeb"),
        legend.key = element_rect(fill = "#ebebeb", color = "#ebebeb"), 
        legend.position = "left") +  # grey box for legend
  facet_grid(fct_inorder(GO.category) ~ ., scales = "free", space = "free") +
  theme(
    strip.text.y = element_text(size = 12, angle = 0),
    strip.text = element_text(lineheight = 0.9),
    axis.text.x = element_text(size = 14, face = "bold"),  #
    axis.text.y = element_text(size = 12),                 
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14)
  ) +
  scale_y_discrete(limits = rev) +
  ggtitle('Maternal DMS GO Enrichment by Differential Methylation Direction')

print(hatch_GOplot)

#Save plot 
#ggsave(filename = file.path("/data/SBCS-EizaguirreLab/James_B/cleanPHD/InfectionMaternalEffects/analysis/plots/hatch_GO_Enrichment_ALL_DMS_PQLSeq_SplitHyperHypo_p0.05.png"), 
#       plot = hatch_GOplot,
#       height = 3000,
#       width = 4000,
#       units = 'px')

## Manually shorten oxidoreductase GO term ##
hatch_dfGO$GO.name <- sub('oxidoreductase activity, acting on paired donors, with oxidation of a pair of donors resulting in the reduction of molecular oxygen to two molecules of water', 'oxidoreductase activity', hatch_dfGO$GO.name)

### All DMS together ###
GOplot <- hatch_dfGO %>%
  ggplot(aes(x = Type, y = factor(GO.name))) +
  geom_point(aes(color = p.value.adjusted, size = genePercent)) +
  scale_color_gradient(name = "adjusted\np-value", low = "#fa9e3b", high = "#0d0887") +
  scale_size_continuous(name = "% of genes") +
  theme_bw() + ylab("") + xlab("") +
  theme(strip.text.y = element_text(size = 12, angle = 0),  # bigger labels
        strip.text = element_text(lineheight = 0.9),         # better spacing
        legend.box.background = element_rect(fill = "#ebebeb", color = "#ebebeb"),
        legend.background = element_rect(fill = "#ebebeb", color = "#ebebeb"),
        legend.key = element_rect(fill = "#ebebeb", color = "#ebebeb"), 
        legend.position = "left") +  # grey box for legend
  facet_grid(fct_inorder(GO.category) ~ ., scales = "free", space = "free") +
  scale_y_discrete(limits = rev)  # reverse axis to have alphabetical order

print(GOplot)

## Save significant GO objects ##
saveRDS(adult_dfGO, paste0(workdir, '/dataObjects/adult_100_diffMeth_q0.01_10perc_enrichedGOterms.RDS'))
saveRDS(hatch_dfGO, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_enrichedGOterms.RDS'))

write.csv(adult_dfGO, paste0(workdir, '/dataObjects/adult_100_diffMeth_q0.01_10perc_enrichedGOterms.csv'))
write.csv(hatch_dfGO, paste0(workdir, '/dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_enrichedGOterms.csv'))
