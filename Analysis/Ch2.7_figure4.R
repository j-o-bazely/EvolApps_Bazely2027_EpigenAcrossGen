## Hatchling and adult comparison ##

####  Environment Preparation                     ####
## Set directory paths ##
workdir <- '~/JamesBazely_phdCode/Ch2/workDir/'                               
datadir <- '/gpfs/scratch/bty500/exampleDataFolder'      

library(impute)
library(mgcv)

## Load metadata ##
meta <- read.csv(file.path(workdir, 'dataObjects/metadata/combinedMetadata.csv'))
meta_adults <- meta[!duplicated(meta$Mother), ]
rownames(meta_adults) <- NULL

####  Global Data Preparation                     ####
## Load adult and hatchling percent methylation data ##
adultMethylBase <- readRDS(paste0(workdir, 'dataObjects/adultUnite_100_minCov5_filtered_normal.RDS'))
hatchMethylBase <- readRDS(paste0(workdir, 'dataObjects/Whole_Genome/hatchUnite_100minSmallestGroup_minCov5_filtered_normal.RDS'))

## Generate percent methylation data ##
adultPercMeth <- percMethylation(adultMethylBase, rowids = TRUE)
rm(adultMethylBase)
gc()

hatchPercMeth <- percMethylation(hatchMethylBase, rowids = TRUE)
rm(hatchMethylBase)
gc()

## Find sites common to both datasets which can be used for comparison ##
hatchCpG <- rownames(hatchPercMeth)
adultCpG <- rownames(adultPercMeth)

sharedCpG <- intersect(hatchCpG, adultCpG)

## Subset for shared sites ##
hatchPercMeth_shared <- hatchPercMeth[sharedCpG, ]
str(hatchPercMeth_shared)
adultPercMeth_shared <- adultPercMeth[sharedCpG, ]

## Get mean across shared sites ##
hatchPercMeth_shared_meanPerSite <- data.frame('hatchling_mean' = rowMeans(hatchPercMeth_shared, na.rm = TRUE) ) %>% 
  rownames_to_column('CpG_ID')

adultPercMeth_shared_meanPerSite <- data.frame('adult_mean' = rowMeans(adultPercMeth_shared, na.rm = TRUE) )  %>% 
  rownames_to_column('CpG_ID') 

## Combine objects ##
combined_shared_meanPerSite <- left_join(
  hatchPercMeth_shared_meanPerSite, 
  adultPercMeth_shared_meanPerSite, 
  by = 'CpG_ID'
)

## find mean per-treatment ##
hatch_infectedHatch <- meta[meta$Cloacal_Parasites == 'yes',]$Sample
hatch_uninfectedHatch <- meta[meta$Cloacal_Parasites == 'no',]$Sample

hatch_infectedMeans <- rowMeans(hatchPercMeth_shared[,hatch_infectedHatch], na.rm = TRUE)
hatch_uninfectedMeans <- rowMeans(hatchPercMeth_shared[,hatch_uninfectedHatch], na.rm = TRUE)

## Merge into single dataframe ##
hatch_infectionWise_site_means <- data.frame(
  CpG_ID = rownames(hatchPercMeth_shared),
  hatch_infected_mean = hatch_infectedMeans,
  hatch_uninfected_mean = hatch_uninfectedMeans
)

## Repeat for adults ##
adult_infected <- meta_adults[meta_adults$Cloacal_Parasites == 'yes',]$Mother
adult_uninfected <- meta_adults[meta_adults$Cloacal_Parasites == 'no',]$Mother

## lkjasdf ##
adult_infectedMeans <- rowMeans(adultPercMeth_shared[,adult_infected], na.rm = TRUE)
adult_uninfectedMeans <- rowMeans(adultPercMeth_shared[,adult_uninfected], na.rm = TRUE)

## Merge into single dataframe ##
adult_infectionWise_site_means <- data.frame(
  CpG_ID = rownames(adultPercMeth_shared),
  adult_infected_mean = adult_infectedMeans,
  adult_uninfected_mean = adult_uninfectedMeans
)


####  Global Data Analysis: stats                 ####
## Question: Does hatchling methylation correlate with adult methylation globally? ##
combined_shared_meanPerSite_model <- lm(hatchling_mean ~ adult_mean, data = combined_shared_meanPerSite)
summary(combined_shared_meanPerSite_model)


####  Global Data Analysis: by infection : stats  ####
## Identify infected and uninfected samples ##
infectedMeta <- meta[meta$Cloacal_Parasites == 'yes',]
uninfectedMeta <- meta[meta$Cloacal_Parasites == 'no',]

## Subset for each group ##
infect_hatchPercMeth_shared <- data.frame(hatchPercMeth_shared, check.names = FALSE)%>% dplyr::select(dplyr::all_of(infectedMeta$Sample))
uninfect_hatchPercMeth_shared <- data.frame(hatchPercMeth_shared, check.names = FALSE)%>% dplyr::select(dplyr::all_of(uninfectedMeta$Sample))

infect_adultPercMeth_shared <- data.frame(adultPercMeth_shared, check.names = FALSE)%>% dplyr::select(dplyr::all_of(infectedMeta$Mother))
uninfect_adultPercMeth_shared <- data.frame(adultPercMeth_shared, check.names = FALSE)%>% dplyr::select(dplyr::all_of(uninfectedMeta$Mother))

## find means ##
infect_hatchPercMeth_shared_meanPerSite <- data.frame('hatchling_mean' = rowMeans(infect_hatchPercMeth_shared, na.rm = TRUE) ) %>% 
  rownames_to_column('CpG_ID')

uninfect_hatchPercMeth_shared_meanPerSite <- data.frame('hatchling_mean' = rowMeans(uninfect_hatchPercMeth_shared, na.rm = TRUE) ) %>% 
  rownames_to_column('CpG_ID')
  
infect_adultPercMeth_shared_meanPerSite <- data.frame('adult_mean' = rowMeans(infect_adultPercMeth_shared, na.rm = TRUE) ) %>% 
  rownames_to_column('CpG_ID')

uninfect_adultPercMeth_shared_meanPerSite <- data.frame('adult_mean' = rowMeans(uninfect_adultPercMeth_shared, na.rm = TRUE) ) %>% 
  rownames_to_column('CpG_ID')

## Merge into dataframes for plotting ## 
infected_combined_shared_meanPerSite <- left_join(infect_hatchPercMeth_shared_meanPerSite, infect_adultPercMeth_shared_meanPerSite, by = 'CpG_ID') %>%
  dplyr::mutate(
    infectionStatus = "infected")

uninfected_combined_shared_meanPerSite <- left_join(uninfect_hatchPercMeth_shared_meanPerSite, uninfect_adultPercMeth_shared_meanPerSite, by = 'CpG_ID') %>%
  dplyr::mutate(
    infectionStatus = "uninfected")

## Merge into single DF ##
combined_long <- bind_rows(
  uninfected_combined_shared_meanPerSite,
  infected_combined_shared_meanPerSite)

## Subset for plotting data points ##
set.seed(42)
subsetCpG <- sample(rownames(infected_combined_shared_meanPerSite), size = length(rownames(infected_combined_shared_meanPerSite))*0.01, replace = FALSE)

## Subset for plotting CpG #3
infected_plottingData <- infected_combined_shared_meanPerSite[subsetCpG,]
uninfected_plottingData <- uninfected_combined_shared_meanPerSite[subsetCpG,]

## Add tag for infection status ##
infected_plottingData$group <- "infected"
uninfected_plottingData$group <- "uninfected"

## Merge dataframes ##
byInfection_combinedPlottingData <- dplyr::bind_rows(
  infected_plottingData,
  uninfected_plottingData
  )


####        Plot        ####
comboPlot <- ggplot() +
  
  # Infected points
  geom_point(
    data = infected_plottingData,
    aes(
      x = adult_mean,
      y = hatchling_mean,
      color = "Infected"
    ),
    size = 0.1,
    alpha = 0.5
  ) +
  
  # Uninfected points
  geom_point(
    data = uninfected_plottingData,
    aes(
      x = adult_mean,
      y = hatchling_mean,
      color = "Uninfected"
    ),
    size = 0.1,
    alpha = 0.25
  ) +
  
  # Infected GAM outline
  geom_smooth(
    data = infected_combined_shared_meanPerSite,
    aes(
      x = adult_mean,
      y = hatchling_mean
    ),
    method = "gam",
    formula = y ~ s(x, k = 5),
    se = FALSE,
    color = "black",
    linewidth = 2.2
  ) +
  
  # Infected GAM coloured line
  geom_smooth(
    data = infected_combined_shared_meanPerSite,
    aes(
      x = adult_mean,
      y = hatchling_mean,
      color = "Infected"
    ),
    method = "gam",
    formula = y ~ s(x, k = 5),
    se = FALSE,
    linewidth = 1.4
  ) +
  
  # Uninfected GAM outline
  geom_smooth(
    data = uninfected_combined_shared_meanPerSite,
    aes(
      x = adult_mean,
      y = hatchling_mean
    ),
    method = "gam",
    formula = y ~ s(x, k = 5),
    se = FALSE,
    color = "black",
    linewidth = 2.2
  ) +
  
  # Uninfected GAM coloured line
  geom_smooth(
    data = uninfected_combined_shared_meanPerSite,
    aes(
      x = adult_mean,
      y = hatchling_mean,
      color = "Uninfected"
    ),
    method = "gam",
    formula = y ~ s(x, k = 5),
    se = FALSE,
    linewidth = 1.4
  ) +
  
  # Manual colours
  scale_color_manual(
    name = "Maternal infection status",
    values = c(
      "Infected" = "#FF5F7C",
      "Uninfected" = "#FAB0B4"
    )
  ) +
  
  # Axes
  xlim(0, 100) +
  ylim(0, 100) +
  
  # Labels
  xlab("Mean Maternal Methylation") +
  ylab("Mean Hatchling Methylation") +
  
  # Theme
  theme_pubr() +
  
  theme(
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 11)
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        size = 4,
        alpha = 1
      )
    )
  )


comboPlot




####        Stats       ####
## Use GAMM to model non-linear relationship between generations & the effect of infection ##

combined_long$infectionStatus <- factor(
  combined_long$infectionStatus
)

## NOTE: takes a long time to run! Load from file if possible  ##
gamModel <- bam(
  hatchling_mean ~
    infectionStatus +
    s(adult_mean, by = infectionStatus)
  data = combined_long,
  method = "fREML"
)
summary(gamModel)

## Extract residual degrees of freedom ##
df.residual(gamModel)

## compare to model with shared smooths ##
null_gamModel <- bam(
  hatchling_mean ~ infectionStatus + s(adult_mean),
  data = combined_long,
  method = "fREML",
  discrete = TRUE
)

summary(null_gamModel)
anova(gamModel, null_gamModel, test = 'Chisq')


## Save model ##
saveRDS(gamModel, paste0(workdir, '/dataObjects/Combined_gamModelObject.RDS'))


####  DMS Data Preparation                        ####
## Load adult DMS Granges ##
adult_DMS <- readRDS(paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.01_10perc_DMS.RDS'))
adult_DMSpos <- paste0(adult_DMS$chr, '.', adult_DMS$start, '.', adult_DMS$end)
adult_DMS_granges <- readRDS(paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.01_10perc_granges.RDS'))

## Subset hatchlings object for these positions ## ! Using imputed dataframe to avoid issues ##
hatch_percMethGlobal_impute <- readRDS(paste0(workdir, 'dataObjects/Whole_Genome/hatch_wholeGenome_imputed_percMeth.RDS'))

## Find adult sites which are in hatchling dataset ##
common_sites <- intersect(adult_DMSpos,
                          rownames(hatch_percMethGlobal_impute))

hatch_at_adultDMS_impute <- hatch_percMethGlobal_impute[common_sites,]

## Run PCA of hatchling methylation at adult DMS ##
hatch_at_adultDMS_impute_forPCA <- hatch_at_adultDMS_impute %>%
  t(.) %>%
  as.data.frame(.)

hatch_atAdultDMS_impute_pca <- prcomp(hatch_at_adultDMS_impute_forPCA, center = TRUE, scale. = TRUE)

summary(hatch_atAdultDMS_impute_pca)

hatch_atAdultDMS_impute_pcaCoords <- hatch_atAdultDMS_impute_pca$x

## Attempt clustering using these sites ##
hatch_atAdultDMS_impute_pcaCoords_plotting <- hatch_atAdultDMS_impute_pcaCoords %>%
  as.data.frame() %>%
  rownames_to_column(var = 'Sample') %>%
  left_join(., meta, by = 'Sample') %>%
  dplyr::rename('Parasite Status' = 'Cloacal_Parasites')

hatch_atAdultDMS_impute_pcaCoords_plotting$`Parasite Status` <- gsub('yes', 'Hatchlings of Infected Mothers', hatch_atAdultDMS_impute_pcaCoords_plotting$`Parasite Status`)
hatch_atAdultDMS_impute_pcaCoords_plotting$`Parasite Status` <- gsub('no', 'Hatchlings of Uninfected Mothers', hatch_atAdultDMS_impute_pcaCoords_plotting$`Parasite Status`)

## Find percentage variance explained ##
hatch_atAdultDMS_Importance <- summary(hatch_atAdultDMS_impute_pca)
hatch_atAdultDMS_Importance$importance [1:2, 1:2]

## Plot PCs ##
hatch_atAdultDMS_PCA <- ggplot(data = hatch_atAdultDMS_impute_pcaCoords_plotting, aes(x = PC1,
                                                       y = PC2,
                                                       colour = `Parasite Status`
                                                       ))+
  geom_point(size = 3, alpha = 0.8)+
  scale_colour_manual(
    values = c("Hatchlings of Uninfected Mothers" = "#B1D0E0", "Hatchlings of Infected Mothers" = "#2AB"))+
  stat_ellipse()+
  xlab(paste0('PC1 (', round(hatch_atAdultDMS_Importance$importance[2]*100, 1), '%)'))+
  ylab(paste0('PC2 (', round(hatch_atAdultDMS_Importance$importance[5]*100, 1), '%)'))+
  theme_pubr()+
  theme(
    plot.title = element_text(size = 20, face = 'bold'),
    plot.caption = element_text(hjust = 0.5, size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = 'bold')
  )+
  labs(title = 'B')

hatch_atAdultDMS_PCA

pca_coords_hatchatAdult$`Parasite Status` <- gsub('yes', 'Hatchlings of Infected Mothers', pca_coords_hatchDMS$`Parasite Status`)
pca_coords_hatchDMS$`Parasite Status` <- gsub('no', 'Hatchlings of Uninfected Mothers', pca_coords_hatchDMS$`Parasite Status`)


## PERMANOVA of hatchling clustering by adult DMS locations ##
## Generate distance matrix ##
dist_matrix_hatch_atAdultDMS_impute <- dist(hatch_at_adultDMS_impute_forPCA) 

## Ensure metadata matches ##
meta_matched <- meta[
  match(
    rownames(hatch_at_adultDMS_impute_forPCA),
    meta$Sample
  ),
]

## Pull clustering factor from sorted metadata ##
cluster_factor <- meta_matched$Cloacal_Parasites

## Run permanova to test significance of relationship between infection & clustering ##
set.seed(42)
permanova_result <- adonis2(dist_matrix_hatch_atAdultDMS_impute ~ cluster_factor, data = meta_matched)
permanova_result

## Inspect dispersion ##
dispersion <- betadisper(
  dist_matrix_hatch_atAdultDMS_impute,
  cluster_factor
)
anova(dispersion)


## convert hatchling data to long format and add mother column for merging ##
hatch_long <- data.frame(hatch_at_adultDMS_impute) %>%
  rownames_to_column(var = 'CpG_ID') %>%
  pivot_longer(
    cols = -CpG_ID,
    names_to = "Sample",
    values_to = "hatchling"
  )

hatch_long$Sample <- gsub('X', '', hatch_long$Sample)
hatch_long$Sample <- gsub('\\.', '-', hatch_long$Sample)

hatch_long <- hatch_long %>%
  left_join(., meta %>% dplyr::select(c(Sample, Mother, Cloacal_Parasites)), by = 'Sample')


## Load adult DMS methylation ##
adultDMS_inHatch_percMeth <- readRDS(paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.01_10perc_percMeth.RDS')) %>%
  as.data.frame(.) %>%
  rownames_to_column(var = 'CpG_ID') %>%
  filter(CpG_ID %in% common_sites) 

## convert to long format ##
adult_long <- adultDMS_inHatch_percMeth %>%
  pivot_longer(
    cols = -CpG_ID,
    names_to = "Mother",
    values_to = "adult"
  )

## Merge with hatchling data ##
shared_long <- left_join(hatch_long, adult_long, by = c('CpG_ID', 'Mother'))

## Plot linear regression of hatchling against adult methylation ##
ggplot(shared_long, aes(adult, hatchling, colour = Cloacal_Parasites))+
  geom_point()+
  geom_smooth(method = 'lm', se = TRUE)


## perform modelling ##
shared_model_lmer <- lmer(hatchling ~ adult * Cloacal_Parasites + (1|CpG_ID) + (1|Mother), data = shared_long)
summary(shared_model_lmer)

####  permanova NEW:[6.12.26]   ####

## Prepare hatchling methylation matrix ##
hatch_at_adultDMS_impute_t <- hatch_at_adultDMS_impute %>%
  as.matrix() %>%
  t() %>%
  as.data.frame()

## Match metadata to methylation matrix ##
sample_order <- rownames(hatch_at_adultDMS_impute_t)

meta_hatch <- meta %>%
  dplyr::slice(match(sample_order, Sample))

stopifnot(
  !anyNA(meta_hatch$Sample),
  identical(
    rownames(hatch_at_adultDMS_impute_t),
    meta_hatch$Sample
  )
)

## Set infection status ##
meta_hatch$Cloacal_Parasites <- factor(
  meta_hatch$Cloacal_Parasites
)

## Generate distance matrix ##
dist_matrix_hatch_at_adultDMS_impute <- dist(
  hatch_at_adultDMS_impute_t,
  method = 'euclidean'
)

## Run PERMANOVA ##
set.seed(42)

permanova_result_hatch_at_adultDMS <- adonis2(
  dist_matrix_hatch_at_adultDMS_impute ~ Cloacal_Parasites,
  data = meta_hatch,
  permutations = 999
)

permanova_result_hatch_at_adultDMS

####  Extra for downstream analysis               ####
## Generate dataframe of hatchlings at adult 
## Load un-imputed dataframe ##
hatchMethylBase <- readRDS(paste0(workdir, 'dataObjects/Whole_Genome/hatchUnite_100minSmallestGroup_minCov5_filtered_normal.RDS'))

## Load adult DMS granges ##
adult_DMS_granges <- readRDS(paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.01_10perc_granges.RDS'))

## Subset hatchling object by adult GRanges ##
hatch_at_adultDMS_methylBase <- selectByOverlap(hatchMethylBase, adult_DMS_granges)

## Generate percent methylation object ##
hatch_at_adultDMS_percMeth <- percMethylation(hatch_at_adultDMS_methylBase, rowids = TRUE)

## Save overlapping object ##
saveRDS(hatch_at_adultDMS_percMeth, paste0(workdir, 'dataObjects/hatch_at_adult_100_diffMeth_q0.01_10perc_percMeth.RDS'))


####  Maternal Methylation Predicting Hatchling weight ####
## Load maternal DMS ##
adultDMS_percMeth <- readRDS(paste0(workdir, 'dataObjects/adult_100_diffMeth_q0.01_10perc_percMeth.RDS'))
head(adultDMS_percMeth)

## Add hatchling fitness metadata ##
hatch_fitnessData <- read.csv(file = file.path('/data/SBCS-EizaguirreLab/James_B/cleanPHD/transGenPara/TG.para_dataStorage/TG.para.metadata/Hatchling_Fitness_NERC_Exp_2021_WithPatrolDates_WithIDs.csv'))  %>%
  filter(Hatchling_ID %in% meta$Sample) %>%
  dplyr::select(Hatchling_ID, Weight_g, Nest_ID) %>%
  dplyr::rename('Sample' = 'Hatchling_ID')

## Run PCA to get PCs ##
adult_DMSpca <- prcomp(t(adultDMS_percMeth))
adult_DMSpca_coords <- as.data.frame(adult_DMSpca$x) %>%
  rownames_to_column(var = 'Mother') %>%
  dplyr::select(c(Mother, PC1, PC2))

## plot to check ##
ggplot(adult_DMSpca_coords, aes(x = PC1, y = PC2))+
  geom_point()


## Attach hatchling fitness to adult PC results ##
adultPC_hatchFit <- left_join(
  meta, hatch_fitnessData, by = 'Sample'
) %>%
  left_join(
    ., adult_DMSpca_coords, by = 'Mother'
  )

head(adultPC_hatchFit)

## model hatchling fitness against maternal DMS ##
library(lmerTest)
library(lme4)

fitnessModel <- lme4::lmer(Weight_g ~ PC1 * Cloacal_Parasites + (1 | Nest_ID), data = adultPC_hatchFit)
summary(fitnessModel)

anova(fitnessModel)

####  Hatchling Methylation Predicting Hatchling weight ####
## Load impute whole-genome hatchling DMS ##
hatch_impute_percMeth <- readRDS(paste0(workdir, 'dataObjects/Whole_Genome/hatch_wholeGenome_imputed_percMeth.RDS'))

## Load hatchling DMS object ##
hatch_DMSinfo <- readRDS(paste0(workdir, 'dataObjects/hatch_100minSmallestGroup_diffMeth_q0.01_10perc_DMS.RDS'))

hatch_DMSinfo$CpG_ID <- paste0(hatch_DMSinfo$chr, '.', hatch_DMSinfo$start, '.' , hatch_DMSinfo$end)

## Subset by rownames ##
hatchDMS_percMeth <- hatch_impute_percMeth[rownames(hatch_impute_percMeth) %in% hatch_DMSinfo$CpG_ID,]

## Run PCA ##
hatchDMS_pca <- prcomp(t(hatchDMS_percMeth), center = TRUE, scale. = TRUE)
hatchDMSpca_coords <- as.data.frame(hatchDMS_pca$x) %>%
  dplyr::select(c(PC1, PC2)) %>%
  rownames_to_column(var = 'Sample')

## Add hatchling fitness metadata ##
hatch_fitnessData <- read.csv(file = file.path('/data/SBCS-EizaguirreLab/James_B/cleanPHD/transGenPara/TG.para_dataStorage/TG.para.metadata/Hatchling_Fitness_NERC_Exp_2021_WithPatrolDates_WithIDs.csv'))  %>%
  filter(Hatchling_ID %in% meta$Sample) %>%
  dplyr::select(Hatchling_ID, Weight_g, Nest_ID) %>%
  dplyr::rename('Sample' = 'Hatchling_ID')

## Attach hatchling fitness to hatch PC results ##
hatchPC_hatchFit <- left_join(
  meta, hatch_fitnessData, by = 'Sample'
) %>%
  left_join(
    ., hatchDMSpca_coords, by = 'Sample'
  )

head(hatchPC_hatchFit)

## plot to check ##
ggplot(hatchPC_hatchFit, aes(x = PC1, y = PC2, colour = Cloacal_Parasites))+
  geom_point()+
  stat_ellipse()

## Model hatchling PC against hatchling weight #
fitnessModel <- model <- lmer(Weight_g ~ PC1 + (1 | Nest_ID), data = hatchPC_hatchFit)
summary(fitnessModel)

anova(fitnessModel)
