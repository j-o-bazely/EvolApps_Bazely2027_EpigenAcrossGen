####  Ch2.3_figure1.R ####

## Date: 2.04.2026 ##

## Created by: J. Bazely ##

## Description:     ##
##  This code generates the data object required for generating fig. 1 of the manuscript 
##  comparing genome-wide methylation levels across generations, genomic features and infection statuses ##

##  Statistical tests are then run to assess these differences  ##

####  Environment Preparation ####
## Set directory paths ##
workdir <- '~/JamesBazely_phdCode/Ch2/workDir/'                               
datadir <- '/gpfs/scratch/bty500/exampleDataFolder'   

####  Data Preparation  ####
## Load annotated data objects ##
adultGlobalPercMethWithAnnot <- readRDS(paste0(workdir, 'analysisObjects/adultGlobalPercMethWithAnnot.RDS'))
hatchGlobalPercMethWithAnnot <- readRDS(paste0(workdir, 'analysisObjects/hatchGlobalPercMethWithAnnot.RDS'))

## Load metadata ##
meta <- read.csv(file.path(workdir, 'dataObjects/combinedMetadata.csv'))
meta_adults <- meta[!duplicated(meta$Mother), ]
rownames(meta_adults) <- NULL


####      1a: Adults              ####
## Find mean meth per-sample per-context ##
adultMeanPerContext <- adultGlobalPercMethWithAnnot %>%
  column_to_rownames(var = 'CpG_ID') %>%
  dplyr::select(-c(prom, exon, intron, seqnames, start, end)) %>%
  dplyr::group_by(geneContext) %>%
  dplyr::summarise(meanMeth = across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

adultMeanPerContext_df <- as.data.frame(adultMeanPerContext$meanMeth)

rownames(adultMeanPerContext_df) <- adultMeanPerContext$geneContext

## Format into correct structure + add infection status ##
adultMeanPerContext_df_t <- as.data.frame(t(adultMeanPerContext_df)) %>%
  rownames_to_column(var = 'ID') %>%
  left_join(., meta_adults, by = c('ID' = 'Mother')) %>%
  dplyr::select(ID, exon, intergenic, intron, promoter, Cloacal_Parasites, parasiteFactor) %>%
  mutate(
    Cloacal_Parasites = ifelse(Cloacal_Parasites == 'yes', 'Infected', 'Uninfected'),
    Mother = ID
  )

## Pivot longer for plotting ##
adult_perContextDF <- adultMeanPerContext_df_t %>%
  pivot_longer(
    cols = exon:promoter,   # columns to convert into key-value pairs
    names_to = "featureType",
    values_to = "value"
  ) %>%
  mutate(
  generation = 'Mothers'
  )


####      1a: Hatchlings          ####
## Find mean meth per-sample per-context ##
hatchMeanPerContext <- hatchGlobalPercMethWithAnnot %>%
  column_to_rownames(var = 'CpG_ID') %>%
  dplyr::select(-c(prom, exon, intron, seqnames, start, end)) %>%
  dplyr::group_by(geneContext) %>%
  dplyr::summarise(meanMeth = across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

hatchMeanPerContext_df <- as.data.frame(hatchMeanPerContext$meanMeth)
rownames(hatchMeanPerContext_df) <- hatchMeanPerContext$geneContext

## Format into correct structure + add infection status ##
hatchMeanPerContext_df_t <- as.data.frame(t(hatchMeanPerContext_df)) %>%
  rownames_to_column(var = 'ID') %>%
  left_join(., meta, by = c('ID' = 'Sample')) %>%
  dplyr::select(ID, Mother, exon, intergenic, intron, promoter, Cloacal_Parasites, parasiteFactor) %>%
  mutate(
    Cloacal_Parasites = ifelse(Cloacal_Parasites == 'yes', 'Infected', 'Uninfected')
  )

## Pivot longer for plotting ##
hatch_perContextDF <- hatchMeanPerContext_df_t %>%
  pivot_longer(
    cols = exon:promoter,   # columns to convert into key-value pairs
    names_to = "featureType",
    values_to = "value"
  ) %>%
  mutate(
    generation = 'Hatchlings'
    )



####      1a: Plot                ####
## Combine adult and hatchling data into single DF for plotting ##
combined_perContextDF <- rbind(adult_perContextDF, hatch_perContextDF)
colnames(adult_perContextDF)
colnames(hatch_perContextDF)
colnames(combined_perContextDF)

head(combined_perContextDF)


## plot ##
# Make sure generation and infectionFactor are factors with the correct order ##
combined_perContextDF <- combined_perContextDF %>%
  mutate(color_group = paste0(Cloacal_Parasites, "_", generation)) %>%
  mutate(
    generation = factor(generation, levels = c("Hatchlings", "Mothers")),
    color_group = factor(color_group, levels = c(
      "Infected_Hatchlings", "Uninfected_Hatchlings",
      "Infected_Mothers", "Uninfected_Mothers"
    )),
    featureType = factor(featureType)
  ) %>%
  dplyr::rename('geneticGroup' = 'Mother')

# Custom colors #
custom_colors <- c(
  "Infected_Mothers" = "#FF5F7C",
  "Uninfected_Mothers" = "#FAB0B4",
  "Infected_Hatchlings" = "#2AB",
  "Uninfected_Hatchlings" = "#B1D0E0"
)

# Set comparisons for box plot brackets #
combined_perContextDF <- combined_perContextDF %>%
  mutate(generation = factor(generation, levels = c("Hatchlings", "Mothers")))

# Build a manual bracket table: 2 brackets per featureType facet #
fts <- levels(combined_perContextDF$featureType)
ymax_by_ft <- tapply(combined_perContextDF$value, combined_perContextDF$featureType, max, na.rm = TRUE)

sig_df <- data.frame(
  featureType = rep(fts, each = 2),
  xmin = rep(c(0.75, 1.75), times = length(fts)),   # around dodged boxes at x=1 and x=2
  xmax = rep(c(1.25, 2.25), times = length(fts)),
  annotations = "n.s.",
  y_position = rep(ymax_by_ft * 1.01, each = 2)
)

##  Plot  ##
featureTypeBoxPlot <- ggplot(combined_perContextDF, aes(x = generation, y = value, fill = color_group)) +
  geom_boxplot(position = position_dodge(width = 1.1), width = 1) +
  scale_fill_manual(
    values = custom_colors,
    labels = c(
      "Infected_Hatchlings"   = "Hatchlings of Infected Mothers",
      "Uninfected_Hatchlings" = "Hatchlings of Uninfected Mothers",
      "Infected_Mothers"       = "Infected Mothers",
      "Uninfected_Mothers"     = "Uninfected Mothers"
    ))+
  geom_signif(
    comparisons = list(c("Mothers", "Hatchlings")),
    map_signif_level = TRUE, textsize = 6
  ) +
  facet_wrap(~ featureType, nrow = 1) +
  theme_bw() +
  labs(
    x = "Generation",
    y = "Methylation (%)",
    title = 'A',
    fill = NULL,
    #title = "Methylation per Feature Type"
  ) +
  # Manual n.s. brackets for infection comparisons within each generation
  geom_signif(
    data = sig_df,
    mapping = aes(xmin = xmin, xmax = xmax, annotations = annotations, y_position = y_position),
    manual = TRUE,
    inherit.aes = FALSE,
    textsize = 4,
    tip_length = 0.01
  ) +
  theme_pubr() +
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    strip.text = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    legend.text  = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.key.size = unit(1.2, "lines"),
  ) +
  guides(
    fill = guide_legend(
      nrow = 1,
      byrow = TRUE
    )
  )

featureTypeBoxPlot

####      1a: Stats               ####
set.seed(123)

### Does methylation differ between generations by feature type and by infection status? ###
library(lme4)
library(emmeans)

## Mixed effect model: ##

##  - three-way interaction of generation, infeciton status and genomic context ##

##  - Genetic group is treated as a random effect ##
lmerModel <- lmerTest::lmer(value ~ generation * parasiteFactor * featureType +
                              (1 | geneticGroup) + (1|ID), data = combined_perContextDF) 

## Summary of model ##
summary(lmerModel)
anova(lmerModel)

## Post-hoc comparison of generations within genomic context ##
featureType_emmeans <- emmeans(lmerModel, ~ generation|featureType)

## Compare specific pairs, accounting for multiple testing via fdr ##
featureType_contrasts <- contrast(featureType_emmeans, method = "pairwise", adjust = "fdr")
featureType_contrasts

## Post-hoc comparison of generations within infection status withing genomic contexts ##
infection_emmeans <- emmeans(lmerModel, ~ parasiteFactor|generation * featureType)

## Comparison of all pairs, accounting for multiple testing via fdr ##
infection_contrasts <- contrast(infection_emmeans, method = "pairwise", adjust = "fdr")
infection_contrasts





####      1b: Adults              ####
## Prepare adult df for PCA ##
adult_percMeth_t <- adultGlobalPercMethWithAnnot %>%
  column_to_rownames(var = 'CpG_ID') %>%
  dplyr::select(-c(prom, exon, intron, seqnames, start, end, geneContext)) %>%
  as.matrix(.) %>%
  t(.)

## Remove zero variance sites ##
adult_percMeth_t_noZeroVar <- adult_percMeth_t[,apply(adult_percMeth_t, 2, var) != 0]

## Run PCA ##
PCA <- prcomp(
  x = adult_percMeth_t_noZeroVar,
  scale. = TRUE
)

## Pull co-ords 
adultSummary <- summary(PCA)
adultSummary$importance[1:2, 1:2]

## Pull PC co-ordinates ##
pca_coords <- as.data.frame(PCA$x)

## Attach metadata ##
pca_coords <- pca_coords %>%
  rownames_to_column(var = 'Mother') %>%
  left_join(., meta_adults, by = 'Mother') %>%
  dplyr::rename('Parasite Status' = 'Cloacal_Parasites')

head(pca_coords)

####        1b: Plot              ####
## Prepare data for ploting ##
pca_coords$`Parasite Status` <- gsub('yes', 'Infected Mothers', pca_coords$`Parasite Status`)
pca_coords$`Parasite Status` <- gsub('no', 'Uninfected Mothers', pca_coords$`Parasite Status`)


## Plot adult global PCA ##
adultGlobalPCA <- ggplot(data = pca_coords, aes(x = PC1,
                                                y = PC2,
                                                colour = `Parasite Status`,
                                                label = Mother))+
  geom_point(size = 3, alpha = 0.8)+
  scale_colour_manual(values = c("Uninfected Mothers" = "#FAB0B4", "Infected Mothers" = "#FF5F7C"))+
  stat_ellipse()+
  theme_pubr()+
  labs(
    title = 'C'
  )+
  xlab(paste0('PC1 (', round(adultSummary$importance[2]*100, 1), '%)'))+
  ylab(paste0('PC2 (', round(adultSummary$importance[5]*100, 1), '%)'))+
  theme(
    plot.caption = element_text(hjust = 0.5, size = 12, face = "bold") # Center and style
  )+
  theme(
    plot.title = element_text(size = 20, face = 'bold'),
    strip.text = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    legend.text  = element_text(size = 16),
    legend.title = element_blank(),
    legend.key.size = unit(1.2, "lines")
  )+
  geom_label()

adultGlobalPCA

####        1b: Stats             ####
##  PERMANOVA of PCA results  ##
## Pull PC co-ordinates ##
pca_coords <- as.data.frame(PCA$x)
infection_factor <- meta_adults %>%
  column_to_rownames(var = 'Mother') %>%
  dplyr::select(Cloacal_Parasites)

## Set infection status ##
infection_factor <- as.vector(infection_factor$Cloacal_Parasites)

## Generate distance matrix of PCA co ordinates ##
dist_matrix <- dist(pca_coords) 

## Run permanova to test significance of relationship between infection & clustering ##
set.seed(42)
permanova_result <- adonis2(dist_matrix ~ infection_factor, data = meta_adults)
permanova_result

####      1c: Hatchlings          ####

## Prepare hatchling df for PCA ##
hatch_percMeth_t <- hatchGlobalPercMethWithAnnot %>%
  column_to_rownames(var = 'CpG_ID') %>%
  dplyr::select(dplyr::all_of(meta$Sample)) %>%
  as.matrix(.) %>%
  t(.)

## remove sites with NA values ##
hatch_percMeth_t_noNA <- hatch_percMeth_t[, colSums(is.na(hatch_percMeth_t)) == 0]

## Remove zero variance sites ##
hatch_percMeth_t_noZeroVar_noNA <- hatch_percMeth_t_noNA[,apply(hatch_percMeth_t_noNA, 2, var) != 0]

## Run PCA ##
PCA_hatch <- prcomp(
  x = hatch_percMeth_t_noZeroVar_noNA,
  scale. = TRUE
)

## Get PC variance contributions ##
globHatchSummary <- summary(PCA_hatch)
globHatchSummary$importance[1:2,1:2]

## Pull PC co-ordinates ##
pca_hatch_coords <- as.data.frame(PCA_hatch$x)

## Attach metadata ##
pca_hatch_coords <- pca_hatch_coords %>%
  rownames_to_column(var = 'Sample') %>%
  left_join(., meta, by = 'Sample') %>%
  dplyr::rename('Parasite Status' = 'Cloacal_Parasites')

head(pca_hatch_coords)


####        1c: Plot              ####
## Prepare data for plotting ##
pca_hatch_coords$`Parasite Status` <- gsub('yes', 'Hatchlings of Infected Mothers', pca_hatch_coords$`Parasite Status`)
pca_hatch_coords$`Parasite Status` <- gsub('no', 'Hatchlings of Uninfected Mothers', pca_hatch_coords$`Parasite Status`)

## Plot PCA ##
hatchglobal_PCA <- ggplot(data = pca_hatch_coords, aes(x = PC1,
                                                       y = PC2,
                                                       colour = `Parasite Status`))+
  geom_point(size = 3, alpha = 0.8)+
  scale_colour_manual(
    values = c("Hatchlings of Uninfected Mothers" = "#B1D0E0", "Hatchlings of Infected Mothers" = "#2AB"))+
  stat_ellipse()+
  theme_pubr()+
  xlab(paste0('PC1 (', round(globHatchSummary$importance[2]*100, 1), '%)'))+
  ylab(paste0('PC2 (', round(globHatchSummary$importance[5]*100, 1), '%)'))+
  labs(
    title = 'B'
  )+
  theme(
    plot.caption = element_text(hjust = 0.5, size = 12, face = "bold") # Center and style
  )+
  theme(
    plot.title = element_text(size = 20, face = 'bold'),
    strip.text = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    legend.text  = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.key.size = unit(1.2, "lines")
  )+
  guides(
    fill = guide_legend(nrow = 2),
    colour = guide_legend(nrow = 2)
  )
hatchglobal_PCA

####        1c: Stats             ####
##  PERMANOVA of PCA results  ##
## Pull PC co-ordinates ##
hatch_pca_coords <- as.data.frame(PCA_hatch$x)
hatch_infection_factor <- meta %>%
  dplyr::select(Cloacal_Parasites)

## Prepare infection indicator and Generate distance matrix ##
hatch_infection_factor <- as.vector(hatch_infection_factor$Cloacal_Parasites)
hatch_dist_matrix <- dist(hatch_pca_coords) 

## Run permanova to test significance of relationshipe between infection & clustering ##
set.seed(42)
permanova_result <- adonis2(hatch_dist_matrix ~ hatch_infection_factor, data = meta, permutations = 1000)
permanova_result





####      EXTRA SUPPLEMENTARY: ADULT PCA WITHOUT OUTLIERS                       ####
## Remove outlier columns (SLL189, SLL246) ##
adult_percMeth_noOutlier <- adultGlobalPercMethWithAnnot %>% dplyr::select(-c(SLL189, SLL246))
  
## Prepare adult df for PCA ##
adult_percMeth_t <- adult_percMeth_noOutlier %>%
  column_to_rownames(var = 'CpG_ID') %>%
  dplyr::select(-c(prom, exon, intron, seqnames, start, end, geneContext)) %>%
  as.matrix(.) %>%
  t(.)

## Remove zero variance sites ##
adult_percMeth_t_noZeroVar <- adult_percMeth_t[,apply(adult_percMeth_t, 2, var) != 0]

## Run PCA ##
PCA <- prcomp(
  x = adult_percMeth_t_noZeroVar,
  scale. = TRUE
)

## Pull 
adultSummary <- summary(PCA)
adultSummary$importance[1:2, 1:2]

## Pull PC co-ordinates ##
pca_coords <- as.data.frame(PCA$x)

## Attach metadata ##
pca_coords <- pca_coords %>%
  rownames_to_column(var = 'Mother') %>%
  left_join(., meta_adults, by = 'Mother') %>%
  dplyr::rename('Parasite Status' = 'Cloacal_Parasites')

head(pca_coords)

## Prepare data for ploting ##
pca_coords$`Parasite Status` <- gsub('yes', 'Infected Mothers', pca_coords$`Parasite Status`)
pca_coords$`Parasite Status` <- gsub('no', 'Uninfected Mothers', pca_coords$`Parasite Status`)


## Plot adult global PCA ##
adultGlobalPCA <- ggplot(data = pca_coords, aes(x = PC1,
                                                y = PC2,
                                                colour = `Parasite Status`
                                                ))+
  geom_point(size = 3, alpha = 0.8)+
  scale_colour_manual(values = c("Uninfected Mothers" = "#FAB0B4", "Infected Mothers" = "#FF5F7C"))+
  stat_ellipse()+
  theme_pubr()+
  labs(
    title = 'C'
  )+
  xlab(paste0('PC1 (', round(adultSummary$importance[2]*100, 1), '%)'))+
  ylab(paste0('PC2 (', round(adultSummary$importance[5]*100, 1), '%)'))+
  theme(
    plot.caption = element_text(hjust = 0.5, size = 12, face = "bold") # Center and style
  )+
  theme(
    plot.title = element_text(size = 20, face = 'bold'),
    strip.text = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    legend.text  = element_text(size = 16),
    legend.title = element_blank(),
    legend.key.size = unit(1.2, "lines")
  )

adultGlobalPCA

##  PERMANOVA of PCA results  ##
## Pull PC co-ordinates ##
pca_coords <- as.data.frame(PCA$x)

## Remove outliers from metadata ##
meta_adults_noOutliers <- meta_adults %>%
  filter(!Mother %in% c('SLL246', 'SLL189'))

infection_factor <- meta_adults_noOutliers %>%
  column_to_rownames(var = 'Mother') %>%
  dplyr::select(Cloacal_Parasites)

## Set infection status ##
infection_factor <- as.vector(infection_factor$Cloacal_Parasites)

## Generate distance matrix of PCA co ordinates ##
dist_matrix <- dist(pca_coords) 

## Run permanova to test significance of relationship between infection & clustering ##
permanova_result <- adonis2(dist_matrix ~ infection_factor, data = meta_adults)
permanova_result


####      EXTRA: 6.12.26: PERMANOVA with Meth Matrix    ####
####          Adult Global        ####
## Load required objects ##
adult_percMeth <- readRDS(
  paste0(workdir, 'analysisObjects/adultGlobalPercMethWithAnnot.RDS')
) %>%
  dplyr::select(tidyr::starts_with('SLL'))

## Prepare methylation matrix ##
adult_percMeth_t <- adult_percMeth %>%
  as.matrix() %>%
  t()

## Match metadata to methylation matrix ##
meta_adults <- meta_adults %>%
  dplyr::slice(
    match(rownames(adult_percMeth_t), Mother)
  )

stopifnot(
  identical(
    rownames(adult_percMeth_t),
    meta_adults$Mother
  )
)

## Set infection status ##
cluster_factor <- meta_adults$Cloacal_Parasites

## Generate distance matrix ##
dist_matrix_adult <- dist(
  adult_percMeth_t,
  method = 'euclidean'
)

## Run PERMANOVA ##
set.seed(42)

permanova_result_adultGlobal <- adonis2(
  dist_matrix_adult ~ cluster_factor,
  data = meta_adults,
  permutations = 999
)

permanova_result_adultGlobal

####          Hatch Global        ####
## Load required objects ##
hatch_percMeth <- readRDS(
  paste0(workdir, 'analysisObjects/hatchGlobalPercMethWithAnnot.RDS')
) %>%
  dplyr::select(dplyr::matches('[0-9]'))

## Prepare methylation matrix ##
hatch_percMeth_t <- hatch_percMeth %>%
  as.matrix() %>%
  t()

## Match metadata to methylation matrix ##
meta_hatch <- meta %>%
  dplyr::slice(
    match(rownames(hatch_percMeth_t), Sample)
  )

stopifnot(
  identical(
    rownames(hatch_percMeth_t),
    meta$Sample
  )
)

## Set infection status ##
cluster_factor <- meta$Cloacal_Parasites

## Generate distance matrix ##
dist_matrix_hatch <- dist(
  hatch_percMeth_t,
  method = 'euclidean'
)

## Run PERMANOVA ##
set.seed(42)

permanova_result_hatchGlobal <- adonis2(
  dist_matrix_hatch ~ cluster_factor,
  data = meta,
  permutations = 999
)

permanova_result_hatchGlobal
