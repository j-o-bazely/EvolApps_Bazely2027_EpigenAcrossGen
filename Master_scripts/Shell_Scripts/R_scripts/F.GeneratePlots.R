
#### F. Generate prediction plots ####

####  Box plot of predictions ####
## Prepare environment ##

library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggnewscale)


## Define paths ##

workdir <- '/gpfs/scratch/bty500/final_hatch_ML_varFilt/hatch_ML_workdir'

metrics_dir <- file.path(
  workdir,
  'output/ML_metrics'
)

plot_dir <- file.path(
  metrics_dir,
  'plots'
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## Define input files ##

potential_file <- file.path(
  metrics_dir,
  'potentialDMS_validation_boxplot_data.csv'
)

refined_file <- file.path(
  metrics_dir,
  'refinedDMS_validation_boxplot_data.csv'
)


## Load prediction data ##

potentPredict <- read.csv(potential_file)

refinePredict <- read.csv(refined_file)


## Add dataset identifiers ##

potentPredict <- potentPredict %>%
  mutate(
    Dataset = 'Potential'
  )

refinePredict <- refinePredict %>%
  mutate(
    Dataset = 'Refined'
  )


## Combine prediction data ##

combinedPredict <- bind_rows(
  potentPredict,
  refinePredict
)


## Set factor levels ##

combinedPredict <- combinedPredict %>%
  mutate(
    Actual_status = factor(
      Actual_status,
      levels = c(0, 1),
      labels = c('Uninfected', 'Infected')
    ),
    Dataset = factor(
      Dataset,
      levels = c('Potential', 'Refined')
    ),
    Mother = factor(
      Mother,
      levels = c('SLL255', 'SLL269', 'SLL106', 'SLL109')
    )
  )


## Define maternal group colours ##

mother_colours <- c(
  'SLL255' = '#FF5F7C',
  'SLL269' = '#FF5F7C',
  'SLL106' = '#F9B0B4',
  'SLL109' = '#F9B0B4'
)


## Define maternal group shapes ##

mother_shapes <- c(
  'SLL255' = 21,
  'SLL269' = 22,
  'SLL106' = 21,
  'SLL109' = 22
)


## Define dataset colours ##

dataset_colours <- c(
  'Potential' = '#2166AC',
  'Refined' = '#B2182B'
)


## Generate box plot ##

prediction_boxplot <- ggplot(
  combinedPredict,
  aes(
    x = Actual_status,
    y = Predicted_probability
  )
) +
  
  ## Box plots ##
  geom_boxplot(
    aes(
      fill = Actual_status,
      colour = Dataset,
      group = interaction(Actual_status, Dataset)
    ),
    position = position_dodge(width = 0.7),
    width = 0.6,
    alpha = 0.35,
    outlier.shape = NA
  ) +
  
  ## Define box plot fill scale ##
  scale_fill_manual(
    values = c(
      'Uninfected' = 'grey85',
      'Infected' = 'grey60'
    ),
    name = 'Actual infection status'
  ) +
  
  ## Define box plot outline scale ##
  scale_colour_manual(
    values = dataset_colours,
    name = 'Feature dataset'
  ) +
  
  ## Reset fill scale for maternal groups ##
  ggnewscale::new_scale_fill() +
  
  ## Reset colour scale for subsequent layers ##
  ggnewscale::new_scale_colour() +
  
  ## Individual sample predictions ##
  geom_jitter(
    aes(
      shape = Mother,
      fill = Mother,
      colour = Dataset,
      group = interaction(Actual_status, Dataset)
    ),
    position = position_jitterdodge(
      jitter.width = 0.12,
      dodge.width = 0.7
    ),
    size = 2.5,
    alpha = 0.85,
    stroke = 0.6
  ) +
  
  ## Maternal group fill colours ##
  scale_fill_manual(
    values = mother_colours,
    name = 'Maternal group'
  ) +
  
  ## Maternal group shapes ##
  scale_shape_manual(
    values = mother_shapes,
    name = 'Maternal group'
  ) +
  
  ## Dataset point outlines ##
  scale_colour_manual(
    values = dataset_colours,
    name = 'Feature dataset'
  ) +
  
  ## Prediction threshold ##
  geom_hline(
    yintercept = 0.9,
    linetype = 'dashed',
    colour = 'black',
    linewidth = 0.6
  ) +
  
  ## Axis labels ##
  labs(
    x = 'False Positive Rate',
    y = 'True Positive Rate',
    title = 'Model prediction probabilities',
    subtitle = 'Comparison of potential and refined DMS datasets'
  ) +
  
  ## Plot formatting ##
  theme_pubr() +
  
  theme(
    plot.title = element_text(
      face = 'bold',
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    axis.title = element_text(
      face = 'bold'
    ),
    legend.position = 'right',
    legend.title = element_text(
      face = 'bold'
    )
  ) +
  
  ## Probability axis ##
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.1),
    expand = expansion(mult = c(0, 0.02))
  )


## Display plot ##

print(prediction_boxplot)


## Save plot ##

#ggsave(
#  filename = file.path(
#    plot_dir,
#    'prediction_probabilities_boxplot.png'
#  ),
#  plot = prediction_boxplot,
#  width = 10,
#  height = 7,
#  dpi = 300
#)

#ggsave(
#  filename = file.path(
#    plot_dir,
#    'prediction_probabilities_boxplot.pdf'
#  ),
#  plot = prediction_boxplot,
#  width = 10,
#  height = 7
#)


## Save combined prediction data ##

#write.csv(
#  combinedPredict,
#  file.path(
#    metrics_dir,
#    'combined_validation_predictions.csv'
#  ),
#  row.names = FALSE
#)


message('### Prediction plots generated successfully ###')


####  Box plot of methylation levels in training data  ####
## Load methylation data for training samples ##
hatch_meth_train <- readRDS('/gpfs/scratch/bty500/final_hatch_ML_varFilt/hatch_ML_workdir/tmp/hatch_masterSplit_trainingSamples_percMeth.RDS')

## Generate list of top four coefficients ##
coefs <- c('SLK063_ragtag_chr3.153762507.153762507', 'SLK063_ragtag_chr4.14170543.14170543',
           'SLK063_ragtag_chr1.105268330.105268330', 'SLK063_ragtag_chr3.179054185.179054185'
)


## Subset for coef data ##
hatch_meth_train_PercMeth_topCoefs <- as.data.frame(hatch_meth_train) %>%
  filter(rownames(.) %in% coefs)

head(hatch_meth_train_PercMeth_topCoefs)

## Transform and prepare for plotting ##
hatch_meta <- read.csv('/gpfs/scratch/bty500/final_hatch_ML_varFilt/hatch_ML_workdir/input/hatch_metadata.csv')

hatch_meth_train_PercMeth_topCoefs_t <- as.data.frame(t(hatch_meth_train_PercMeth_topCoefs)) %>%
  rownames_to_column(var = 'Sample') %>%
  left_join(., hatch_meta %>% dplyr::select(c(Sample, maternal_infection_status)), by = 'Sample') %>%
  mutate(
    maternal_infection_status = ifelse(maternal_infection_status == 'no', 'Uninfected', 'Infected')
  )


## Pivot long for plotting ##
hatch_meth_train_PercMeth_topCoefs_t_long <- pivot_longer(
  hatch_meth_train_PercMeth_topCoefs_t,
  cols = starts_with('SLK'),
  names_to = 'potentialDMSbiomarker',
  values_to = 'methylation'
)

## Set maternal infection status order ##
hatch_meth_train_PercMeth_topCoefs_t_long <- hatch_meth_train_PercMeth_topCoefs_t_long %>%
  mutate(
    maternal_infection_status = factor(
      maternal_infection_status,
      levels = c('Uninfected', 'Infected')
    )
  )

## plot, faceted by biomarker ##
hatch_meth_train_PercMeth_topCoefs_plot <- ggplot(
  hatch_meth_train_PercMeth_topCoefs_t_long,
  aes(
    x = '',
    y = methylation,
    fill = maternal_infection_status
  )
) +
  
  ## Boxplots ##
  geom_boxplot(
    width = 0.65,
    position = position_dodge(width = 0.75),
    colour = 'grey35',
    linewidth = 0.7,
    outlier.size = 2
  )+
  
  ## Facet by biomarker ##
  facet_wrap(
    ~ potentialDMSbiomarker,
    nrow = 1
  ) +
  
  ## Fill colours ##
  scale_fill_manual(
    values = c(
      'Infected' = '#20A6B7',
      'Uninfected' = '#A9C9D8'
    ),
    name = 'Maternal Infection Status'
  ) +
  
  ## Y-axis ##
  scale_y_continuous(
    breaks = seq(0, 100, 25),
  ) +
  
  ## Keep y-axis between 0 and 100 ##
  coord_cartesian(
    ylim = c(0, 100)
  ) +
  
  ## Axis labels ##
  labs(
    x = NULL,
    y = NULL
  ) +
  
  ## Plot theme ##
  theme_pubr(
    base_size = 12
  ) +
  
  theme(
    ## Legend ##
    legend.position = 'top',
    legend.title = element_text(
      size = 12,
      face = 'bold'
    ),
    legend.text = element_text(
      size = 10
    ),
    
    ## Facet headers ##
    strip.background = element_rect(
      fill = 'grey90',
      colour = 'grey35',
      linewidth = 0.7
    ),
    strip.text = element_text(
      size = 11,
      colour = 'grey20'
    ),
    
    ## X-axis ##
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    ## Y-axis ##
    axis.text.y = element_text(
      size = 10,
      colour = 'grey20'
    ),
    
    ## Panel spacing ##
    panel.spacing = unit(0.4, 'cm'),
    
  )


## Display plot ##
print(hatch_meth_train_PercMeth_topCoefs_plot)



####  Box plot of methylation levels in validation data  ####
## Load methylation data for validing samples ##
hatch_meth_valid <- readRDS('/gpfs/scratch/bty500/final_hatch_ML_varFilt/hatch_ML_workdir/tmp/hatch_masterSplit_validationSamples_uniteObj.RDS') %>%
  percMethylation(., rowids = T)

## Generate list of top four coefficients ##
coefs <- c('SLK063_ragtag_chr3.153762507.153762507', 'SLK063_ragtag_chr4.14170543.14170543',
           'SLK063_ragtag_chr1.105268330.105268330', 'SLK063_ragtag_chr3.179054185.179054185'
)


## Subset for coef data ##
hatch_meth_valid_PercMeth_topCoefs <- as.data.frame(hatch_meth_valid) %>%
  filter(rownames(.) %in% coefs)

head(hatch_meth_valid_PercMeth_topCoefs)

## Transform and prepare for plotting ##
hatch_meta <- read.csv('/gpfs/scratch/bty500/final_hatch_ML_varFilt/hatch_ML_workdir/input/hatch_metadata.csv')

hatch_meth_valid_PercMeth_topCoefs_t <- as.data.frame(t(hatch_meth_valid_PercMeth_topCoefs)) %>%
  rownames_to_column(var = 'Sample') %>%
  left_join(., hatch_meta %>% dplyr::select(c(Sample, maternal_infection_status)), by = 'Sample') %>%
  mutate(
    maternal_infection_status = ifelse(maternal_infection_status == 'no', 'Uninfected', 'Infected')
  )


## Pivot long for plotting ##
hatch_meth_valid_PercMeth_topCoefs_t_long <- pivot_longer(
  hatch_meth_valid_PercMeth_topCoefs_t,
  cols = starts_with('SLK'),
  names_to = 'potentialDMSbiomarker',
  values_to = 'methylation'
)

## Set maternal infection status order ##
hatch_meth_valid_PercMeth_topCoefs_t_long <- hatch_meth_valid_PercMeth_topCoefs_t_long %>%
  mutate(
    maternal_infection_status = factor(
      maternal_infection_status,
      levels = c('Uninfected', 'Infected')
    )
  )

## plot, faceted by biomarker ##
hatch_meth_valid_PercMeth_topCoefs_plot <- ggplot(
  hatch_meth_valid_PercMeth_topCoefs_t_long,
  aes(
    x = '',
    y = methylation,
    fill = maternal_infection_status
  )
) +
  
  ## Boxplots ##
  geom_boxplot(
    width = 0.65,
    position = position_dodge(width = 0.75),
    colour = 'grey35',
    linewidth = 0.7,
    outlier.size = 2
  )+
  
  ## Facet by biomarker ##
  facet_wrap(
    ~ potentialDMSbiomarker,
    nrow = 1
  ) +
  
  ## Fill colours ##
  scale_fill_manual(
    values = c(
      'Infected' = '#20A6B7',
      'Uninfected' = '#A9C9D8'
    ),
    name = 'Maternal Infection Status'
  ) +
  
  ## Y-axis ##
  scale_y_continuous(
    breaks = seq(0, 100, 25),
  ) +
  
  ## Keep y-axis between 0 and 100 ##
  coord_cartesian(
    ylim = c(0, 100)
  ) +
  
  ## Axis labels ##
  labs(
    x = NULL,
    y = NULL
  ) +
  
  ## Plot theme ##
  theme_pubr(
    base_size = 12
  ) +
  
  theme(
    ## Legend ##
    legend.position = 'top',
    legend.title = element_text(
      size = 12,
      face = 'bold'
    ),
    legend.text = element_text(
      size = 10
    ),
    
    ## Facet headers ##
    strip.background = element_rect(
      fill = 'grey90',
      colour = 'grey35',
      linewidth = 0.7
    ),
    strip.text = element_text(
      size = 11,
      colour = 'grey20'
    ),
    
    ## X-axis ##
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    ## Y-axis ##
    axis.text.y = element_text(
      size = 10,
      colour = 'grey20'
    ),
    
    ## Panel spacing ##
    panel.spacing = unit(0.4, 'cm'),
    
  )


## Display plot ##
print(hatch_meth_valid_PercMeth_topCoefs_plot)