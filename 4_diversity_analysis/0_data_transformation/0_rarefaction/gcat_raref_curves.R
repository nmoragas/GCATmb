setwd("/mnt/hydra/ubs/shared/users/DavidBars/GCAT_metadata_inicial/phyloseq")
library(phyloseq)

ps_gcat<-readRDS("GCAT_phyloseqobject.rds")

set.seed(123)
sample_sums(ps_gcat)
psdata=ps_gcat

# FUNCTION

calculate_rarefaction_curves <- function(psdata, measures, depths) {
  require('plyr') # ldply
  require('reshape2') # melt
  
  estimate_rarified_richness <- function(psdata, measures, depth) {
    if(max(sample_sums(psdata)) < depth) return()
    psdata <- prune_samples(sample_sums(psdata) >= depth, psdata)
    
    rarified_psdata <- rarefy_even_depth(psdata, depth, verbose = FALSE)
    
    alpha_diversity <- estimate_richness(rarified_psdata, measures = measures)
    
    # as.matrix forces the use of melt.array, which includes the Sample names (rownames)
    molten_alpha_diversity <- melt(as.matrix(alpha_diversity), varnames = c('Sample', 'Measure'), value.name = 'Alpha_diversity')
    
    molten_alpha_diversity
  }
  
  names(depths) <- depths # this enables automatic addition of the Depth to the output by ldply
  rarefaction_curve_data <- ldply(depths, estimate_rarified_richness, psdata = psdata, measures = measures, .id = 'Depth', .progress = ifelse(interactive(), 'text', 'none'))
  
  # convert Depth from factor to numeric
  rarefaction_curve_data$Depth <- as.numeric(levels(rarefaction_curve_data$Depth))[rarefaction_curve_data$Depth]
  
  rarefaction_curve_data
}

# SPECIE

rarefaction_curve_data <- calculate_rarefaction_curves(psdata, c('Observed','Shannon'), rep(c(1, 10, 100, 1000, 1:100 * 10000), each = 10))

saveRDS(rarefaction_curve_data, file = "rarefaction_curve_gcat_especie.rds")


# GENUS


psdata2<-readRDS("ps_gcat_genus.rds")

rarefaction_curve_genus <- calculate_rarefaction_curves(psdata2, c('Observed','Shannon'), rep(c(1, 10, 100, 1000, 1:100 * 10000), each = 10))


saveRDS(rarefaction_curve_data_genus, file = "rarefaction_curve_gcat_genus.rds")


#FAMILY


psdata3<-readRDS("ps_gcat_family.rds")

rarefaction_curve_family <- calculate_rarefaction_curves(psdata3, c('Observed','Shannon'), rep(c(1, 10, 100, 1000, 1:100 * 10000), each = 10))


saveRDS(rarefaction_curve_data_family, file = "rarefaction_curve_gcat_family.rds")



#PHYLUM


psdata4<-readRDS("ps_gcat_phylum.rds")

rarefaction_curve_phylum <- calculate_rarefaction_curves(psdata4, c('Observed','Shannon'), rep(c(1, 10, 100, 1000, 1:100 * 10000), each = 10))


saveRDS(rarefaction_curve_data_phylum, file = "rarefaction_curve_gcat_phylum.rds")

