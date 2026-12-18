setwd("/mnt/hydra/ubs/shared/users/DavidBars/GCAT_metadata_inicial/phyloseq")
ps_gcat<-readRDS("GCAT_phyloseqobject.rds")
library(phyloseq)
ntaxa(ps_gcat)
#4518 species


#------------------------------------------------#
#                                                #
#           RAREFACTION                          # 
#                                                #
#------------------------------------------------#




# Espècies

set.seed(123)
sample_sums(ps_gcat)
psdata=ps_gcat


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
# PENDING(mirar comentari linia 100), no s'ha pogut obtenir aquest gràfic, llençat a qsub desde 11/08:

# rarefaction_curve_data <- calculate_rarefaction_curves(psdata, c('Observed','Shannon'), rep(c(1, 10, 100, 1000, 1:100 * 10000), each = 10))
# 
# 
# saveRDS(rarefaction_curve_data, file = "rarefaction_curve_gcat_especie.rds")
# 
# ps_gcat_genus<-tax_glom(ps_gcat,taxrank = "Genus")
# 
# psdata=ps_gcat_genus
# 
# 
# rarefaction_curve_data <- calculate_rarefaction_curves(psdata, c('Observed','Shannon'), rep(c(1, 10, 100, 1000, 1:100 * 10000), each = 10))
# 
# 
# saveRDS(rarefaction_curve_data, file = "rarefaction_curve_gcat_genus.rds")
# 
# 
# 
# summary(rarefaction_curve_data)
# 
# rarefaction_curve_data_summary <- ddply(rarefaction_curve_data, c('Depth', 'Sample', 'Measure'), summarise, Alpha_diversity_mean = mean(Alpha_diversity), Alpha_diversity_sd = sd(Alpha_diversity))
# #Add sample data
# a=data.frame(sample_data(psdata))
# a<-tibble::rownames_to_column(a, "SampleID")
# rownames(a)=a$SampleID
# colnames(a)[1]="Sample"
# rarefaction_curve_data_summary_verbose <- merge(rarefaction_curve_data_summary, a, by.x = 'Sample', by.y = 'row.names')
# 
# library('ggplot2')
# 
# alpha_diversity_rarefaction<-ggplot(
#   data = rarefaction_curve_data_summary_verbose,
#   mapping = aes(
#     x = Depth,
#     y = Alpha_diversity_mean,
#     ymin = Alpha_diversity_mean - Alpha_diversity_sd,
#     ymax = Alpha_diversity_mean + Alpha_diversity_sd,
#     colour = Diagnosis,
#     group = Sample
#   )
# ) + geom_line(
# ) + xlim(0,500000) + geom_pointrange( 
# ) + facet_wrap(
#   facets = ~ Measure,
#   scales = 'free_y'
# )
# alpha_diversity_rarefaction
# ggsave("rarefaction_Franzosa.jpeg", width = 8, height = 5.5, units = 'in', dpi = 300)

# Tota aquesta part anterior es va llençar a la consola de R amb una qsub, però ja porta dos dies i res, ni ha acabat la primera.



# Typically, the rarefaction depth chosen is the minimum sample depth (in this case 335385)
min(sample_sums(psdata))
set.seed(1) 
ps.rarefied = rarefy_even_depth(psdata, rngseed=1, sample.size=min(sample_sums(psdata)), replace=F) # replace to False is strongly recommended

ps.rarefied

saveRDS(ps.rarefied,"ps_rarefied_GCAT_especies.rds")



################################################################################
################################################################################


## Define the Rarefaction Efficiency Index (REI) function
# REI 3 categories

REI <- function(otu_matrix, rarefied_depth, group, taxa_are_rows=FALSE){
  
  # Transpose the matrix if taxa are rows
  if(taxa_are_rows) {
    otu_matrix <- t(otu_matrix)
  }
  
  # Calculate the library size (sum of each row)
  library_size <- rowSums(otu_matrix)
  
  # Filter the matrix and group based on the rarefied depth
  otu_matrix <- otu_matrix[library_size >= rarefied_depth, ]
  group <- group[library_size >= rarefied_depth]
  library_size <- library_size[library_size >= rarefied_depth]
  
  # Get the unique groups and their sizes
  group_lvl <- unique(group)
  n1 <- sum(group == group_lvl[1])
  n2 <- sum(group == group_lvl[2])
  n3 <- sum(group == group_lvl[3])
  
  # Calculate variance proportions for each group
  var_prop1 <- apply(otu_matrix[group == group_lvl[1], ] / library_size[group == group_lvl[1]], 2, var)
  var_prop_rrf1 <- apply(otu_matrix[group == group_lvl[1], ] / library_size[group == group_lvl[1]], 2, function(col) {
    var(col) + 1 / rarefied_depth * mean(col * (1 - col) * (library_size[group == group_lvl[1]] - rarefied_depth) / (library_size[group == group_lvl[1]] - 1))
  })
  
  var_prop2 <- apply(otu_matrix[group == group_lvl[2], ] / library_size[group == group_lvl[2]], 2, var)
  var_prop_rrf2 <- apply(otu_matrix[group == group_lvl[2], ] / library_size[group == group_lvl[2]], 2, function(col) {
    var(col) + 1 / rarefied_depth * mean(col * (1 - col) * (library_size[group == group_lvl[2]] - rarefied_depth) / (library_size[group == group_lvl[2]] - 1))
  })
  
  var_prop3 <- apply(otu_matrix[group == group_lvl[3], ] / library_size[group == group_lvl[3]], 2, var)
  var_prop_rrf3 <- apply(otu_matrix[group == group_lvl[3], ] / library_size[group == group_lvl[3]], 2, function(col) {
    var(col) + 1 / rarefied_depth * mean(col * (1 - col) * (library_size[group == group_lvl[3]] - rarefied_depth) / (library_size[group == group_lvl[3]] - 1))
  })
  
  # Calculate the REI
  (var_prop1 / n1 + var_prop2 / n2 + var_prop3 / n3) / 
    (var_prop_rrf1 / n1 + var_prop_rrf2 / n2 + var_prop_rrf3 / n3)
}

# Calculate REI for exposome (3 categories)
REIs_exposome <- REI(otu_table(ps_gcat), min(sample_sums(ps_gcat)), sample_data(ps_gcat)$Exposome_urbanization, taxa_are_rows=TRUE)
# Calculate the mean REI for exposome variable
mean(REIs_exposome, na.rm=TRUE)
# [1] 0.9247583
sd(REIs_exposome, na.rm = T)
# [1] 0.179957



# Calculate REI for AgeGroup (3 categories)
REIs_agegroup <- REI(otu_table(ps_gcat), min(sample_sums(ps_gcat)), sample_data(ps_gcat)$AgeGroup, taxa_are_rows=TRUE)
# Calculate the mean REI for exposome variable
mean(REIs_agegroup, na.rm=TRUE)
# [1] 0.9477812
sd(REIs_agegroup, na.rm = T)
# [1] 0.1509515




#### REI 2 FACTORS
# 
# REI_2_groups <- function(otu_matrix, rarefied_depth, group, taxa_are_rows=FALSE){
#   
#   # Transpose the matrix if taxa are rows
#   if(taxa_are_rows) {
#     otu_matrix <- t(otu_matrix)
#   }
#   
#   # Calculate the library size (sum of each row)
#   library_size <- rowSums(otu_matrix)
#   
#   # Filter the matrix and group based on the rarefied depth
#   otu_matrix <- otu_matrix[library_size >= rarefied_depth, ]
#   group <- group[library_size >= rarefied_depth]
#   library_size <- library_size[library_size >= rarefied_depth]
#   
#   # Get the unique groups and their sizes
#   group_lvl <- unique(group)
#   n1 <- sum(group == group_lvl[1])
#   n2 <- sum(group == group_lvl[2])
#   
#   # Calculate variance proportions for each group
#   var_prop1 <- apply(otu_matrix[group == group_lvl[1], ] / library_size[group == group_lvl[1]], 2, var)
#   var_prop_rrf1 <- apply(otu_matrix[group == group_lvl[1], ] / library_size[group == group_lvl[1]], 2, function(col) {
#     var(col) + 1 / rarefied_depth * mean(col * (1 - col) * (library_size[group == group_lvl[1]] - rarefied_depth) / (library_size[group == group_lvl[1]] - 1))
#   })
#   
#   var_prop2 <- apply(otu_matrix[group == group_lvl[2], ] / library_size[group == group_lvl[2]], 2, var)
#   var_prop_rrf2 <- apply(otu_matrix[group == group_lvl[2], ] / library_size[group == group_lvl[2]], 2, function(col) {
#     var(col) + 1 / rarefied_depth * mean(col * (1 - col) * (library_size[group == group_lvl[2]] - rarefied_depth) / (library_size[group == group_lvl[2]] - 1))
#   })
#   
#   # Calculate the REI
#   (var_prop1 / n1 + var_prop2 / n2) / 
#     (var_prop_rrf1 / n1 + var_prop_rrf2 / n2)
# }
# 
# # Sex:
# 
# # Calculate REI for Sex (2 levels)
# REIs_sex <- REI(otu_table(ps_gcat), min(sample_sums(ps_gcat)), sample_data(ps_gcat)$Sex, taxa_are_rows=T)
# Calculate the mean REI for exposome variable
mean(REIs_sex, na.rm=TRUE)
surtNA
sd(REIs_sex, na.rm = T)
surtNA




REI_6_groups <- function(otu_matrix, rarefied_depth, group, taxa_are_rows=FALSE){
  
  # Transpose the matrix if taxa are rows
  if(taxa_are_rows) {
    otu_matrix <- t(otu_matrix)
  }
  
  # Calculate the library size (sum of each row)
  library_size <- rowSums(otu_matrix)
  
  # Filter the matrix and group based on the rarefied depth
  otu_matrix <- otu_matrix[library_size >= rarefied_depth, ]
  group <- group[library_size >= rarefied_depth]
  library_size <- library_size[library_size >= rarefied_depth]
  
  # Get the unique groups and their sizes
  group_lvl <- unique(group)
  n_groups <- length(group_lvl)
  group_sizes <- sapply(group_lvl, function(g) sum(group == g))
  
  # Initialize storage for variance proportions and rarefaction-corrected variances
  var_props <- matrix(0, nrow = n_groups, ncol = ncol(otu_matrix))
  var_props_rrf <- matrix(0, nrow = n_groups, ncol = ncol(otu_matrix))
  
  # Calculate variance proportions and rarefaction-corrected variances for each group
  for (i in 1:n_groups) {
    group_i <- group_lvl[i]
    group_indices <- group == group_i
    var_props[i, ] <- apply(otu_matrix[group_indices, ] / library_size[group_indices], 2, var)
    var_props_rrf[i, ] <- apply(otu_matrix[group_indices, ] / library_size[group_indices], 2, function(col) {
      var(col) + 1 / rarefied_depth * mean(col * (1 - col) * (library_size[group_indices] - rarefied_depth) / (library_size[group_indices] - 1))
    })
  }
  
  # Calculate the REI
  total_var_props <- rowSums(var_props / group_sizes)
  total_var_props_rrf <- rowSums(var_props_rrf / group_sizes)
  
  rei <- total_var_props / total_var_props_rrf
  rei
}

REIs_sex <- REI(otu_table(ps_gcat), min(sample_sums(ps_gcat)), sample_data(ps_gcat)$Sex, taxa_are_rows=T)
mean(REIs_sex, na.rm=TRUE)
surtNA
sd(REIs_sex, na.rm = T)
surtNA

REIs_studies <- REI(otu_table(ps_gcat), min(sample_sums(ps_gcat)), sample_data(ps_gcat)$Studies, taxa_are_rows=T)
mean(REIs_studies, na.rm=TRUE)
# [1] 0.9324985
sd(REIs_studies, na.rm=TRUE)
# [1] 0.1712791


###############################################################################
###############################################################################

#### TOTA AQUESTA PART DE SOTA ES DESENVOLUPAMENT ALFA-DIVERSITY. NO MIRAR.
# OBRIR EL SCRIPT R CORRESPONENT.



##########
##########
library(phyloseq)
library(ggpubr)
library(ggplot2)

# Define comparisons
custom_palette <- c("#5d48b8", "goldenrod", "#1192e8", "#9f1853", "#fa4d56", "#570408", "#198038", "#002d9c", "#ee538b", "#b28600")

comparisons <- list(c("Female", "Male"))

###################
# Phylum
###################

# Els objectes phyloseq rarefied, s'han calculat via comandos a R perquè aquí al IDE es bloquejava.

ps_raref_phylum<-readRDS("ps_rarefied_GCAT_phylum.rds")


# Calculate Shannon diversity and Chao1 index

alpha_phylum <- plot_richness(ps_raref_phylum, x = "Sex", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons = comparisons) +
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Phylum") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_phylum





###################
# Family
###################

ps_raref_family<-readRDS("ps_rarefied_GCAT_family.rds")



# Calculate Shannon diversity and Chao1 index

alpha_family <- plot_richness(ps_raref_family, x = "Sex", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons = comparisons) +
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Family") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_family


###################
# Genus
###################

ps_raref_genus<-readRDS("ps_rarefied_GCAT_genus.rds")



# Calculate Shannon diversity and Chao1 index

alpha_genus <- plot_richness(ps_raref_genus, x = "Sex", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons = comparisons) +
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Genus") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_genus



###################
# Specie
###################

ps_raref_specie<-readRDS("ps_rarefied_GCAT_specie.rds")



# Calculate Shannon diversity and Chao1 index

alpha_specie <- plot_richness(ps_raref_specie, x = "Sex", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons = comparisons) +
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Specie") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_specie


library(cowplot)

alfa_plot_sex<-plot_grid(alpha_phylum, alpha_family, alpha_genus, alpha_specie, labels = "auto", ncol=2)
alfa_plot_sex

save_plot("alfa_diversityplots_bysex.jpeg", alfa_plot_sex, base_height = 8, base_width = 15, base_aspect_ratio = 0.8, bg="white")



################################################################################
###### By AGE GROUP


# Define comparisons
custom_palette <- c("#C2BBE4", "#AA9FDA", "#7A69C5", "#e8c15f", "#e1af33", "#c4941d", "#198038", "#002d9c", "#ee538b", "#b28600")


comparisons <- list(
  c("43-53", "54-64"),
  c("43-53", "65-73"),
  c("54-64", "65-73")
)

comparisonsdef <- list(
  c("Female:43-53", "Female:54-64"),
  c("Female:43-53", "Female:65-73"),
  c("Female:54-64", "Female:65-73"),
  c("Male:43-53", "Male:54-64"),
  c("Male:43-53", "Male:65-73"),
  c("Male:54-64", "Male:65-73")
)




###################
# Phylum
###################

# Els objectes phyloseq rarefied, s'han calculat via comandos a R perquè aquí al IDE es bloquejava.

ps_raref_phylum<-readRDS("ps_rarefied_GCAT_phylum.rds")



############################# OBJECTIUS
# Vull intentar plotar per facet females i males i cada barra amb color diferent per mantenir-ho.
# Algo em falla, preguntar-ho a comunitat.
###########################

# Extract metadata from the phyloseq object
sample_data_df <- as.data.frame(sample_data(ps_raref_phylum))

# Add the combination variable
sample_data_df$Combination <- as.factor(with(sample_data_df, paste(Sex, AgeGroup, sep = ":")))

# Convert back to a phyloseq SampleData object
sample_data_ps <- sample_data(sample_data_df)

# Update the phyloseq object with the new metadata
ps_phylum_updated <- merge_phyloseq(ps_raref_phylum, sample_data_ps)



# Calculate Shannon diversity and Chao1 index

alpha_phylum <- plot_richness(ps_phylum_updated, x = "AgeGroup", color = "Combination", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  comparisonsdef) +
  facet_wrap(~Sex)+
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Phylum") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_phylum


unique_combinations <- unique(sample_data_df$Combination)

# Validate each comparison
valid_comparisons <- sapply(comparisonsdef, function(comp) all(comp %in% unique_combinations))

if (any(!valid_comparisons)) {
  stop("Some comparisons contain levels not present in the data.")
}

# Print invalid comparisons for debugging
invalid_comparisons <- comparisonsdef[!valid_comparisons]
print(invalid_comparisons)

###################
################################################## WOORKS
# other strategy that works in that moment
custom_palette <- c("#7A69C5", "#c4941d")
library(microbiome)

ps_raref_phylum<-readRDS("ps_rarefied_GCAT_phylum.rds")

ps1.meta<-meta(ps_raref_phylum)

# create a list of pairwise comaprisons
agegroup <- levels(ps1.meta$AgeGroup) # get the variables

agegroup.pairs <- combn(seq_along(agegroup), 2, simplify = FALSE, FUN = function(i)agegroup[i])

print(agegroup.pairs)

# [[1]]
# [1] "43-53" "54-64"
# 
# [[2]]
# [1] "43-53" "65-73"
# 
# [[3]]
# [1] "54-64" "65-73"


alpha_phylum_shannon <- plot_richness(ps_raref_phylum, x = "AgeGroup", color = "Sex", measures = c("Shannon")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  agegroup.pairs) +
  facet_wrap(~ Sex, scales="free_y")+
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Phylum") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_phylum_shannon # FUNCIONA AMB EL QUE VULL, nomes li faltaria el color diferent per cada barra.

# No funciona amb el que vull,
# em separa per sex el facet però només em plota Chao1.

alpha_phylum_chao1 <- plot_richness(ps_raref_phylum, x = "AgeGroup", color = "Sex", measures = c( "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  agegroup.pairs) +
  facet_wrap(~Sex)+
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Phylum") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_phylum_chao1

# Em funciona i m'ho plota bé si ho faig per separat, calculem per una vegada shannon i per l'altra Chao1.

# Junt no me funciona


alpha_phylum_junt <- plot_richness(ps_raref_phylum, x = "AgeGroup", measures = c("Shannon","Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  agegroup.pairs) +
 # facet_wrap(~ Sex, scales="free_y")+
  geom_point(position = position_dodge(width = 0.75))+
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Phylum") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_phylum_junt  # NO EM FA LA LINIA DEL MIG SI TREC VARIABLE COLOR pero surt tot negre i no se quin sexxe em representa


alpha_phylum_junt <- plot_richness(ps_raref_phylum, x = "AgeGroup", color = "Sex", measures = c("Shannon","Chao1")) +
  geom_boxplot(position = position_dodge(width = 0.75), outlier.shape = NA) +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  agegroup.pairs) +
  # facet_wrap(~ Sex, scales="free_y")+
  geom_point(position = position_dodge(width = 0.75), size=2)+
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Phylum") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_phylum_junt  # no em diferencia entre sexes.... si faig color as.factor or factor()



# No me'n surto
plot_richness(ps_raref_phylum, x = "AgeGroup", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot(position = position_dodge(width = 0.75), outlier.shape = NA) + # Ensure consistent dodge position
  geom_point(position = position_dodge(width = 0.75), size = 2, outlier.shape=NA) 

#### Dona problemes i el desenvolupador phyloseq, va usar el ggplot clàssic i es va quedar així de tranquil:
# https://github.com/joey711/phyloseq/issues/584

# L'idea seria crear un ggplot normal i no dependre de la funció plot_richness:

# Retrieve alpha_diversity:

alfa_diversity_phylum<-estimate_richness(ps_raref_phylum, measures =c("Shannon", "Chao1") )

# el dataframe creat me modifica el nom de les mostres (em posa la X al davant) 
# pero he vist el head(colnames(otu_table(ps_raref_phylum)) i me concideixens els numeros. Per tant, puc fer un replacement.

noms_mostres_correcte<-colnames(otu_table(ps_raref_phylum))

rownames(alfa_diversity_phylum)<-noms_mostres_correcte

# Now is ok

#add metadata columns to alpha-diversity data frame 
metadata <- sample_data(object = ps_raref_phylum) %>% 
  data.frame(.) # convert to a data.frame

# check if all the rownames between metadata and alpha-diversity match to join them blindly
#prints nothing if they match; otherwise prints error
stopifnot( all( rownames(metadata) == rownames(alfa_diversity_phylum) ) )
# PASS CONTROL

# add metadata to alfa_diversity_phylum
metadata_phylum_large <- cbind(alfa_diversity_phylum, metadata)

# He de reformatar les meves dades:https://www.datacamp.com/tutorial/facets-ggplot-r?utm_source=google&utm_medium=paid_search&utm_campaignid=21057859163&utm_adgroupid=157296744697&utm_device=c&utm_keyword=&utm_matchtype=&utm_network=g&utm_adpostion=&utm_creative=692112538477&utm_targetid=dsa-2218886984060&utm_loc_interest_ms=&utm_loc_physical_ms=9198565&utm_content=&utm_campaign=230119_1-sea~dsa~tofu_2-b2c_3-es-lang-en_4-prc_5-na_6-na_7-le_8-pdsh-go_9-nb-e_10-na_11-na&gad_source=1&gclid=Cj0KCQjwq_G1BhCSARIsACc7Nxr-Jtsc0o8QX-IXNYctagqBlsJJCBgYNxfKIYWQhzNWOUelSRNZXz4aAmfoEALw_wcB
# A l'exemple les nostres dades a reformatejar a measure es diuen GDP_nom i GDP_PPP.

metadata_phylum_large2 <- tidyr::gather(metadata_phylum_large, key="measure", value="value", c("Chao1", "Shannon"))



plot_richness(ps_raref_phylum, x = "AgeGroup", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot(position = position_dodge(width = 0.75), outlier.shape = NA) + # Ensure consistent dodge position
  geom_point(position = position_dodge(width = 0.75), size = 2, outlier.shape=NA) 

ggplot(metadata_phylum_large2, aes(x=AgeGroup, y=value, fill=Sex))+
  geom_boxplot()+
  facet_wrap(~measure, scales="free_y") # free_y em permet usar els dos tipus d'escala diferent de l'eix y.
###########################################################################################################
###########################################################################################################
# Definitiu que ara si que funcionarà:
custom_palette <- c("Female"="#7A69C5","Male"= "#c4941d")

ggplot(metadata_phylum_large2, aes(x=AgeGroup, y=value, fill=Sex))+
  geom_boxplot()+
  facet_wrap(~measure, scales="free_y") # free_y em permet usar els dos tipus d'escala diferent de l'eix y.

ps1.meta<-meta(ps_raref_phylum)

# create a list of pairwise comaprisons
agegroup <- levels(ps1.meta$AgeGroup) # get the variables

agegroup.pairs <- combn(seq_along(agegroup), 2, simplify = FALSE, FUN = function(i)agegroup[i])

ggplot(metadata_phylum_large2, aes(x=AgeGroup, y=value, fill=Sex))+
  geom_boxplot()+
  facet_wrap(~measure, scales="free_y")+
stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  agegroup.pairs) +
   theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Phylum") + xlab(NULL) + 
  scale_fill_manual(values = custom_palette) + theme(legend.title=element_blank())


# Family
###################

###################
################################################## WOORKS








# other strategy that works in that moment
custom_palette <- c("#7A69C5", "#c4941d")
library(microbiome)

ps_raref_family<-readRDS("ps_rarefied_GCAT_family.rds")

ps1.meta<-meta(ps_raref_family)

# create a list of pairwise comaprisons
agegroup <- levels(ps1.meta$AgeGroup) # get the variables

alpha_family <- plot_richness(ps_raref_family, x = "AgeGroup", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  agegroup.pairs) +
  facet_wrap(~Sex)+
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Family") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_family # FUNCIONA AMB EL QUE VULL, nomes li faltaria el color diferent per cada barra.


# Altre metode que no acaba de funcionar:
ps_raref_family<-readRDS("ps_rarefied_GCAT_family.rds")


# Extract metadata from the phyloseq object
sample_data_df <- as.data.frame(sample_data(ps_raref_family))

# Add the combination variable
sample_data_df$Combination <- with(sample_data_df, paste(Sex, AgeGroup, sep = ":"))

# Remove rows with NA values
sample_data_df_clean <- na.omit(sample_data_df)

# Prune the samples with NA values
ps_clean <- prune_samples(sample_names(ps_raref_family) %in% rownames(sample_data_df_clean), ps_raref_family)


# Convert the cleaned sample data back to a phyloseq SampleData object
sample_data_ps <- sample_data(sample_data_df_clean)

# Update the phyloseq object with the new metadata
ps_family_updated <- merge_phyloseq(ps_clean, sample_data_ps)

#

any(is.na(sample_data_df_clean$Combination))
# FALSE.

# Calculate Shannon diversity and Chao1 index

alpha_family <- plot_richness(ps_family_updated, x = "Sex", color = "Combination", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons = comparisons, na.rm=TRUE) +
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Family") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_family



alpha_family <- plot_richness(ps_family_updated, x = "Sex", color = "Combination", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons = list(c("Male:43:53", "Female:43:53")), na.rm=TRUE) +
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Family") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())




# De moment no m'en surto de fer-ho amb les dues a la vegada:



######################################
#### GENUS
######################################


ps_raref_genus<-readRDS("ps_rarefied_GCAT_genus.rds")

custom_palette <- c("#7A69C5", "#c4941d")
library(microbiome)



ps1.meta<-meta(ps_raref_genus)

# create a list of pairwise comaprisons
agegroup <- levels(ps1.meta$AgeGroup) # get the variables

alpha_genus <- plot_richness(ps_raref_genus, x = "AgeGroup", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  agegroup.pairs) +
  facet_wrap(~Sex)+
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Genus") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())


alpha_genus


######################################
#### GENUS
######################################


ps_raref_genus<-readRDS("ps_rarefied_GCAT_genus.rds")

custom_palette <- c("#7A69C5", "#c4941d")
library(microbiome)



ps1.meta<-meta(ps_raref_genus)

# create a list of pairwise comaprisons
agegroup <- levels(ps1.meta$AgeGroup) # get the variables

alpha_genus <- plot_richness(ps_raref_genus, x = "AgeGroup", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  agegroup.pairs) +
  facet_wrap(~Sex)+
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Genus") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())

alpha_genus

######################################
#### SPECIE
######################################


ps_raref_specie<-readRDS("GCAT_phyloseqobject.rds")

custom_palette <- c("#7A69C5", "#c4941d")
library(microbiome)



ps1.meta<-meta(ps_raref_specie)

# create a list of pairwise comaprisons
agegroup <- levels(ps1.meta$AgeGroup) # get the variables
agegroup.pairs <- combn(seq_along(agegroup), 2, simplify = FALSE, FUN = function(i)agegroup[i])

alpha_specie <- plot_richness(ps_raref_specie, x = "AgeGroup", color = "Sex", measures = c("Shannon", "Chao1")) +
  geom_boxplot() +
  stat_compare_means(method = "wilcox.test", size = 2.5, comparisons =  agegroup.pairs) +
  # facet_wrap(~Sex)+
  theme(legend.position = "right",
        strip.text.x = element_text(),
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black")) +
  ylab("Specie") + xlab(NULL) + 
  scale_colour_manual(values = custom_palette) + theme(legend.title=element_blank())




taula_species<-as.data.frame(tax_table(ps_raref_specie))




