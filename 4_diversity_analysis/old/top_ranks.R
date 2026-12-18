setwd("/mnt/hydra/ubs/shared/users/DavidBars/GCAT_metadata_inicial/phyloseq")
library(dplyr)
library(phyloseq)
library(microViz)
library(ggplot2)

#Phylum

ps_phylum<-readRDS("ps_gcat_phylum.rds")

customPal_16S <- ps_phylum %>%  tax_fix(unknowns = c("Not_defined")) %>% tax_palette(rank = "Phylum", pal = "brewerPlus", n = 5, add = c(Other = "#eeeeee"))
tax_palette_plot(customPal_16S)

customPal_16S <- customPal_16S[c(1:14, 21)]

customPal_16S[1:1] <- c("mediumorchid4")



## For GCAT data
p_ordre_mostres <- ps_phylum  %>% tax_fix(unknowns = c("Not_defined")) %>%
  tax_transform("compositional") %>% # No usaria el rarefied, simplement TSS
  comp_barplot(
    tax_level = "Phylum", sample_order = "asis", n_taxa = 5, other_name = "Other", 
    taxon_renamer = function(x) stringr::str_remove(x, " [ae]t rel."),
    palette = customPal_16S,
    merge_other = FALSE, bar_outline_colour = "#bcbcbc",
    # sample_order = t(unique(p$data[,'Sample']))
  ) +
  coord_flip()  +
  labs(y = 'Relative abundance', x = 'Samples', title = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 14), 
        plot.title = element_text(size = 21, hjust = 0.5, face = 'bold'), legend.text = element_text(size = 12, hjust = 0), axis.title = element_text(size=14), 
        legend.title = element_text(size = 15))

p_ordre_mostres # Print the plot


ggsave(plot = p_ordre_mostres, filename = "ordre_mostres_phylum.jpeg", width =15 , height =20 ,  units="cm")

p2<-ps_phylum %>%
  tax_agg("Phylum") %>%
  tax_transform("compositional") %>%
  ps_arrange(desc(Bacillota), .target = "otu_table") %>%
  comp_barplot(tax_level = "Phylum", sample_order = "asis", 
               n_taxa = 5, other_name = "Other", 
               taxon_renamer = function(x) stringr::str_remove(x, " [ae]t rel."),
               palette = customPal_16S,
               merge_other = FALSE, bar_outline_colour = "#bcbcbc") +
  coord_flip() +
  labs(y = 'Relative abundance', x = 'Samples', title = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 14), 
        plot.title = element_text(size = 21, hjust = 0.5, face = 'bold'), legend.text = element_text(size = 12, hjust = 0), axis.title = element_text(size=14), 
        legend.title = element_text(size = 15))
p2


ggsave(plot = p2, filename = "Bacillota_phylum.jpeg", width =15 , height =20 ,  units="cm")

p3<-ps_phylum %>%
  tax_agg("Phylum") %>%
  tax_transform("compositional") %>%
  ps_arrange(desc(Bacillota), .target = "otu_table") %>%
  comp_barplot(tax_level = "Phylum", sample_order = "asis", 
               n_taxa = 5, other_name = "Other", 
               taxon_renamer = function(x) stringr::str_remove(x, " [ae]t rel."),
               palette = customPal_16S,
               merge_other = FALSE, bar_outline_colour = "#bcbcbc") +
  facet_wrap(~ AgeGroup, scales = "fixed")+
  coord_flip() +
  labs(y = 'Relative abundance', x = 'Samples', title = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 14), 
        plot.title = element_text(size = 21, hjust = 0.5, face = 'bold'), legend.text = element_text(size = 12, hjust = 0), axis.title = element_text(size=14), 
        legend.title = element_text(size = 15))
p3

# No s'altera el % de Bacillota amb l'edat, tenim patró semblant, amb p3 ho hem vist.
#https://link.springer.com/article/10.1186/s12866-020-01903-7. Calcular la ratio..coses a mirar



##########################################################################################################################
##########################################################################################################################


# Family


ps_family<-readRDS("ps_gcat_family.rds")

customPal_16S <- ps_family %>%  tax_fix(unknowns = c("Not_defined")) %>% tax_palette(rank = "Family", pal = "brewerPlus", n = 10, add = c(Other = "#eeeeee"))
tax_palette_plot(customPal_16S)

customPal_16S <- customPal_16S[c(1:14, 21)]

customPal_16S[1:1] <- c("mediumorchid4")



p_ordre_mostres <- ps_family  %>% tax_fix(unknowns = c("Not_defined")) %>%
  tax_transform("compositional") %>% # No usaria el rarefied, simplement TSS
  comp_barplot(
    tax_level = "Family", sample_order = "asis", n_taxa = 10, other_name = "Other", 
    taxon_renamer = function(x) stringr::str_remove(x, " [ae]t rel."),
    palette = customPal_16S,
    merge_other = FALSE, bar_outline_colour = "#bcbcbc",
    # sample_order = t(unique(p$data[,'Sample']))
  ) +
  coord_flip()  +
  labs(y = 'Relative abundance', x = 'Samples', title = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 14), 
        plot.title = element_text(size = 21, hjust = 0.5, face = 'bold'), legend.text = element_text(size = 12, hjust = 0), axis.title = element_text(size=14), 
        legend.title = element_text(size = 15))

p_ordre_mostres # Print the plot


ggsave(plot = p_ordre_mostres, filename = "ordre_mostres_family_10.jpeg", width =15 , height =20 ,  units="cm")


p2<-ps_family%>%
  tax_fix(unknowns = c("Not_defined", "NA")) %>% # Seguir aquest ordre del tax_fix per solucionar problema
  tax_agg("Family")%>%
  ps_arrange(desc(Lachnospiraceae), .target = "otu_table") %>%
  comp_barplot(tax_level = "Family", sample_order = "asis", 
               n_taxa = 10, other_name = "Other", 
               taxon_renamer = function(x) stringr::str_remove(x, " [ae]t rel."),
               palette = customPal_16S,
               merge_other = FALSE, bar_outline_colour = "#bcbcbc") +
  coord_flip() +
  labs(y = 'Relative abundance', x = 'Samples', title = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 14), 
        plot.title = element_text(size = 21, hjust = 0.5, face = 'bold'), legend.text = element_text(size = 12, hjust = 0), axis.title = element_text(size=14), 
        legend.title = element_text(size = 15))
p2


ggsave(plot = p2, filename = "Lachnospiraceae_family.jpeg", width =15 , height =20 ,  units="cm")


####################################################################################################
# GENUS


ps_genus<-readRDS("ps_gcat_genus.rds")

customPal_16S <- ps_genus %>%  tax_fix(unknowns = c("Not_defined")) %>% tax_palette(rank = "Genus", pal = "brewerPlus", n = 10, add = c(Other = "#eeeeee"))
tax_palette_plot(customPal_16S)

customPal_16S <- customPal_16S[c(1:14, 21)]

customPal_16S[1:1] <- c("mediumorchid4")



p_ordre_mostres <- ps_genus  %>% tax_fix(unknowns = c("Not_defined","NA")) %>%
  tax_transform("compositional") %>% # No usaria el rarefied, simplement TSS
  comp_barplot(
    tax_level = "Genus", sample_order = "asis", n_taxa = 10, other_name = "Other", 
    taxon_renamer = function(x) stringr::str_remove(x, " [ae]t rel."),
    palette = customPal_16S,
    merge_other = FALSE, bar_outline_colour = "#bcbcbc",
    # sample_order = t(unique(p$data[,'Sample']))
  ) +
  coord_flip()  +
  labs(y = 'Relative abundance', x = 'Samples', title = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 14), 
        plot.title = element_text(size = 21, hjust = 0.5, face = 'bold'), legend.text = element_text(size = 12, hjust = 0), axis.title = element_text(size=14), 
        legend.title = element_text(size = 15))

p_ordre_mostres # Print the plot


ggsave(plot = p_ordre_mostres, filename = "ordre_mostres_genus_10.jpeg", width =15 , height =20 ,  units="cm")


p2<-ps_genus%>%
  tax_fix(unknowns = c("Not_defined", "NA")) %>% # Seguir aquest ordre del tax_fix per solucionar problema
  tax_agg("Genus")%>%
  ps_arrange(desc(Prevotella), .target = "otu_table") %>%
  comp_barplot(tax_level = "Genus", sample_order = "asis", 
               n_taxa = 10, other_name = "Other", 
               taxon_renamer = function(x) stringr::str_remove(x, " [ae]t rel."),
               palette = customPal_16S,
               merge_other = FALSE, bar_outline_colour = "#bcbcbc") +
  coord_flip() +
  labs(y = 'Relative abundance', x = 'Samples', title = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 14), 
        plot.title = element_text(size = 21, hjust = 0.5, face = 'bold'), legend.text = element_text(size = 12, hjust = 0), axis.title = element_text(size=14), 
        legend.title = element_text(size = 15))
p2


ggsave(plot = p2, filename = "Prevotella_genus.jpeg", width =15 , height =20 ,  units="cm")





####################################################################################################
# SPECIES


ps_specie<-readRDS("GCAT_phyloseqobject.rds")

customPal_16S <- ps_specie %>%  tax_fix(unknowns = c("Not_defined")) %>% tax_palette(rank = "Species", pal = "brewerPlus", n = 10, add = c(Other = "#eeeeee"))
tax_palette_plot(customPal_16S)

customPal_16S <- customPal_16S[c(1:14, 21)]

customPal_16S[1:1] <- c("mediumorchid4")



p_ordre_mostres <- ps_specie  %>% tax_fix(unknowns = c("Not_defined","NA")) %>%
  tax_transform("compositional") %>% # No usaria el rarefied, simplement TSS
  comp_barplot(
    tax_level = "Species", sample_order = "asis", n_taxa = 10, other_name = "Other", 
    taxon_renamer = function(x) gsub("_"," ",x),
    palette = customPal_16S,
    merge_other = FALSE, bar_outline_colour = "#bcbcbc",
    # sample_order = t(unique(p$data[,'Sample']))
  ) +
  coord_flip()  +
  labs(y = 'Relative abundance', x = 'Samples', title = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 14), 
        plot.title = element_text(size = 21, hjust = 0.5, face = 'bold'), legend.text = element_text(size = 12, hjust = 0), axis.title = element_text(size=14), 
        legend.title = element_text(size = 15))

p_ordre_mostres # Print the plot


ggsave(plot = p_ordre_mostres, filename = "ordre_mostres_species_10.jpeg", width =15 , height =20 ,  units="cm")

# Em surt un error i no puc aquesta última.

p2<-ps_specie%>%
  tax_fix(unknowns = c("Not_defined", "NA")) %>% # Seguir aquest ordre del tax_fix per solucionar problema
  tax_agg("Species")%>%
  ps_arrange(desc(Faecalibacterium_prausnitzii), .target = "otu_table") %>%
  comp_barplot(tax_level = "Species", sample_order = "asis", 
               n_taxa = 10, other_name = "Other", 
               # taxon_renamer = function(x) gsub("_"," ",x),
               palette = customPal_16S,
               merge_other = FALSE, bar_outline_colour = "#bcbcbc") +
  coord_flip() +
  labs(y = 'Relative abundance', x = 'Samples', title = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 14), 
        plot.title = element_text(size = 21, hjust = 0.5, face = 'bold'), legend.text = element_text(size = 12, hjust = 0), axis.title = element_text(size=14), 
        legend.title = element_text(size = 15))
p2


ggsave(plot = p2, filename = "Fprausnitzi_specie.jpeg", width =15 , height =20 ,  units="cm")

