#------------------------------------------------#
#                                                #
#           ALPHA DIVERSITY                      # 
#                                                #
#------------------------------------------------#

setwd("/mnt/hydra/ubs/shared/users/DavidBars/GCAT_metadata_inicial/phyloseq")



##########
# BY SEX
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



##########
# BY AGE group
##########

# Mirar raref.R s'ha intentat coses però al final no ho he pogut plotar amb la funció plot richness perquè em passava el que es
# comenta a https://github.com/joey711/phyloseq/issues/584 però que lo de position_dodge() a mi no m'ha funcionat.



#### PHYLUM

ps_raref_phylum<-readRDS("ps_rarefied_GCAT_phylum.rds")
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


# Define the comparisons to perform Wilcoxon-test:

ps1.meta<-meta(ps_raref_phylum)

# create a list of pairwise comaprisons
agegroup <- levels(ps1.meta$AgeGroup) # get the variables

agegroup.pairs <- combn(seq_along(agegroup), 2, simplify = FALSE, FUN = function(i)agegroup[i])
custom_palette <- c("Female"="#7A69C5","Male"= "#c4941d")


age_phylum<-ggplot(metadata_phylum_large2, aes(x=AgeGroup, y=value, fill=Sex))+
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

age_phylum




#### FAMILY

ps_raref_family<-readRDS("ps_rarefied_GCAT_family.rds")
# Retrieve alpha_diversity:

alfa_diversity_family<-estimate_richness(ps_raref_family, measures =c("Shannon", "Chao1") )

# el dataframe creat me modifica el nom de les mostres (em posa la X al davant) 
# pero he vist el head(colnames(otu_table(ps_raref_phylum)) i me concideixens els numeros. Per tant, puc fer un replacement.

noms_mostres_correcte<-colnames(otu_table(ps_raref_family))

rownames(alfa_diversity_family)<-noms_mostres_correcte

# Now is ok

#add metadata columns to alpha-diversity data frame 
metadata <- sample_data(object = ps_raref_family) %>% 
  data.frame(.) # convert to a data.frame

# check if all the rownames between metadata and alpha-diversity match to join them blindly
#prints nothing if they match; otherwise prints error
stopifnot( all( rownames(metadata) == rownames(alfa_diversity_family) ) )
# PASS CONTROL

# add metadata to alfa_diversity_phylum
metadata_family_large <- cbind(alfa_diversity_family, metadata)

# He de reformatar les meves dades:https://www.datacamp.com/tutorial/facets-ggplot-r?utm_source=google&utm_medium=paid_search&utm_campaignid=21057859163&utm_adgroupid=157296744697&utm_device=c&utm_keyword=&utm_matchtype=&utm_network=g&utm_adpostion=&utm_creative=692112538477&utm_targetid=dsa-2218886984060&utm_loc_interest_ms=&utm_loc_physical_ms=9198565&utm_content=&utm_campaign=230119_1-sea~dsa~tofu_2-b2c_3-es-lang-en_4-prc_5-na_6-na_7-le_8-pdsh-go_9-nb-e_10-na_11-na&gad_source=1&gclid=Cj0KCQjwq_G1BhCSARIsACc7Nxr-Jtsc0o8QX-IXNYctagqBlsJJCBgYNxfKIYWQhzNWOUelSRNZXz4aAmfoEALw_wcB
# A l'exemple les nostres dades a reformatejar a measure es diuen GDP_nom i GDP_PPP.

metadata_family_large2 <- tidyr::gather(metadata_family_large, key="measure", value="value", c("Chao1", "Shannon"))




age_family<-ggplot(metadata_family_large2, aes(x=AgeGroup, y=value, fill=Sex))+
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
  ylab("Family") + xlab(NULL) + 
  scale_fill_manual(values = custom_palette) + theme(legend.title=element_blank())

age_family




#### GENUS

ps_raref_genus<-readRDS("ps_rarefied_GCAT_genus.rds")
# Retrieve alpha_diversity:

alfa_diversity_genus<-estimate_richness(ps_raref_genus, measures =c("Shannon", "Chao1") )

# el dataframe creat me modifica el nom de les mostres (em posa la X al davant) 
# pero he vist el head(colnames(otu_table(ps_raref_phylum)) i me concideixens els numeros. Per tant, puc fer un replacement.

noms_mostres_correcte<-colnames(otu_table(ps_raref_genus))

rownames(alfa_diversity_genus)<-noms_mostres_correcte

# Now is ok

#add metadata columns to alpha-diversity data frame 
metadata <- sample_data(object = ps_raref_genus) %>% 
  data.frame(.) # convert to a data.frame

# check if all the rownames between metadata and alpha-diversity match to join them blindly
#prints nothing if they match; otherwise prints error
stopifnot( all( rownames(metadata) == rownames(alfa_diversity_genus) ) )
# PASS CONTROL

# add metadata to alfa_diversity_phylum
metadata_genus_large <- cbind(alfa_diversity_genus, metadata)

# He de reformatar les meves dades:https://www.datacamp.com/tutorial/facets-ggplot-r?utm_source=google&utm_medium=paid_search&utm_campaignid=21057859163&utm_adgroupid=157296744697&utm_device=c&utm_keyword=&utm_matchtype=&utm_network=g&utm_adpostion=&utm_creative=692112538477&utm_targetid=dsa-2218886984060&utm_loc_interest_ms=&utm_loc_physical_ms=9198565&utm_content=&utm_campaign=230119_1-sea~dsa~tofu_2-b2c_3-es-lang-en_4-prc_5-na_6-na_7-le_8-pdsh-go_9-nb-e_10-na_11-na&gad_source=1&gclid=Cj0KCQjwq_G1BhCSARIsACc7Nxr-Jtsc0o8QX-IXNYctagqBlsJJCBgYNxfKIYWQhzNWOUelSRNZXz4aAmfoEALw_wcB
# A l'exemple les nostres dades a reformatejar a measure es diuen GDP_nom i GDP_PPP.

metadata_genus_large2 <- tidyr::gather(metadata_genus_large, key="measure", value="value", c("Chao1", "Shannon"))




age_genus<-ggplot(metadata_genus_large2, aes(x=AgeGroup, y=value, fill=Sex))+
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
  ylab("Genus") + xlab(NULL) + 
  scale_fill_manual(values = custom_palette) + theme(legend.title=element_blank())

age_genus



#### SPECIES

ps_raref_specie<-readRDS("ps_rarefied_GCAT_specie.rds")
# Retrieve alpha_diversity:

alfa_diversity_specie<-estimate_richness(ps_raref_specie, measures =c("Shannon", "Chao1") )

# el dataframe creat me modifica el nom de les mostres (em posa la X al davant) 
# pero he vist el head(colnames(otu_table(ps_raref_phylum)) i me concideixens els numeros. Per tant, puc fer un replacement.

noms_mostres_correcte<-colnames(otu_table(ps_raref_specie))

rownames(alfa_diversity_specie)<-noms_mostres_correcte

# Now is ok

#add metadata columns to alpha-diversity data frame 
metadata <- sample_data(object = ps_raref_specie) %>% 
  data.frame(.) # convert to a data.frame

# check if all the rownames between metadata and alpha-diversity match to join them blindly
#prints nothing if they match; otherwise prints error
stopifnot( all( rownames(metadata) == rownames(alfa_diversity_specie) ) )
# PASS CONTROL

# add metadata to alfa_diversity_phylum
metadata_specie_large <- cbind(alfa_diversity_specie, metadata)

# He de reformatar les meves dades:https://www.datacamp.com/tutorial/facets-ggplot-r?utm_source=google&utm_medium=paid_search&utm_campaignid=21057859163&utm_adgroupid=157296744697&utm_device=c&utm_keyword=&utm_matchtype=&utm_network=g&utm_adpostion=&utm_creative=692112538477&utm_targetid=dsa-2218886984060&utm_loc_interest_ms=&utm_loc_physical_ms=9198565&utm_content=&utm_campaign=230119_1-sea~dsa~tofu_2-b2c_3-es-lang-en_4-prc_5-na_6-na_7-le_8-pdsh-go_9-nb-e_10-na_11-na&gad_source=1&gclid=Cj0KCQjwq_G1BhCSARIsACc7Nxr-Jtsc0o8QX-IXNYctagqBlsJJCBgYNxfKIYWQhzNWOUelSRNZXz4aAmfoEALw_wcB
# A l'exemple les nostres dades a reformatejar a measure es diuen GDP_nom i GDP_PPP.

metadata_specie_large2 <- tidyr::gather(metadata_specie_large, key="measure", value="value", c("Chao1", "Shannon"))




age_specie<-ggplot(metadata_specie_large2, aes(x=AgeGroup, y=value, fill=Sex))+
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
  ylab("Species") + xlab(NULL) + 
  scale_fill_manual(values = custom_palette) + theme(legend.title=element_blank())

age_specie


library(cowplot)

alfa_plot_agegroup<-plot_grid(age_phylum,age_family,age_genus,age_specie, labels = "auto", ncol=2)
alfa_plot_agegroup

save_plot("alfa_diversityplots_byage.jpeg", alfa_plot_agegroup, base_height = 8, base_width = 15, base_aspect_ratio = 0.8, bg="white")

