ps_gcat_specie<-readRDS("GCAT_phyloseqobject_1300.rds")

# reads totals per mostra es poden obtenir amb la funció sample_sums()

# summarize:
summarize_phyloseq(ps_gcat_specie)
## Min. number of reads = 896950.6941145"
## Total number of reads = 8400818254.84031"



dim(sample_data(ps_gcat_specie))

#taxa_sums(ps_gcat_specie)

# NUmero de reads per mostra
summary(sample_sums(ps_gcat_specie))
sort(taxa_sums(ps_gcat_specie), TRUE)


readsumsdf = data.frame(nreads = sort(taxa_sums(ps_gcat_specie), TRUE), sorted = 1:ntaxa(ps_gcat_specie), 
                        type = "species")

readsumsdf = rbind(readsumsdf, data.frame(nreads = sort(sample_sums(ps_gcat_specie), 
                                                        TRUE), sorted = 1:nsamples(ps_gcat_specie), type = "SampleID"))

title = "Total number of reads"
p = ggplot(readsumsdf, aes(x = sorted, y = nreads)) + geom_bar(stat = "identity")
p2<-p+ scale_y_log10() + facet_wrap(~type, 1, scales = "free")
p2

ggsave("GCAT_number_of_reads.jpeg", width = 8, height = 5.5, units = 'in', dpi = 300)


# Per especie - SampleID 
readsum_sp <- readsumsdf[readsumsdf$type == "species", ]

summary(readsum_sp$nreads)
# Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#  0     19371    136638   1859411    656849   419921743 

# Per mostra -  
readsum_sam <- readsumsdf[readsumsdf$type == "SampleID", ]

summary(readsum_sam$nreads)
# Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#  896951  5966455  6465485  6462168  7015278 10118737 


# mostra eliminada
readsum_sam[readsum_sam$nreads < 3000000,  ]

readsum_sam[rownames(readsum_sam) == "321140523",  ]
# 321140523 896950.7   1300 SampleID - la resta te > 2 millons
class(readsum_sam)
dim(readsum_sam)



# Crear el barplot per OTU

otu_table <- as.data.frame(otu_table(ps_gcat_specie))
nsam<-colSums(phyloseq::otu_table(ps_gcat_specie)>0)
ntax<-rowSums(phyloseq::otu_table(ps_gcat_specie)>0)

qplot(nsam,geom="histogram",bins = 15,main="Richness (OTUs per Sample)",xlab="OTUs",ylab="Samples")+theme_classic()
qplot(ntax,geom="histogram",bins = 15,main="Richness (OTUs per species)",xlab="OTUs",ylab="Species")+theme_classic()


pdf("./figs/OTU_per_sample.pdf",width=5,height=4)
ggplot()+aes(nsam)+geom_histogram(binwidth=20,fill="darkslateblue",col="white")+
  #scale_x_continuous(breaks=seq(0,500,100),lim=c(0,500))+
  theme_classic()+
  xlab("OTUs")+ylab("Samples")
dev.off()

class(nsam)
