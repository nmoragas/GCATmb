ps_gcat_specie<-readRDS("GCAT_phyloseqobject.rds")

taxa_sums(ps_gcat_specie)

sort(taxa_sums(ps_gcat_specie), TRUE)


readsumsdf = data.frame(nreads = sort(taxa_sums(ps_gcat_specie), TRUE), sorted = 1:ntaxa(ps_gcat_specie), 
                        type = "species")

readsumsdf = rbind(readsumsdf, data.frame(nreads = sort(sample_sums(ps_gcat_specie), 
                                                        TRUE), sorted = 1:nsamples(ps_gcat_specie), type = "SampleID"))

title = "Total number of reads"
p = ggplot(readsumsdf, aes(x = sorted, y = nreads)) + geom_bar(stat = "identity")
p2<-p+ scale_y_log10() + facet_wrap(~type, 1, scales = "free")

ggsave("GCAT_number_of_reads.jpeg", width = 8, height = 5.5, units = 'in', dpi = 300)
