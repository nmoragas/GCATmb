suppressMessages(library(phyloseq))
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/6_clusters/"
ps <- readRDS(paste0(P,"phylo_cluster.rds")); sp <- as.character(tax_table(ps)[,"Species"])
cat("n MN lines:", length(readLines(paste0(P,"MN_species.txt"))), " MH:", length(readLines(paste0(P,"MH_species.txt"))), "\n")
pat <- c("symbiosum","nexil","producta","variabile","australis","mitis","oralis","pneumoniae","ph8","Sutterella_wads","senegalensis","catenulatum","angulatum","adolescentis","hathewayi","gnavus","infantis","sanguinis","salivarius","parvul","asparag","bolteae","citroniae","clostridioform","ramosum","moorei","plautii","lenta","dentium","colihominis","nucleatum","morbillorum","Gemella","adiacens","filiformis","pneumoniae","stomatis","anginosus","gordonii","vestibularis","atypica","Saccharibacteria|TM7")
for (p in pat) { h <- grep(p, sp, value=TRUE); cat(p, ":", paste(h, collapse=", "), "\n") }
g <- readRDS(paste0(P,"GMHI_score_inGCAT.rds")); print(summary(g$GMHI))
