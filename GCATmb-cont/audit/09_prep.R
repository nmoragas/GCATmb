# Prepare inputs for the alternative-grouping analyses (scripts 10-12).
# - integer ConQuR-corrected counts (pre genome-length normalisation) for DMM
# - genus-level relative abundance with GTDB lineages for enterosignatures
src <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken/0.2_taxa_corrected_0.rds"
r <- readRDS("audit/out/02_core.rds")
x <- readRDS(src)                       # taxa x 1300 samples, integer counts
x <- x[, rownames(r$clr)]               # the 1292 analysed samples, same order
stopifnot(identical(colnames(x), rownames(r$clr)))

lin <- rownames(x)
sp  <- sub(".*\\|s__", "", lin)
# phyloseq names dropped GTDB genus suffixes (Alistipes_A_sp -> Alistipes_sp)
sp2 <- sub("^([A-Za-z0-9-]+?)_[A-Z]{1,2}_", "\\1_", sp)
sp2 <- sub("^([A-Za-z0-9-]+?)_[A-Z]{1,2}$", "\\1", sp2)
key <- colnames(r$clr)
m <- match(key, sp); m2 <- match(key, sp2); m[is.na(m)] <- m2[is.na(m)]
cat("filtered species matched to raw counts:", sum(!is.na(m)), "of", length(key), "\n")

cnt <- t(x[m[!is.na(m)], ])             # samples x matched species
colnames(cnt) <- key[!is.na(m)]
other <- colSums(x) - rowSums(cnt)      # everything else lumped
cnt <- cbind(cnt, Other = other)
storage.mode(cnt) <- "integer"
cat("median total counts per sample:", median(rowSums(cnt)),
    " share in 'Other':", round(median(other / rowSums(cnt)), 3), "\n")

# genus table with GTDB lineage strings for cvanmf (Bacteria;phylum;...;genus)
g <- sub("\\|s__.*", "", lin)
g <- gsub("[pcofg]__", "", g)
g <- paste0("Bacteria;", gsub("\\|", ";", g))
gen <- rowsum(as.matrix(x), g)
gen <- sweep(gen, 2, colSums(gen), "/")
dir.create(".tmp/alt", showWarnings = FALSE)
write.table(gen, ".tmp/alt/genus_relab.tsv", sep = "\t", quote = FALSE, col.names = NA)
cat("genera:", nrow(gen), "\n")

saveRDS(list(cnt = cnt, cl = r$cl, res = r$res, ids = rownames(r$clr)),
        "audit/out/09_inputs.rds")
