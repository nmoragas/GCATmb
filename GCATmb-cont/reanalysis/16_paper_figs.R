# Copies exploration figures selected for the manuscript into paper-v8/figures under their paper names (Fig 6 is written by 14_functional_axes.R).
e <- "paper-v8/figures/explore"; f <- "paper-v8/figures"
map <- c(V8_fermentation_gas.png = "Fig5_fermentation_gas.png", V4c_host_numeric_along_gradients.png = "FigS3_host_numeric_along_gradients.png",
         V4d_host_binary_along_gradients.png = "FigS4_host_binary_along_gradients.png", V6a_RDA_triplots.png = "FigS5_RDA.png",
         V7_function_markers.png = "FigS6_function_markers.png", V4e_functional_axes_along_gradients.png = "FigS7_functional_axes_along_gradients.png")
stopifnot(all(file.copy(file.path(e, names(map)), file.path(f, map), overwrite = TRUE)))
cat("copied", length(map), "figures\n")
# supplementary tables for the applied/functional interpretation
t <- "paper-v8/tables"
write.csv(read.csv("reanalysis/out/15_H_modelC.csv"), file.path(t, "TableS13_H_score_modelC.csv"), row.names = FALSE)
fm <- rbind(cbind(set = "health-relevant functions", read.csv("reanalysis/out/13_function_markers.csv")),
            cbind(set = "fermentation and gas", read.csv("reanalysis/out/13_fermentation_gas.csv")))
write.csv(fm, file.path(t, "TableS14_marker_genes_G1-G3_H.csv"), row.names = FALSE)
fa <- readRDS("reanalysis/out/14_functional_axes.rds")
write.csv(read.csv("reanalysis/out/14_fa_loadings.csv"), file.path(t, "TableS15a_functional_axes_loadings.csv"), row.names = FALSE)
write.csv(fa$assoc, file.path(t, "TableS15b_functional_axes_host_factors.csv"), row.names = FALSE)
cat("tables written\n")
