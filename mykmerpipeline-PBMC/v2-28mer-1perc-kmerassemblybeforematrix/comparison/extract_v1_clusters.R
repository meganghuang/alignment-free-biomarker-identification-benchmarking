# Extract per-barcode cluster assignments from the v1-28mer-1perc Seurat object.
suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(trailingOnly = TRUE)
s <- readRDS(args[1])
df <- data.frame(Barcode = colnames(s), cluster = as.character(s$seurat_clusters))
write.csv(df, args[2], row.names = FALSE)
cat("wrote", nrow(df), "barcodes,", length(unique(df$cluster)), "clusters\n")
