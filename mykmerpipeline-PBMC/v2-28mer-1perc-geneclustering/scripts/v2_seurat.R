# ============================================================
# v2_seurat.R -- shared Seurat driver for the three v2 variant arms.
#
# Parameters are taken verbatim from the v1-28mer-1perc driver (02_seurat.R)
# so the v2 arms are directly comparable to it: min.cells=1, min.features=100,
# nCount_RNA <= 1.7e6, LogNormalize scale.factor 150000, vst nfeatures 20000,
# PCA dims 1:30, FindClusters resolution 0.2, FindMarkers logfc 0.25 only.pos.
# nfeatures is capped at the feature count, which binds for the gene and contig
# matrices because they have far fewer rows than the k-mer matrix.
#
# Env: V2_DIR V2_OUT V2_LABEL V2_STD_ANNOT [V2_NFEATURES] [V2_RES] [V2_THREADS]
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(ggplot2); library(future)
})

dir_in  <- Sys.getenv("V2_DIR")
dir_out <- Sys.getenv("V2_OUT")
label   <- Sys.getenv("V2_LABEL", "v2")
std_csv <- Sys.getenv("V2_STD_ANNOT")
res     <- as.numeric(Sys.getenv("V2_RES", "0.2"))
nthread <- as.integer(Sys.getenv("V2_THREADS", "8"))
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
cat("label =", label, "\nin  =", dir_in, "\nout =", dir_out, "\n")

mat   <- readMM(file.path(dir_in, "matrix.mtx"))
feats <- readLines(file.path(dir_in, "features.txt"))
bcs   <- readLines(file.path(dir_in, "cell_barcodes.txt"))
stopifnot(nrow(mat) == length(feats), ncol(mat) == length(bcs))
rownames(mat) <- feats; colnames(mat) <- bcs
cat("matrix:", nrow(mat), "features x", ncol(mat), "cells;", length(mat@x), "non-zeros\n")

sample <- CreateSeuratObject(counts = mat, project = label,
                             min.cells = 1, min.features = 100)
cat("after min.cells/min.features:", nrow(sample), "x", ncol(sample), "\n")

mito.features <- grep("^MT-", rownames(sample), value = TRUE)
if (length(mito.features) > 0) {
  sample[["percent.mito"]] <- Matrix::colSums(GetAssayData(sample, layer = "counts")[mito.features, , drop = FALSE]) /
    Matrix::colSums(GetAssayData(sample, layer = "counts"))
} else {
  sample[["percent.mito"]] <- NA_real_
}
qc <- c("nFeature_RNA", "nCount_RNA")
if (!all(is.na(sample$percent.mito))) qc <- c(qc, "percent.mito")

VlnPlot(sample, features = qc, group.by = "orig.ident", ncol = length(qc), pt.size = 0.4)
ggsave(file.path(dir_out, "quality_by_origin.pdf"), width = 6 * length(qc), height = 6)

sample <- subset(sample, subset = nCount_RNA <= 1.7e6)
sample <- NormalizeData(sample, normalization.method = "LogNormalize", scale.factor = 150000)
nfeat <- as.integer(Sys.getenv("V2_NFEATURES", as.character(min(20000, nrow(sample)))))
nfeat <- min(nfeat, nrow(sample))
cat("nfeatures =", nfeat, "of", nrow(sample), "\n")
sample <- FindVariableFeatures(sample, selection.method = "vst", nfeatures = nfeat)
sample <- ScaleData(sample)
gc()

sample <- RunPCA(sample, verbose = FALSE)
ElbowPlot(sample, ndims = 50)
ggsave(file.path(dir_out, "elbow.pdf"), width = 6, height = 5)

set.seed(7)
dims_use <- 1:30
sample <- RunUMAP(sample, reduction = "pca", dims = dims_use, verbose = FALSE)
sample <- FindNeighbors(sample, reduction = "pca", dims = dims_use, verbose = FALSE)
sample <- FindClusters(sample, resolution = res, verbose = FALSE)
cat("clusters:", nlevels(sample$seurat_clusters), "\n")
print(table(sample$seurat_clusters))

# standard-pipeline labels, joined on barcode
# The standard arm's annotation carries "-1"-suffixed barcodes while the k-mer
# matrices use bare 16-mers, so both sides are normalised before the join and
# the match rate is asserted -- an unnormalised join silently yields all NA.
if (nzchar(std_csv) && file.exists(std_csv)) {
  annot <- read.csv(std_csv, stringsAsFactors = FALSE)
  norm <- function(x) sub("-.*$", "", x)
  annot$key <- norm(annot$Barcode)
  annot <- annot[!duplicated(annot$key), ]
  rownames(annot) <- annot$key
  key <- norm(colnames(sample))
  hit <- sum(key %in% rownames(annot))
  cat("standard-pipeline annotation: matched", hit, "of", length(key),
      "barcodes (", round(100 * hit / length(key), 1), "% )\n")
  if (hit < 0.5 * length(key))
    stop("barcode join against ", std_csv, " matched only ", hit, " of ", length(key))
  sample$CellType        <- annot[key, "CellType"]
  sample$GeneralCellType <- annot[key, "GeneralCellType"]
}

sv <- function(p, f, w = 7, h = 6) {
  ggsave(file.path(dir_out, paste0(f, ".pdf")), p, width = w, height = h)
  ggsave(file.path(dir_out, paste0(f, ".png")), p, width = w, height = h, dpi = 200)
}
set.seed(7)
sv(DimPlot(sample, label = TRUE, reduction = "umap", pt.size = 0.1,
           shuffle = TRUE, raster = FALSE) + ggtitle(paste0(label, " - clusters")),
   "umap_cluster")
sv(DimPlot(sample, reduction = "umap", group.by = "orig.ident", pt.size = 0.1,
           shuffle = TRUE, raster = FALSE) + labs(title = NULL), "umap_origin")
if ("CellType" %in% colnames(sample[[]])) {
  sv(DimPlot(sample, reduction = "umap", group.by = "CellType", label = TRUE,
             pt.size = 0.1, shuffle = TRUE, raster = FALSE) +
       ggtitle(paste0(label, " - standard-pipeline CellType")), "umap_CellType", 9, 6)
  sv(DimPlot(sample, reduction = "umap", group.by = "GeneralCellType", label = TRUE,
             pt.size = 0.1, shuffle = TRUE, raster = FALSE) +
       ggtitle(paste0(label, " - standard-pipeline GeneralCellType")),
     "umap_GeneralCellType", 8, 6)
}
VlnPlot(sample, features = qc, ncol = length(qc), pt.size = 0)
ggsave(file.path(dir_out, "quality_by_cluster.pdf"),
       width = 6 * length(qc), height = 6, limitsize = FALSE)

emb <- as.data.frame(Embeddings(sample, "umap"))
colnames(emb) <- c("UMAP_1", "UMAP_2")
out <- data.frame(Barcode = colnames(sample), cluster = as.character(sample$seurat_clusters),
                  emb, row.names = NULL)
if ("CellType" %in% colnames(sample[[]])) {
  out$CellType <- sample$CellType; out$GeneralCellType <- sample$GeneralCellType
}
write.csv(out, file.path(dir_out, "clusters.csv"), row.names = FALSE)
write.csv(as.data.frame(table(cluster = sample$seurat_clusters)),
          file.path(dir_out, "cells_per_cluster.csv"), row.names = FALSE)

plan(strategy = "multicore", workers = nthread)
options(future.globals.maxSize = 6.4e10)
all_markers <- list()
for (cl in levels(sample$seurat_clusters)) {
  message("markers for cluster ", cl)
  m <- FindMarkers(sample, ident.1 = cl, only.pos = TRUE, logfc.threshold = 0.25)
  if (nrow(m) == 0) next
  m$feature <- rownames(m); m$cluster <- cl
  all_markers[[cl]] <- m
}
if (length(all_markers)) {
  mk <- bind_rows(all_markers)
  write.csv(mk, file.path(dir_out, "cluster_markers.csv"), row.names = FALSE)
  top <- mk %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>%
    slice_max(avg_log2FC, n = 20, with_ties = FALSE)
  write.csv(top, file.path(dir_out, "top_markers_per_cluster.csv"), row.names = FALSE)
  g <- unique(as.character((mk %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>%
                              slice_max(avg_log2FC, n = 3, with_ties = FALSE))$feature))
  if (length(g) > 1) {
    DotPlot(sample, features = rev(g), cols = c("grey90", "red")) +
      coord_flip() + labs(x = NULL, y = NULL)
    ggsave(file.path(dir_out, "dotplot_cluster_markers.pdf"),
           width = 10, height = max(6, 0.25 * length(g)), limitsize = FALSE)
  }
}
saveRDS(sample, file.path(dir_out, "sample_seurat4.rds"))
cat("V2_SEURAT_DONE\n")
