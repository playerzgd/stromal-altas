setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/velocity')
library(Seurat)
library(ggplot2)
library(scales)

pbmc <- readRDS('../stromal_filtered.rds')
table(pbmc$cell_type)

write.csv(Embeddings(pbmc,reduction = 'umap'),file = 'cell_embeddings.csv')
write.csv(Cells(pbmc),file = 'cellID_obs.csv',row.names = FALSE)
write.csv(pbmc@meta.data[,'seurat_clusters',drop=FALSE],file='cell_clusters.csv')
write.csv(pbmc@meta.data[,'cell_type',drop=FALSE],file='cell_celltype.csv')
write.csv(pbmc@meta.data[,'time',drop=FALSE],file='cell_time.csv')


