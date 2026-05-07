setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/')
library(Seurat)

cell1 <- readRDS('./0dpa.rds')
cell2 <- readRDS('./7dpa.rds')
cell3 <- readRDS('./14dpa.rds')
cell4 <- readRDS('./21dpa.rds')

cell <- merge(cell1,cell2)
cell <- merge(cell,cell3)
cell <- merge(cell,cell4)

cell
table(cell$sample)

cell$time <- NA
cell$time[cell$sample %in% c('0dpa_1','0dpa_2')] <- '0dpa'
cell$time[cell$sample %in% c('7dpa_1','7dpa_2','7dpa_3')] <- '7dpa'
cell$time[cell$sample %in% c('14dpa_1','14dpa_2','14dpa_3')] <- '14dpa'
cell$time[cell$sample %in% c('21dpa_1','21dpa_2','21dpa_3')] <- '21dpa'


####harmony
cell <- NormalizeData(cell,normalization.method = "LogNormalize",scale.factor = 10000)
cell <- FindVariableFeatures(cell,selection.method = "vst",nfeatures = 2000)
cell <- ScaleData(cell,features = rownames(cell))
cell <- RunPCA(cell,npcs = 30,verbose = FALSE,features = VariableFeatures(cell))

library(harmony)
cell <- RunHarmony(cell,reduction='pca',group.by.vars='sample',reduction.save='harmony')
cell <- RunUMAP(cell,reduction='harmony',dims = 1:20,reduction.name='umap')
cell <- FindNeighbors(cell,reduction='harmony',dims = 1:20)
cell <- FindClusters(cell,resolution = 0.4)

DimPlot(cell,reduction = "umap",group.by = "sample",label = T,raster=FALSE)+NoLegend()
DimPlot(cell,reduction = "umap",group.by = "seurat_clusters",label = T,raster=FALSE)+NoLegend()

DimPlot(cell,reduction = 'umap',label = T)
FeaturePlot(cell,features =c('Cdh5','Dcn'),raster=FALSE,blend = TRUE)
VlnPlot(cell,features =c('Mki67'),group.by = 'seurat_clusters')

markers <- FindAllMarkers(cell,only.pos = T,min.pct = 0.25,logfc.threshold = 0.25)
write.csv(markers,'all_markers.csv',row.names =TRUE)

stromal <- subset(cell,subset=seurat_clusters %in% c('1','2','5','10','12','13','18'))

######################stromal
stromal
####harmony
stromal <- NormalizeData(stromal,normalization.method = "LogNormalize",scale.factor = 10000)
stromal <- FindVariableFeatures(stromal,selection.method = "vst",nfeatures = 2000)
stromal <- ScaleData(stromal,features = rownames(stromal))
stromal <- RunPCA(stromal,npcs = 30,verbose = FALSE,features = VariableFeatures(stromal))

library(harmony)
stromal <- RunHarmony(stromal,reduction='pca',group.by.vars='sample',reduction.save='harmony')
stromal <- RunUMAP(stromal,reduction='harmony',dims = 1:30,reduction.name='umap')
stromal <- FindNeighbors(stromal,reduction='harmony',dims = 1:30)
stromal <- FindClusters(stromal,resolution = 0.4)

DimPlot(stromal,reduction = "umap",group.by = "seurat_clusters",label = T)
DimPlot(stromal,reduction = "umap",group.by = "sample")


FeaturePlot(stromal,features =c('Cdh5','Dcn','Rgs5'))

markers <- FindAllMarkers(stromal,only.pos = T,min.pct = 0.25,logfc.threshold = 0.25)
write.csv(markers,'stromal_markers.csv',row.names =TRUE)

stromal_filtered <- subset(stromal,subset=seurat_clusters %in% c('0','1','2','3','4','5','6',
                                                                 '7','8','9','10','13'))

######filtered
stromal_filtered <- NormalizeData(stromal_filtered,normalization.method = "LogNormalize",scale.factor = 10000)
stromal_filtered <- FindVariableFeatures(stromal_filtered,selection.method = "vst",nfeatures = 2000)
stromal_filtered <- ScaleData(stromal_filtered,features = rownames(stromal_filtered))
stromal_filtered <- RunPCA(stromal_filtered,npcs = 30,verbose = FALSE,features = VariableFeatures(stromal_filtered))

library(harmony)
stromal_filtered <- RunHarmony(stromal_filtered,reduction='pca',group.by.vars='sample',reduction.save='harmony')
stromal_filtered <- RunUMAP(stromal_filtered,reduction='harmony',dims = 1:30,reduction.name='umap')
stromal_filtered <- FindNeighbors(stromal_filtered,reduction='harmony',dims = 1:30)
stromal_filtered <- FindClusters(stromal_filtered,resolution = 0.4)

DimPlot(stromal_filtered,reduction = "umap",group.by = "seurat_clusters",label = T)


markers <- FindAllMarkers(stromal_filtered,only.pos = T,min.pct = 0.25,logfc.threshold = 0.25)
write.csv(markers,'stromal_filtered_markers.csv',row.names =TRUE)

FeaturePlot(stromal_filtered,features =c('Selp','Gja4','Cd36'))

cell.ids <- c('capillary endothelial1','matrix fibroblast','mural cell','inflammatory fibroblast_Tnfaip6 high',
                    'adventitial fibroblast_Pi16 high','myofibroblast','proliferating endothelial','capillary endothelial2',
                    'venous endothelial','proliferating mural cell','smooth muscle','artery endothelial','endoMT-like',
                    'inflammatory pericyte','adipocyte')
stromal_filtered@meta.data$cell_type <- factor(cell.ids[stromal_filtered@meta.data$seurat_clusters])
stromal_filtered$time <- factor(stromal_filtered$time,levels=c('0dpa','7dpa','14dpa','21dpa'))

pdf('cell_type.pdf',height = 8,width=10)
DimPlot(stromal_filtered,group.by = "cell_type",label = T)
dev.off()

pdf('endMT.pdf',height = 8,width=10)
FeaturePlot(cell,features = c('Cdh5','Rgs5','Dcn','Acta2'))
dev.off()


pdf('time.pdf',height = 8,width=10)
DimPlot(stromal_filtered,group.by = "time",label = T)
dev.off()

pdf('endoMT.pdf',height = 8,width=10)
FeaturePlot(stromal_filtered,features =c('Dcn','Rgs5','Cdh5'))
dev.off()

saveRDS(stromal_filtered,'stromal_filtered.rds')
saveRDS(cell,'all_cell.rds')

#################################Roe
library(dplyr)
library(ggplot2)
library(patchwork)
library(ComplexHeatmap)
library(RColorBrewer)
library(dendextend)
library(circlize)
library(ggsci)
library(viridis)
library(ComplexHeatmap)
library(circlize)

meta <- stromal_filtered@meta.data
mat <- table(meta$time, meta$cell_type)  
roe <- t(t(mat / rowSums(mat)) / colSums(mat) * sum(mat))
print(roe)

#######Shannon #######
shannon_entropy <- function(p) {
  p <- p[p > 0]
  -sum(p * log(p))
}

p_mat <- apply(mat, 2, function(x) x / sum(x))
H <- apply(p_mat, 2, shannon_entropy)
H_max <- log(nrow(mat))
equitability <- H / H_max
celltype_order <- names(sort(equitability, decreasing = TRUE))

roe <- roe[, celltype_order]

####### heatmap #######
Heatmap(
  matrix = roe,
  col = colorRamp2(seq(0, 3, length.out = 4), brewer.pal(n = 7, name = "RdBu")[4:1]),
  border = TRUE,
  width = unit(6, "cm"), height = unit(6, "cm"),
  row_names_gp = gpar(fontsize = 8),
  column_names_gp = gpar(fontsize = 8),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_title = "Cell Type (sorted by Shannon equitability)",
  column_title_gp = gpar(fontsize = 10),
  heatmap_legend_param = list(
    at = seq(0, 3.5, 0.5),
    labels = c("0", "0.5", "1", "(+)", "2", "(++)", "3", "(+++)"),
    title = "Ro/e",
    labels_gp = gpar(fontsize = 8), title_gp = gpar(fontsize = 8)
  ),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (roe[i, j] > 3) {
      grid.text("+++", x, y, gp = gpar(fontsize = 8))
    } else if (roe[i, j] > 2) {
      grid.text("++", x, y, gp = gpar(fontsize = 8))
    } else if (roe[i, j] > 1) {
      grid.text("+", x, y, gp = gpar(fontsize = 8))
    }
  }
) -> ht

pdf("time_celltype_Roe_heatmap.pdf", width = 8, height = 5)
draw(ht)
dev.off()


####################cell ratio
####################################################################
table(stromal_filtered$time)
Idents(stromal_filtered) <- stromal_filtered$cell_type

prop.table(table(Idents(stromal_filtered)))
table(Idents(stromal_filtered), stromal_filtered$time)
Cellratio <- prop.table(table(Idents(stromal_filtered), stromal_filtered$time), margin = 2)
Cellratio <- as.data.frame(Cellratio)

library(scales)
celltypes <- levels(stromal_filtered)
dimplot_colours <- hue_pal()(length(celltypes))
names(dimplot_colours) <- celltypes

endothelial <- c("artery endothelial",
                 "capillary endothelial1",
                 "capillary endothelial2",
                 "venous endothelial",
                 "proliferating endothelial",
                 "endoMT-like")

caf <- c("adipocyte",
         "adventitial fibroblast_Pi16 high",
         "inflammatory fibroblast_Tnfaip6 high",
         "matrix fibroblast",
         "myofibroblast")

mural <- c("inflammatory pericyte",
           "mural cell",
           "proliferating mural cell",
           "smooth muscle")

cell_order <- c(endothelial, caf, mural)
Cellratio$Var1 <- factor(Cellratio$Var1, levels = cell_order)


p <- ggplot(Cellratio) +
  geom_bar(aes(x = Var2, y = Freq, fill = Var1),
           stat = "identity", width = 0.7, colour = "white", size = 0.3) +
  theme_classic() +
  labs(x = 'Time', y = 'Ratio') +
  scale_fill_manual(values = dimplot_colours) +
  theme(panel.border = element_rect(fill=NA, color="black", size=0.5))

pdf("time_ratiao.pdf", width = 8, height = 5)
p
dev.off()


#####color
library(ggplot2)
library(Seurat)
cell <- readRDS('./stromal_filtered.rds')

celltypes <- unique(cell$cell_type)
cell$cell_type <- factor(cell$cell_type,levels = celltypes)

p <- DimPlot(cell, group.by = "cell_type")
colors <- unique(ggplot_build(p)$data[[1]]["colour"])$colour

cat(paste0('"', colors, '"', collapse = ","))


##########################cell cycle
library(seurat)
cell <- readRDS('./stromal_filtered.rds')
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

cell <- CellCycleScoring(cell, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
table(cell$Phase)
DimPlot(cell,group.by = 'Phase')

table(cell$time)



#########################Tgfb
p_dim <- DimPlot(
  cell,
  group.by = "cell_type",
  reduction = "umap"
)


dim_build <- ggplot_build(p_dim)
layer_id <- which(
  sapply(dim_build$data, function(x) {
    all(c("colour", "group") %in% colnames(x))
  })
)[1]

point_df <- dim_build$data[[layer_id]]


group_col_df <- unique(point_df[, c("group", "colour")])
group_col_df <- group_col_df[order(group_col_df$group), ]

if (is.factor(cell$cell_type)) {
  ct_levels <- levels(cell$cell_type)
} else {
  ct_levels <- sort(unique(as.character(cell$cell_type)))
}
celltype_cols <- setNames(
  group_col_df$colour[seq_along(ct_levels)],
  ct_levels
)

celltype_cols



library(patchwork)
time_levels <- c("0dpa", "7dpa", "14dpa", "21dpa")
plot_list <- list()

for (tp in time_levels) {
  message("Processing: ", tp)
  cell_tp <- subset(cell, subset = time == tp)
  df <- FetchData(
    cell_tp,
    vars = c("Tgfb1", "cell_type")
  )
  pct_expr <- tapply(
    df$Tgfb1 > 0,
    df$cell_type,
    mean,
    na.rm = TRUE
  )
  ct_order <- names(sort(pct_expr, decreasing = TRUE))
  cell_tp$cell_type <- factor(
    cell_tp$cell_type,
    levels = ct_order
  )
  p <- VlnPlot(
    cell_tp,
    features = "Tgfb1",
    group.by = "cell_type",
    cols = celltype_cols,
    pt.size = 0
  ) +
    ggtitle(tp) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_blank(),
      legend.position = "none"
    )
  plot_list[[tp]] <- p
}

p_all <- wrap_plots(plot_list, ncol = 2) +
  plot_annotation(title = "Tgfb1 expression across timepoints")

# save
pdf("vln_Tgfb1_all_timepoints.pdf", width = 16, height = 12)
print(p_all)
dev.off()













