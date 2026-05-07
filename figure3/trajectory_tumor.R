setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/endoMT-adult_tumor/duff_slingshot/all_endo/tumor/')

suppressPackageStartupMessages({
  library(Seurat)
  library(slingshot)
  library(SeuratWrappers)  
  library(harmony)
  library(destiny)        
  library(dplyr)
  library(forcats)
  library(ggrepel)
  library(patchwork)
  library(ggplot2)
  library(RColorBrewer)
})

# =========================
# 
# =========================
cell <- readRDS('./tumor_endo.rds')

DefaultAssay(cell) <- "RNA"

# -----------------------------
###################harmony
cell <- FindVariableFeatures(cell,selection.method = "vst",nfeatures = 2000)
cell <- ScaleData(cell,features = rownames(cell))
cell <- RunPCA(cell,npcs = 30,verbose = FALSE,features = VariableFeatures(cell))

cell <- RunHarmony(cell,reduction='pca',group.by.vars='sample_uniq',reduction.save='harmony')
cell <- RunUMAP(cell,reduction='harmony',dims = 1:30,reduction.name='umap')
cell <- FindNeighbors(cell,reduction='harmony',dims = 1:30)
cell <- FindClusters(cell,resolution = 0.6)

DimPlot(cell,reduction = "umap",group.by = "tumor_cell_type",label = T)
DimPlot(cell,reduction = "umap",group.by = "tissue",label = T)
DimPlot(cell,reduction = "umap",group.by = "seurat_clusters",label = T)


#####filter tissue_specific clusters
p <- prop.table(table(cell$seurat_clusters, cell$tissue), 1)
clusters_over_80 <- rownames(p)[apply(p, 1, function(x) any(x >= 0.8))]
clusters_over_80

cluster_save <- setdiff(unique(cell$seurat_clusters),clusters_over_80)
cluster_save

cell_filtered <- subset(cell,subset=seurat_clusters %in% cluster_save)
cell_filtered$seurat_clusters <- droplevels(cell_filtered$seurat_clusters)
table(cell_filtered$seurat_clusters)

DimPlot(cell_filtered,reduction = "umap",group.by = "seurat_clusters",label = T)
DimPlot(cell_filtered,reduction = "umap",group.by = "tumor_cell_type",label = T)

markers <- FindAllMarkers(cell_filtered,only.pos = T,min.pct = 0.25,logfc.threshold = 0.25)
write.csv(markers,'cell_markers.csv',row.names =TRUE)


##########annotation
FeaturePlot(cell_filtered,features = 'COL15A1')

a <- cell_filtered@meta.data[cell_filtered$seurat_clusters=='16',]
table(a$tissue)

cluster_filter <- c('14','19')
cluster_save <- setdiff(unique(cell_filtered$seurat_clusters),cluster_filter)
cluster_save
cell_filtered <- subset(cell_filtered,subset=seurat_clusters %in% cluster_save)
cell_filtered$seurat_clusters <- droplevels(cell_filtered$seurat_clusters)
table(cell_filtered$seurat_clusters)

mapping <- c(
  "0" = "venous endothelial1",
  "1" = "artery endothelial1",
  "2" = "venous endothelial2",
  "3" = "general endothelial",
  "4" = "capillary endothelial_ATP5F1E high",
  "5" = "venous endothelial_ATP5F1E high",
  "6" = "tip-like cell1",
  "7" = "tip-like cell2",
  "8" = "capillary endothelial_FABP4 high",
  "9" = "stressed endothelial1",
  "10" = "capillary endothelial_EDNRB high",
  "11" = "endoMT-like_RGS5 high",
  "12" = "artery endothelial2",
  "13" = "matrix endothelial",
  "15" = "lymphatic endothelial",
  "16" = "inflammatory endothelial",
  "17" = "endoMT-like_DCN high",
  "18" = "stressed endothelial2"
)

cell_names <- colnames(cell_filtered)
cell_type_vec <- mapping[ as.character(cell_filtered$seurat_clusters) ]
names(cell_type_vec) <- cell_names
cell_filtered@meta.data$cell_type <- cell_type_vec
cell_filtered@meta.data$cell_type <- factor(
  cell_filtered@meta.data$cell_type,
  levels = c(unique(mapping))
)

pdf('cell_type.pdf',width = 10,height = 8)
DimPlot(
  cell_filtered,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE
)
dev.off()

pdf('seurat_clusters.pdf',width = 10,height = 8)
DimPlot(
  cell_filtered,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE
)
dev.off()

saveRDS(cell_filtered,'filtered_final.rds')


############################################################################cytotrace
cell_filtered <- readRDS('./filtered_final.rds')
DimPlot(cell_filtered,group.by = 'cell_type',raster = FALSE)

cluster_del <- 'lymphatic endothelial'
cluster_save <- setdiff(unique(cell_filtered$cell_type),cluster_del)
cluster_save
cell_filtered <- subset(cell_filtered,subset=cell_type %in% cluster_save)
DimPlot(cell_filtered,group.by = 'cell_type',raster = FALSE)
cell_filtered$cell_type <- droplevels(cell_filtered$cell_type)

library(CytoTRACE2)
library(dplyr)
library(ggplot2)
library(patchwork)
cell_filtered <- cytotrace2(cell_filtered,
                            is_seurat = TRUE,
                            slot_type = 'data',
                            species = 'human',
                            smooth_batch_size = 2000)
cell_filtered

####umap
annotation <- data.frame(phenotype=cell_filtered@meta.data$cell_type) %>% set_rownames(., colnames(cell_filtered))
plots <- plotData(cytotrace2_result=cell_filtered, annotation=annotation, is_seurat=TRUE)
p1 <- plots$CytoTRACE2_UMAP
p2 <- plots$CytoTRACE2_Potency_UMAP
p3 <- plots$CytoTRACE2_Relative_UMAP
p4 <- plots$CytoTRACE2_Boxplot_byPheno
(p1+p2+p3+p4) + plot_layout(ncol = 2)

pdf('cytotrace.pdf',width = 15,height = 10)
(p1+p2+p3+p4) + plot_layout(ncol = 2)
dev.off()

###################diffusiom map
harm_mat <- Embeddings(cell_filtered, "harmony")[,1:30, drop = FALSE]

dm_cd4 <- DiffusionMap(
  data    = harm_mat,
  k       = 50,      
  n_pcs   = NA,
  n_eigs  = 2,
  verbose = TRUE
)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratWrappers)
  library(SingleCellExperiment)
  library(slingshot)
  library(destiny)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

# ==== 1 DC1/DC2====
dc <- eigenvectors(dm_cd4)[, 1:2, drop = FALSE]
colnames(dc) <- c("DC1", "DC2")

stopifnot(all(colnames(cell_filtered) %in% rownames(dc)))
dc <- dc[colnames(cell_filtered), , drop = FALSE]


sce <- as.SingleCellExperiment(cell_filtered)
reducedDim(sce, "DC") <- dc
sce$cell_type <- cell_filtered$cell_type
table(cell_filtered$cell_type)


# ==== 3 slingshot====
sce <- slingshot(
  sce,
  clusterLabels = "cell_type",
  reducedDim    = "DC",
  omega         = FALSE
)

colnames(colData(sce))
plot(reducedDims(sce)$DC, pch=16, asp = 1)
lines(SlingshotDataSet(sce), lwd=2, col=brewer.pal(9,"Set1"))
legend("right",
       legend = paste0("lineage",1:4),
       col = unique(brewer.pal(6,"Set1")),
       inset=0.6,
       pch = 16)


dc <- reducedDim(sce, "DC")
stopifnot(ncol(dc) >= 2)

df <- tibble(
  cell = rownames(dc),
  DC1  = dc[, 1],
  DC2  = dc[, 2],
  cell_type = factor(sce$cell_type)
)

cent <- df %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    DC1 = median(DC1, na.rm = TRUE),
    DC2 = median(DC2, na.rm = TRUE),
    .groups = "drop"
  )

p <- ggplot(df, aes(DC1, DC2, color = cell_type)) +
  geom_point(size = 0.4, alpha = 0.8) +
  theme_classic() +
  labs(x = "DC1", y = "DC2", color = "Cell type")
p

ggsave(
  filename = "cd4_slingshot_DC1_DC2_celltype.pdf",
  plot     = p,
  device   = cairo_pdf,
  width    = 7.5,
  height   = 6.5,
  units    = "in"
)


####################################lineage
pt_cols <- grep("^slingPseudotime_", colnames(colData(sce)), value = TRUE)

n_lineage <- length(slingLineages(sce))

line_cols <- if (n_lineage <= 9) {
  brewer.pal(n_lineage, "Set1")
} else {
  colorRampPalette(brewer.pal(9, "Set1"))(n_lineage)
}

for (pt_col in pt_cols) {
  idx <- sub("^slingPseudotime_", "", pt_col) 
  pt  <- colData(sce)[[pt_col]]
  
  colors  <- colorRampPalette(brewer.pal(11, "Spectral")[-3])(100)
  plotcol <- colors[cut(pt, breaks = 100)]
  plotcol[is.na(plotcol)] <- "lightgrey"
  
  pdf(file = paste0("lineage", idx, ".pdf"), width = 10, height = 7)
  plot(reducedDims(sce)$DC, col = plotcol, pch = 16, asp = 1)
  lines(SlingshotDataSet(sce), lwd = 2, col = line_cols)
  legend(
    "right",
    legend = paste0("lineage", seq_len(n_lineage)),
    col    = line_cols,
    lwd    = 2,
    lty    = 1,
    inset  = 0.6,
    bty    = "n"
  )
  dev.off()
}

################
slingLineages(sce)
saveRDS(sce, file = "sce_slingshot.rds")

sce <- readRDS('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/endoMT-adult_tumor/duff_slingshot/all_endo/tumor/sce_slingshot.rds')



#####################################################################milestone_plot
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(slingshot)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(rlang)
  library(RColorBrewer)
  library(igraph)
  library(tidygraph)
  library(ggraph)
  library(tibble)
  library(scatterpie)
})

source('./functions.R')
pick_first <- function(x, candidates){
  hit <- intersect(candidates, colnames(colData(x)))
  if(length(hit) == 0) stop("Missing metadata columns: ", paste(candidates, collapse=", "))
  hit[1]
}

celltype_col <- "cell_type"

sce$cell_type <- factor(colData(sce)[[celltype_col]])


reducedDim(sce, "DS") <- reducedDim(sce, "DC")
colnames(reducedDim(sce, "DS")) <- c("DS_1","DS_2")

sce$cluster <- sce$cell_type  
sce$cluster <- droplevels(factor(sce$cluster))

as_plain_vec <- function(x) {
  if (inherits(x, "DataFrame")) x <- x[[1]]
  if (inherits(x, "Rle")) x <- as.vector(x)
  if (is.factor(x)) x <- as.character(x)
  x
}

ti.net <- ti_networks(sds = sce, clust.res = "cluster")

nearest.cl <- group_onto_nearest_cluster(ti.net)

nearest.cl <- nearest.cl[colnames(sce)]
sce$nearest_cl <- factor(nearest.cl)

milestone_pie_plot <- function(sce, ti, target, top_n=NULL){
  
  target_vec  <- as_plain_vec(SummarizedExperiment::colData(sce)[[target]])
  cluster_vec <- as_plain_vec(sce$nearest_cl)
  
  df <- data.frame(
    cluster = as.character(cluster_vec),
    target  = as.character(target_vec),
    stringsAsFactors = FALSE
  )
  
  if(!is.null(top_n)){
    top <- df %>%
      dplyr::count(target, sort = TRUE, name = "n") %>%  
      dplyr::slice_head(n = top_n) %>%
      dplyr::pull(target)
    df$target <- ifelse(df$target %in% top, df$target, "Other")
  }
  
  comp <- df %>%
    dplyr::filter(!is.na(cluster), !is.na(target)) %>%
    dplyr::count(cluster, target, name = "n") %>%         
    dplyr::group_by(cluster) %>%
    dplyr::mutate(frac = n / sum(n)) %>%
    dplyr::ungroup()
  
  comp_wide <- comp %>%
    dplyr::select(cluster, target, frac) %>%
    tidyr::pivot_wider(names_from = target, values_from = frac, values_fill = 0)
  
  g   <- igraph::graph_from_data_frame(ti$cluster_network, directed = TRUE)
  lay <- ggraph::create_layout(tidygraph::as_tbl_graph(g), layout = "kk") |> as.data.frame()
  lay$cluster <- as.character(lay$name)
  
  nodes <- lay %>%
    dplyr::left_join(comp_wide, by = c("cluster"="cluster"))
  
  fill_cols <- setNames(
    colorRampPalette(RColorBrewer::brewer.pal(8,"Set2"))(max(3, ncol(comp_wide)-1)),
    colnames(comp_wide)[-1]
  )
  
  ggraph::ggraph(tidygraph::as_tbl_graph(g), layout="manual", x=nodes$x, y=nodes$y) +
    ggraph::geom_edge_fan(width=0.4, alpha=0.8) +
    ggraph::geom_edge_fan(
      ggplot2::aes(xend = x + (xend-x)/1.5, yend = y + (yend-y)/1.5),
      width=0.4,
      arrow = grid::arrow(type="closed", length=grid::unit(0.12,"cm"))
    ) +
    scatterpie::geom_scatterpie(
      data=nodes,
      cols=colnames(comp_wide)[-1],
      pie_scale=0.9,
      color=NA
    ) +
    ggraph::geom_node_text(ggplot2::aes(label=name), size=3, vjust=-1.1) +
    ggplot2::scale_fill_manual(values=fill_cols) +
    ggplot2::theme_void() +
    ggplot2::guides(fill=ggplot2::guide_legend(title=target, ncol=1))
}

p_ct   <- milestone_pie_plot(sce, ti.net, target="cell_type")
p_ct
ggsave("milestone_pies_cell_type.pdf", p_ct,  device=cairo_pdf, width=20, height=25)



























