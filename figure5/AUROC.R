rm(list = ls())
setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/GSEA/')
library(Seurat)
library(clusterProfiler)
library(fgsea)
library(AUCell)
library(readxl)
library(ggplot2)

#########geneset
geneset <- read_excel('/media/ggj/Guo-4T-U/zgd/atlas/adult_dev_tumor/GSEA/mmc3.xlsx')
geneset <- geneset[-1,]
colnames(geneset) <- geneset[1,]
geneset <- geneset[-1,]


##################data
cell <- readRDS("../stromal_filtered.rds")
table(cell$cell_type)
get_celltype_colors <- function(seurat_obj, group.by = "cell_type", reduction = "umap") {
  p <- DimPlot(seurat_obj, reduction = reduction, group.by = group.by) + NoLegend()
  plot_input <- p$data  
  pb <- ggplot_build(p)
  plot_data <- pb$data[[1]]
  plot_input$.__colour__ <- plot_data$colour
  grp_col <- if (group.by %in% colnames(plot_input)) group.by else "ident"
  cols_list <- tapply(plot_input$.__colour__, plot_input[[grp_col]], function(x) {
    ux <- sort(table(x), decreasing = TRUE)
    names(ux)[1]
  }, simplify = TRUE)
  cols <- as.character(cols_list)
  names(cols) <- names(cols_list)
  return(cols)
}

cellType_colors <- get_celltype_colors(cell, group.by = "cell_type", reduction = "umap")
print(cellType_colors)


#####mouse-human genes
library(biomaRt)

human = useMart("ensembl", dataset = "hsapiens_gene_ensembl",host = "https://dec2021.archive.ensembl.org/")
mouse = useMart("ensembl", dataset = "mmusculus_gene_ensembl",host = "https://dec2021.archive.ensembl.org/")
orth <- getLDS(attributes = c("hgnc_symbol"), 
               mart = human, 
               attributesL = c("mgi_symbol"), 
               martL = mouse,
               uniqueRows = TRUE)

colnames(orth) <- c("Gene.name", "Mouse.gene.name")
#write.table(orth, file="human_mouse_geneid.txt.txt", sep="\t", quote=FALSE, row.names=FALSE)


#############################
gene_map <- setNames(orth$Mouse.gene.name, orth$Gene.name)
exprMatrix <- as.matrix(cell[["RNA"]]@data)
cells_rankings <- AUCell_buildRankings(exprMatrix, plotStats=FALSE, verbose=FALSE)

######plot
for (i in 1:nrow(geneset)) {
  name <- geneset$`Gene signature`[i]
  cat("Calculating:", name, "\n")
  signature_human <- strsplit(geneset$Genes[i], ', ')[[1]]
  signature_mouse <- gene_map[signature_human]
  signature_mouse <- na.omit(signature_mouse)
  signature_mouse <- unique(signature_mouse)
  
  if (length(signature_mouse) < 5) {
    cat("⚠️ skip", name, "too less genes\n")
    next
  }
  
  cells_AUC <- AUCell_calcAUC(signature_mouse, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
  aucs <- as.numeric(getAUC(cells_AUC))
  cell[[name]] <- aucs
  
  df <- cell@meta.data

  p <- ggplot(df, aes(x = reorder(cell_type, -get(name)), 
                      y = get(name), 
                      fill = cell_type)) +
    geom_boxplot() +
    scale_fill_manual(values = cellType_colors) +
    theme_classic() +
    xlab("Cell type") +
    ylab("AUCell score") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          axis.text.y = element_text(size = 12)) +
    ggtitle(name)
  
  pdf(paste0(name,'.pdf'), w=16, h=8)
  print(p)
  dev.off()
}










