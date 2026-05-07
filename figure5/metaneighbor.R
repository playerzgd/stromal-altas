library(Seurat)
library(ggplot2)
library(MetaNeighbor)
library(ComplexHeatmap)
library(circlize)
library(SingleCellExperiment)
library(dplyr)

setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/metaneighbor/')
mouse <- readRDS('../stromal_filtered.rds')
human <- readRDS('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/tumor/downsampled_tumor_all_cell_types.rds')

mouse$species <- 'mouse'
human$species <- 'human'

table(human$tumor_cell_type)
table(mouse$cell_type)

Idents(mouse) <- mouse$cell_type
Idents(human) <- human$tumor_cell_type

#########filter cell_type less than 100 cells
mouse <- subset(mouse,subset=cell_type != 'adipocyte')
human <- subset(human,subset=tumor_cell_type != 'matrix CAF_ITGA11 high')
#########filter proliferating cell
mouse <- subset(mouse,subset=cell_type != 'proliferating endothelial')
mouse <- subset(mouse,subset=cell_type != 'proliferating mural cell')
human <- subset(human,subset=tumor_cell_type != 'proliferating cell')

#######
expr_mouse <- GetAssayData(mouse)
range(expr_mouse)

expr_human <- GetAssayData(human)
range(expr_human)

meta_mouse <- mouse@meta.data
meta_human <- human@meta.data

##################mouse_to_human gene
library(biomaRt)

human_mart <- useMart("ensembl",dataset="hsapiens_gene_ensembl",host = "https://dec2021.archive.ensembl.org/")
mouse_mart <- useMart("ensembl",dataset="mmusculus_gene_ensembl",host = "https://dec2021.archive.ensembl.org/")

orthologs <- getLDS(
  attributes = c("mgi_symbol"),   
  filters = "mgi_symbol",
  values = rownames(expr_mouse),
  mart = mouse_mart,
  attributesL = c("hgnc_symbol"),  
  martL = human_mart,
  uniqueRows = TRUE
)

head(orthologs)

mouse2human <- orthologs[orthologs$HGNC.symbol != "", ]

one2one <- mouse2human %>%
  group_by(MGI.symbol) %>%
  filter(n() == 1) %>%
  ungroup() %>%
  group_by(HGNC.symbol) %>%
  filter(n() == 1)

expr_mouse <- expr_mouse[one2one$MGI.symbol, ]
rownames(expr_mouse) <- one2one$HGNC.symbol

rownames(expr_mouse)[1:5]
######################metaneighbor
common_genes <- intersect(rownames(expr_human),rownames(expr_mouse))
length(common_genes)

expr_human <- expr_human[common_genes,]
expr_mouse <- expr_mouse[common_genes,]

dim(expr_human)
dim(expr_mouse)

combined_expr <-cbind(expr_human,expr_mouse) 

new_colData <- data.frame(
  study_id = c(rep('human', ncol(expr_human)),rep('mouse', ncol(expr_mouse))),
  cell_type = c(Idents(human), Idents(mouse))
)

combined_expr <- combined_expr[,rownames(new_colData)]

sce_combined <- SingleCellExperiment(assays = list(RNA = combined_expr), colData = new_colData)
sce_combined

table(sce_combined$cell_type)

var_genes <- variableGenes(dat = sce_combined, exp_labels = sce_combined$study_id)
celltype_NV <- MetaNeighborUS(var_genes = var_genes,
                              dat = sce_combined,
                              study_id = sce_combined$study_id,
                              cell_type = sce_combined$cell_type,
                              fast_version = TRUE)
head(celltype_NV)

mat <- as.matrix(celltype_NV)
mat <- mat[rownames(mat), rownames(mat)]

celltypes <- sub(".*\\|", "", colnames(mat))   
species <- sub("\\|.*", "", colnames(mat))    

categorize_celltype <- function(ct){
  if(grepl("endothelial", ct, ignore.case = TRUE)) {
    return("Endothelial")
  } else if(grepl("pericyte|smooth muscle|mural", ct, ignore.case = TRUE)) {
    return("Mural")
  } else if(grepl("CAF|fibroblast|myofibroblast", ct, ignore.case = TRUE)) {
    return("CAF")
  } else {
    return("Other")
  }
}

category <- sapply(celltypes, categorize_celltype)

annotation_col <- HeatmapAnnotation(
  Species = species,
  Category = category,
  col = list(
    Species = c("human" = "#1f78b4", "mouse" = "#33a02c"),
    Category = c("Endothelial" = "#e31a1c", 
                 "Mural" = "#ff7f00", 
                 "CAF" = "#6a3d9a",
                 "Other" = "grey50")
  )
)

annotation_row <- rowAnnotation(
  Species = species,
  Category = category,
  col = list(
    Species = c("human" = "#1f78b4", "mouse" = "#33a02c"),
    Category = c("Endothelial" = "#e31a1c", 
                 "Mural" = "#ff7f00", 
                 "CAF" = "#6a3d9a",
                 "Other" = "grey50")
  )
)

col_fun <- colorRamp2(c(0.5, 0.7, 0.9, 1), 
                      c("white", "skyblue", "orange", "red"))

ht <- Heatmap(mat,
              name = "AUROC",
              col = col_fun,
              cluster_rows = TRUE,
              cluster_columns = TRUE,
              show_row_names = TRUE,
              show_column_names = TRUE,
              row_names_gp = gpar(fontsize = 8),
              column_names_gp = gpar(fontsize = 8, rot = 45),
              top_annotation = annotation_col,
              left_annotation = annotation_row)

pdf("heatmap_complex_grouped.pdf", width = 15, height = 12)
draw(ht)
dev.off()










