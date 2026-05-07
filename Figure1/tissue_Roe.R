setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/merged/tissue_enrichment/')
rm(list = ls())

library(dplyr)
library(ggplot2)
library(patchwork)
library(ComplexHeatmap)
library(RColorBrewer)
library(dendextend)
library(circlize)
library(ggsci)
library(viridis)

######
meta <- read.csv('../0603_anno_all_metadata.csv',header = T,row.names = 1,check.names = F)
nrow(meta) 

# create mat, roe and fraction df
mat <- table(meta$tissue, meta$cell_type)
mat
roe <- t(t(mat / rowSums(mat)) / colSums(mat) * sum(mat))
roe[1:5,1:5]

#######Shannon equitability
# Shannon entropy per column (cell_type)
shannon_entropy <- function(p) {
  p <- p[p > 0]
  -sum(p * log(p))
}

p_mat <- apply(mat, 2, function(x) x / sum(x)) 

# Shannon entropy
H <- apply(p_mat, 2, shannon_entropy)
H_max <- log(nrow(mat))

equitability <- H / H_max
celltype_order <- names(sort(equitability, decreasing = TRUE))
roe <- roe[, celltype_order]

########system
ann <- read.csv("./tissue_system_classification.csv", row.names = 1)
ann <- ann[rownames(roe), , drop = FALSE]
ann <- ann[order(ann$system), , drop = FALSE] # sort by tissue


###color
system_levels <- c(
  "Nervous system", "Circulatory system", "Respiratory system", "Digestive system",
  "Urinary system", "Immune system", "Integumentary system", "Endocrine system",
  "Reproductive system", "Musculoskeletal system", "Oral/Head-Neck", "Other/Trunk/Viscera", "Unclassified"
)

library(RColorBrewer)

n <- length(system_levels)
palette_colors <- colorRampPalette(brewer.pal(8, "Set3"))(n)

color <- list()
color$system <- setNames(palette_colors, system_levels)


ann_row <- rowAnnotation(
  System = ann$system,
  col = list(System = color$system),
  border = FALSE, annotation_name_gp = gpar(fontsize = 6),
  simple_anno_size = unit(2, "mm"),
  annotation_legend_param = list( # legend_direction = "horizontal", ncol = 1,
    labels_gp = gpar(fontsize = 6),
    title_gp = gpar(fontsize = 6),
    grid_width = unit(3, "mm"),
    grid_height = unit(2, "mm")
  )
)

roe <- roe[rownames(ann), ] # sort by tissue
roe[1:5,1:5]


Heatmap(
  matrix = roe,
  col = colorRamp2(seq(0, 3, length.out = 4), brewer.pal(n = 7, name = "RdBu")[4:1]),
  border = TRUE,
  width = unit(5, "cm"), height = unit(8, "cm"),
  right_annotation = ann_row,
  row_names_gp = gpar(fontsize = 6),  
  row_names_max_width = max_text_width(rownames(roe), gp = gpar(fontsize = 6)), 
  column_names_gp = gpar(fontsize = 6),
  cluster_columns = FALSE, cluster_rows = FALSE,
  column_dend_height = unit(3, "mm"),
  column_title = "Tissue prevalence of cell_types",
  column_title_gp = gpar(fontsize = 8),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (roe[i, j] > 3) {
      grid.text("+++", x, y, gp = gpar(fontsize = 6))
    } else if (roe[i, j] > 2) {
      grid.text("++", x, y, gp = gpar(fontsize = 6))
    } else if (roe[i, j] > 1) {
      grid.text("+", x, y, gp = gpar(fontsize = 6))
    }
  },
  heatmap_legend_param = list(
    at = seq(0, 3.5, 0.5),
    labels = c("0", "0.5", "1", "(+)", "2", "(++)", "3", "(+++)"),
    title = "Ro/e",
    grid_width = unit(3, "mm"),
    labels_gp = gpar(fontsize = 6), title_gp = gpar(fontsize = 6)
  )
) -> ht

pdf("tissue_Roe.pdf", width = 5, height = 5)
draw(ht)
dev.off()












