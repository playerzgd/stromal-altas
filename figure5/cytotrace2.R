rm(list = ls())
library(Seurat)
library(CytoTRACE2)
library(dplyr)
library(ggplot2)
library(patchwork)

###subset
setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/cytotrace/')
sce_all <- readRDS('../stromal_filtered.rds')
sce_all <- subset(sce_all, subset = cell_type %in% c('adventitial fibroblast_Pi16 high','matrix fibroblast',
                                                       'inflammatory fibroblast_Tnfaip6 high','smooth muscle',
                                                       'mural cell','myofibroblast','proliferating mural cell',
                                                       'endoMT-like','inflammatory pericyte'))
###time
sce <- subset(sce_all, subset = time == '21dpa')

###filter
table(sce$cell_type)

####cytotrace
cytotrace2_result_sce <- cytotrace2(sce,
                                    is_seurat = TRUE,
                                    slot_type = 'counts',
                                    species = 'mouse',
                                    seed = 1234)
cytotrace2_result_sce

annotation <- data.frame(phenotype=sce$cell_type) %>% set_rownames(.,colnames(sce))

plots <- plotData(cytotrace2_result = cytotrace2_result_sce,annotation = annotation,is_seurat = TRUE)

####umap
umap_raw <- as.data.frame(sce@reductions$umap@cell.embeddings) 
plot_names <- c("CytoTRACE2_UMAP", "CytoTRACE2_Potency_UMAP", 
                "CytoTRACE2_Relative_UMAP", "Phenotype_UMAP" 
)

for (plot_name in plot_names) {
  if (!is.null(plots[[plot_name]][[1]]$data)) {
    plots[[plot_name]][[1]]$data$UMAP_1 <- umap_raw$UMAP_1
    plots[[plot_name]][[1]]$data$UMAP_2 <- umap_raw$UMAP_2
  }
}

x_limits <- range(umap_raw$UMAP_1, na.rm = TRUE)
y_limits <- range(umap_raw$UMAP_2, na.rm = TRUE)

# save
plots$CytoTRACE2_Relative_UMAP[[1]] <- plots$CytoTRACE2_Relative_UMAP[[1]] + 
  #coord_cartesian(xlim = x_limits, ylim = y_limits) +
  scale_x_continuous(limits = x_limits) +
  scale_y_continuous(limits = y_limits)
plots$CytoTRACE2_Relative_UMAP

pdf('cytotrace2_21dpa.pdf',width = 10,height = 8)
print(plots$CytoTRACE2_Relative_UMAP)
dev.off()

