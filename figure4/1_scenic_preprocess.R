setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/endoMT-adult_tumor/endoMT_SCENIC/')
library(Seurat)

tumor <- readRDS('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/tumor/traj_endoMT/downsampled_tumor.rds')
tumor$merged_cell_type <- paste(tumor$tumor_cell_type,'tumor',sep ='_')
table(tumor$merged_cell_type)

adult <- readRDS('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/adult/traj_endoMT/downsampled_adult.rds')
adult$merged_cell_type <- paste(adult$adult_cell_type,'adult',sep ='_')
table(adult$merged_cell_type)

merged <- merge(adult,tumor)
table(merged$merged_cell_type)

write.csv(t(as.matrix(merged@assays$RNA@counts)),file = 'scenic.csv')
