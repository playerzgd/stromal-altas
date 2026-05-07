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


##########
setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/merged/cell_number/')
meta <- read.csv('../subcelltype_0603_anno_all_metadata.csv',header = T,row.names = 1,check.names = F)
nrow(meta) 

unique(meta$type)
unique(meta$main_cell_type)
meta$main_cell_type[meta$main_cell_type=='pregnancy_associated stromal'] <- 'fibroblast'

############dev
meta_dev <- meta[meta$type=='Tumor',]
major_mat <- table(meta_dev$tissue, meta_dev$main_cell_type)
major_mat
tmp <- major_mat / rowSums(major_mat)
range(rowSums(tmp))

hc <- hclust(dist(tmp), method = "ward.D") %>%
  as.dendrogram() %>%
  dendextend::set("labels_cex", 0.5)

# dendrogram
pdf("tumor_majorCluster_dendrogram.pdf", width = 2, height = 4.5)
plot_horiz.dendrogram(hc)
dev.off()

tmp <- tmp[order.dendrogram(hc), ]
major_df <- tmp %>% as.data.frame() # freq
colnames(major_df) <- c("tissue", "main_cell_type", "count")
head(major_df)

#plot(horiz)
library(ggplot2)
library(scales)
cell_types <- unique(major_df$main_cell_type)
cell_colors <- c('#1f77b4', '#ff7f0e', '#279e68', '#d62728', '#aa40fc', '#8c564b')
names(cell_colors) <- cell_types


ggplot(major_df, aes(x = tissue, y = count, fill = main_cell_type)) +
  geom_col(position = position_fill(reverse = TRUE)) +
  scale_fill_manual(values = cell_colors) +
  coord_flip() +
  # coord_fixed(ratio = 10 / 1) +
  labs(
    x = "", y = "Proportion of cells",
    title = "Cell type composition per tissue", fill = "Cell type",
  ) +
  scale_x_discrete(limits = rev(levels(major_df$tissue))) +
  theme_classic() +
  theme(
    line = element_line(linewidth = 0.3),
    text = element_text(size = 6, color = "black"),
    axis.text = element_text(size = 6, color = "black"),
    legend.key.size = unit(3, "mm"),
    plot.title = element_text(size = 8, hjust = 0.5),
    aspect.ratio = 2 / 1
  ) -> p
p
ggsave(
  plot = p, filename = "tumor_cell_prop_tissue.pdf",
  width = 4, height = 4
)















