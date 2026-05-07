setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/merged/CoVarNet/adult/')

library(dplyr)
library(ggplot2)
library(patchwork)
library(ComplexHeatmap)
library(RColorBrewer)
library(dendextend)
library(circlize)
library(ggsci)
library(viridis)

meta_sp <- readRDS('./meta_sp.rds')
h <- readRDS('./NMF_h.rds')

# 1) load data
range(colSums(h)) # 1 1

# 2) tissue-level abundance (h_ts)
h <- h[, rownames(meta_sp)]
sum(colnames(h) != rownames(meta_sp)) # 0
meta_sp <- cbind(meta_sp, t(h))
h_ts <- meta_sp %>%
  dplyr::group_by(tissue) %>%
  summarise_at(sprintf("CM%02d", 1:12), mean) %>%
  data.frame(row.names = 1) %>%
  t()
range(colSums(h_ts)) # 1 1

# 3) roe
colSums(h_ts)
rowSums(h_ts)
roe <- h_ts / rowSums(h_ts) * sum(h_ts)


# 4) plot (CM abundance prevalence)
# ann
### meta
ann <- read.csv("./Roe_tissue/tissue_system_classification.csv", row.names = 1)
ann$tissue <- rownames(ann)
meta_sp <- merge(meta_sp,ann,by = 'tissue')
rownames(meta_sp) <- meta_sp$sampleID

ann <- meta_sp[!duplicated(meta_sp$tissue), c("system","tissue")]
ann <- as.data.frame(ann)
rownames(ann) <- ann$tissue
ann <- ann[colnames(roe), ]
sum(colnames(roe) != rownames(ann)) # 0

### 
system_levels <- c(
  "Nervous system", "Circulatory system", "Respiratory system", "Digestive system",
  "Urinary system", "Immune system", "Integumentary system", "Endocrine system",
  "Reproductive system", "Musculoskeletal system", "Oral/Head-Neck", "Other/Trunk/Viscera", "Unclassified"
)
palette_colors <- colorRampPalette(brewer.pal(8, "Set3"))(length(system_levels))
color <- list()
color$system <- setNames(palette_colors, system_levels)

ann_top <- HeatmapAnnotation(
  System = ann$system,
  col = list(System = color$system),
  simple_anno_size = unit(3, "mm"),
  border = TRUE, annotation_name_gp = gpar(fontsize = 6),
  annotation_legend_param = list(
    labels_gp = gpar(fontsize = 6),
    title_gp = gpar(fontsize = 6),
    grid_width = unit(3, "mm"),
    grid_height = unit(2, "mm")
  )
)

# roe
Heatmap(
  matrix = roe,
  # col = viridis_pal(begin = 0, end = 0.5)(7),
  col = colorRamp2(seq(0, 3, length.out = 4), brewer.pal(n = 7, name = "RdBu")[4:1]),
  border = TRUE, # name = "Ro/e",
  clustering_method_rows = "ward.D", clustering_method_columns = "ward.D",
  width = unit(10, "cm"), height = unit(3.5, "cm"),
  column_title = "CM abundance prevalence across tissues",
  column_title_gp = gpar(fontsize = 8),
  column_names_rot = 90, top_annotation = ann_top,
  row_names_gp = gpar(fontsize = 6), column_names_gp = gpar(fontsize = 6),
  column_dend_height = unit(5, "mm"), row_dend_width = unit(5, "mm"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (roe[i, j] > 3) {
      grid.text(print("+++"), x, y, gp = gpar(fontsize = 5))
    } else if (roe[i, j] > 2) {
      grid.text(print("++"), x, y, gp = gpar(fontsize = 5))
    } else if (roe[i, j] > 1) {
      grid.text(print("+"), x, y, gp = gpar(fontsize = 5))
    }
  },
  heatmap_legend_param = list(
    at = seq(0, 3.5, 0.5),
    labels = c("0", "0.5", "1", "(+)", "2", "(++)", "3", "(+++)"),
    title = "Ro/e",
    # legend_direction = "horizontal",
    grid_width = unit(3, "mm"), # legend_height = unit(1, "cm"),
    labels_gp = gpar(fontsize = 6), title_gp = gpar(fontsize = 6)
    # title_position = "topcenter"
  )
) -> p2

pdf("tissue_CM_roe.pdf", width = 9, height = 4)
draw(p2,
     heatmap_legend_side = "right", annotation_legend_side = "right",
     merge_legends = FALSE # adjust_annotation_extension = TRUE,
)
dev.off()

####################################
# Fig. 3b (CM Shannon equitability among tissue types)


# 1) CM entropy among tissues (CM01 > CM02 > ... > CM12)
tmp1 <- h_ts / rowSums(h_ts)
range(rowSums(tmp1)) # 1 1
index_cm <- apply(
  tmp1,
  MARGIN = 1,
  FUN = function(x) {
    x <- x[x != 0]
    sum(x * log2(x)) * (-1) / log2(ncol(tmp1))
  }
)
sort(index_cm, decreasing = TRUE)
df_cm <- data.frame(
  cm = names(index_cm),
  shannon = index_cm,
  abundance = rowMeans(h_ts),
  dropin = rowSums(h != 0) / ncol(h)
)

# 2) plot
ggplot(df_cm, aes(x = reorder(cm, shannon), shannon, col = cm)) +
  geom_errorbar(aes(ymin = 0.4, ymax = shannon), color = "grey", width = 0) +
  geom_point(size = 2) +
  #scale_color_manual(values = color$system) +
  # scale_size(range = c(1, 4), breaks = c(3, 6, 9, 12)) +
  coord_flip() +
  theme_classic() +
  labs(
    title = "Tissue equitability per CM",
    x = "",
    y = "Shannon equitability index"
  ) +
  theme(
    line = element_line(linewidth = 0.3),
    text = element_text(size = 6, color = "black"),
    axis.text = element_text(size = 6, color = "black"),
    plot.title = element_text(size = 8, hjust = 0.5),
    legend.position = "none",
    aspect.ratio = 1.5 / 1
  ) -> p1
ggsave(plot = p1, filename = "./Shannon.pdf", width = 5, height = 5)

