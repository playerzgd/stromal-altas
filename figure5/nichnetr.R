library(dplyr)
library(Seurat)
library(grDevices)
library(ggplot2)
library(ggrastr)
library(ggthemes)
library(cowplot)
library(ggpubr)
library(progeny)
library(tidyr)
library(readr)
library(pheatmap)
library(tibble)
library(survival)
library(maxstat)
library(circlize)
library(ComplexHeatmap)
library(GetoptLong)
library(data.table)
library(RColorBrewer)
library(nichenetr)
library(tidyverse)
library(magrittr)
library(sscVis)
library(R.utils)
library(plyr)
library(grid)

#############loading network
if(organism == "human"){
  lr_network <- readRDS("/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/nichenet/network/lr_network_human_.rds")
  ligand_target_matrix <- readRDS("/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/nichenet/network/ligand_target_matrix_human.rds")
  weighted_networks <- readRDS("/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/nichenet/network/weighted_networks_human.rds")
} else if(organism == "mouse"){
  lr_network <- readRDS("/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/nichenet/network/lr_network_mouse_.rds")
  ligand_target_matrix <- readRDS("/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/nichenet/network/ligand_target_matrix_mouse.rds")
  weighted_networks <- readRDS("/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/nichenet/network/weighted_networks_mouse.rds")
}

lr_network <- lr_network %>% distinct(from, to)
head(lr_network)
ligand_target_matrix[1:5,1:5] # target genes in rows, ligands in columns
head(weighted_networks$lr_sig) # interactions and their weights in the ligand-receptor + signaling network
head(weighted_networks$gr) # interactions and their weights in the gene regulatory network

##################functions
getNichenet <- function(gene.oi, gene.bg, out.prefix) {
  str(ligand_target_matrix)
  lr_network_expressed <- lr_network %>% filter(to %in% gene.bg)
  potential_ligands <- lr_network_expressed %>%
    pull(from) %>%
    unique()
  ligand_activities <- predict_ligand_activities(
    geneset = gene.oi,
    background_expressed_genes = gene.bg,
    ligand_target_matrix = ligand_target_matrix,
    potential_ligands = potential_ligands
  )
  write_csv(ligand_activities, sprintf("%s.ligand_activities.csv", out.prefix))
  return(ligand_activities)
}

plotNichenet <- function(gene.oi, gene.bg, out.prefix, ligand_activities,
                         width.target = 7, width.pearson = 1.3, width.comb = 8, height = 7,
                         rel_widths = c(0.19, 0.81), comb.rel.height = c(10, 2),
                         n.top = 20, pearson.max = 0.2) {
  # ligand target
  best_upstream_ligands <- ligand_activities %>%
    top_n(n.top, pearson) %>%
    arrange(-pearson) %>%
    pull(test_ligand)
  active_ligand_target_links_df <- best_upstream_ligands %>%
    lapply(get_weighted_ligand_target_links,
           geneset = gene.oi,
           ligand_target_matrix = ligand_target_matrix, n = 250
    ) %>%
    bind_rows()
  active_ligand_target_links_df <- active_ligand_target_links_df %>% filter(!is.na(weight))
  active_ligand_target_links <- prepare_ligand_target_visualization(
    ligand_target_df = active_ligand_target_links_df,
    ligand_target_matrix = ligand_target_matrix,
    cutoff = 0.25
  )
  order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
  order_targets <- active_ligand_target_links_df$target %>% unique()
  order_targets <- intersect(order_targets, rownames(active_ligand_target_links))
  active_ligand_target_links.debug <<- active_ligand_target_links
  order_targets.debug <<- order_targets
  order_ligands.debug <<- order_ligands
  vis_ligand_target <- active_ligand_target_links[order_targets, order_ligands] %>% t()
  colnames(vis_ligand_target) <- make.names(colnames(vis_ligand_target))
  gene.unexplained <- setdiff(gene.oi, colnames(active_ligand_target_links))
  vis_ligand_target.debug <<- vis_ligand_target
  vis_ligand_target[vis_ligand_target > 0.01] <- 0.01
  
  # ligand pearson
  ligand_pearson_matrix <- ligand_activities %>%
    select(pearson) %>%
    as.matrix() %>%
    magrittr::set_rownames(ligand_activities$test_ligand)
  
  vis_ligand_pearson <- ligand_pearson_matrix[order_ligands, ] %>%
    as.matrix(ncol = 1) %>%
    magrittr::set_colnames("Pearson")
  vis_ligand_pearson.debug <<- vis_ligand_pearson
  vis_ligand_pearson[vis_ligand_pearson > pearson.max] <- pearson.max
  
  # ligand target
  lr_network_top <- lr_network %>%
    filter(from %in% best_upstream_ligands & to %in% gene.bg) %>%
    distinct(from, to)
  best_upstream_receptors <- lr_network_top %>%
    pull(to) %>%
    unique()
  lr_network_top_df <- weighted_networks$lr_sig %>%
    filter(from %in% best_upstream_ligands & to %in% best_upstream_receptors)
  lr_network_top_df <- lr_network_top_df %>% spread("from", "weight", fill = 0)
  lr_network_top_matrix <- lr_network_top_df %>%
    select(-to) %>%
    as.matrix() %>%
    magrittr::set_rownames(lr_network_top_df$to)
  
  dist_receptors <- dist(lr_network_top_matrix, method = "binary")
  hclust_receptors <- hclust(dist_receptors, method = "ward.D2")
  order_receptors <- hclust_receptors$labels[hclust_receptors$order]
  
  dist_ligands <- dist(lr_network_top_matrix %>% t(), method = "binary")
  hclust_ligands <- hclust(dist_ligands, method = "ward.D2")
  order_ligands_receptor <- hclust_ligands$labels[hclust_ligands$order]
  
  vis_ligand_receptor_network <- lr_network_top_matrix[order_receptors, order_ligands_receptor]
  
  p_ligand_pearson <- vis_ligand_pearson %>% make_heatmap_ggplot("Prioritized ligands", "Ligand activity",
                                                                 color = brewer.pal(9, "Oranges")[6], legend_position = "top",
                                                                 x_axis_position = "top",
                                                                 legend_title = "Pearson correlation coefficient\ntarget gene prediction ability)"
  )
  p_ligand_pearson <- p_ligand_pearson + theme(legend.key.width = unit(2, "cm"), axis.text.y = element_text(face = "italic", size = 12, color = "black"))
  ggsave(file = sprintf("%s.ligand_pearson.pdf", out.prefix), width = width.pearson, height = height)
  
  # ligand target
  p_ligand_target_network <- vis_ligand_target %>%
    make_heatmap_ggplot("Prioritized ligands", "genes in receiver cells",
                        color = "#602ca3", legend_position = "top",
                        x_axis_position = "top",
                        legend_title = "Regulatory potential"
    ) +
    theme(axis.text.x = element_text(face = "italic", size = 12), legend.key.width = unit(2, "cm"))
  ggsave(file = sprintf("%s.ligand_target.pdf", out.prefix), width = width.target, height = height)
  
  # ligand combine
  figures_without_legend <- plot_grid(
    p_ligand_pearson +
      theme(legend.position = "none", axis.ticks = element_blank()) +
      theme(axis.title.x = element_text()),
    p_ligand_target_network + theme(
      legend.position = "none",
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks = element_blank()
    ),
    align = "h", nrow = 1,
    rel_widths = rel_widths,
    rel_heights = c(
      nrow(vis_ligand_pearson),
      nrow(vis_ligand_target) + 3
    )
  )
  legends <- plot_grid(as_ggplot(get_legend(p_ligand_pearson)),
                       as_ggplot(get_legend(p_ligand_target_network)),
                       nrow = 2, align = "h"
  )
  pp <- plot_grid(figures_without_legend, legends, rel_heights = comb.rel.height, nrow = 2, align = "hv")
  ggsave(file = sprintf("%s.comb.pdf", out.prefix), pp, width = width.comb, height = height)
}


##############################################
#############processing genelist_human_endoMT
setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/tumor/nichenet/')
DElist <- read.csv('../Markers_top100_with_LogFC.csv',row.names = 1)
head(DElist)

anno <- read.csv('../tumor_0612_anno_all_metadata.csv',row.names = 1)
anno <- anno[!duplicated(anno$leiden),]
head(anno)

gene_cols <- grep("_n$", colnames(DElist), value = TRUE)
DElist.ls <- lapply(gene_cols, function(cl){
  na.omit(DElist[[cl]])
})

cluster_ids <- gsub("_n$", "", gene_cols)
map_table <- anno %>% distinct(leiden, tumor_cell_type)
names(DElist.ls) <- map_table$tumor_cell_type[match(cluster_ids, paste0("X", map_table$leiden))]
str(DElist.ls, max.level = 1)

clusters <- names(DElist.ls)

background <- unique(unlist(DElist.ls))
length(background) #858

#####
organism <- "human"
figdir <- '/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/tumor/nichenet/'

for (i in 1:length(clusters)) {
  gene.oi <- DElist.ls[[clusters[i]]]
  gene.bg <- background
  
  ligand_activities <- getNichenet(
    gene.oi = gene.oi,
    gene.bg = gene.bg,
    out.prefix = sprintf("%s/%s.nichenet", figdir, clusters[i])
  )
  plotNichenet(gene.oi, gene.bg,
               out.prefix = sprintf("%s/%s.nichenet", figdir, clusters[i]),
               ligand_activities = ligand_activities, n.top = 20,
               width.target = 13.1,
               width.pearson = 1.3,
               width.comb = 19, height = 6
  )
}
####capllary dir

#############processing genelist_mouse_endoMT
setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/nichenet/')
DElist <- read.csv('../stromal_filtered_markers.csv',row.names = 1)
head(DElist)
DElist <- DElist %>%
  group_by(cluster) %>%
  top_n(100, avg_log2FC) %>%
  arrange(cluster, desc(avg_log2FC))

cell <- readRDS('../stromal_filtered.rds')
anno <- cell@meta.data
anno <- anno[!duplicated(anno$seurat_clusters),]

DElist.ls <- split(DElist$gene, DElist$cluster)
map_table <- anno %>% distinct(seurat_clusters, cell_type)
names(DElist.ls) <- map_table$cell_type[
  match(names(DElist.ls), map_table$seurat_clusters)
]
background <- unique(unlist(DElist.ls))

clusters <- names(DElist.ls)

str(DElist.ls, max.level = 1)
length(background)#900

####
organism <- "mouse"
figdir <- '/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/CDX/nichenet/'
for (i in 1:length(clusters)) {
  gene.oi <- DElist.ls[[clusters[i]]]
  gene.bg <- background
  
  ligand_activities <- getNichenet(
    gene.oi = gene.oi,
    gene.bg = gene.bg,
    out.prefix = sprintf("%s/%s.nichenet", figdir, clusters[i])
  )
  plotNichenet(gene.oi, gene.bg,
               out.prefix = sprintf("%s/%s.nichenet", figdir, clusters[i]),
               ligand_activities = ligand_activities, n.top = 10,
               width.target = 13.1,
               width.pearson = 1.3,
               width.comb = 19, height = 6
  )
}





















