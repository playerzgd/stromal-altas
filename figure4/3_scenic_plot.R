rm(list=ls())
library(Seurat)
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(dplyr)
library(KernSmooth)
library(RColorBrewer)
library(plotly)
library(gridExtra)
library(BiocParallel)
library(grid)
library(ComplexHeatmap)
library(data.table)
library(scRNAseq)
library(patchwork)
library(ggplot2) 
library(stringr)
library(circlize)

setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/endoMT-adult_tumor/endoMT_SCENIC/')
#### 1.out_SCENIC.loom
pyScenicLoomFile <- file.path(getwd(), "out_SCENIC.loom")
loom <- open_loom(pyScenicLoomFile) 

regulons_incidMat <- get_regulons(loom, column.attr.name="Regulons")
 
regulons <- regulonsToGeneLists(regulons_incidMat)
regulonAUC <- get_regulons_AUC(loom,column.attr.name='RegulonsAUC')
regulonAucThresholds <- get_regulon_thresholds(loom)
tail(regulonAucThresholds[order(as.numeric(names(regulonAucThresholds)))])

embeddings <- get_embeddings(loom)  
close_loom(loom)

#### 2.SeuratData
tumor <- readRDS('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/tumor/traj_endoMT/downsampled_tumor.rds')
adult <- readRDS('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/adult/traj_endoMT/downsampled_adult.rds')

tumor$merged_cell_type <- paste(tumor$tumor_cell_type,'tumor',sep ='_')
adult$merged_cell_type <- paste(adult$adult_cell_type,'adult',sep ='_')
merged <- merge(adult,tumor)
table(merged$merged_cell_type)

seurat.data <- merged

sub_regulonAUC <- regulonAUC[,match(colnames(seurat.data),colnames(regulonAUC))]
seurat.data@meta.data = cbind(seurat.data@meta.data ,t(sub_regulonAUC@assays@data$AUC))




####################################################RSS
#########################################
rss<-calcRSS(AUC=getAUC(sub_regulonAUC),cellAnnotation=seurat.data@meta.data$merged_cell_type)
rssPlot <- plotRSS(rss)
rssPlot$plot

p1 <- plotRSS_oneSet(rss,'endoMT-like_adult')
p2 <- plotRSS_oneSet(rss,'endoMT-like_tumor')
grid.arrange(p1, p2, ncol = 2) 

##
# Split the cells by cluster:
selectedResolution <- "celltype" # select resolution
cellTypes <- data.frame(row.names = colnames(seurat.data), 
                        celltype = seurat.data$merged_cell_type)
cellsPerGroup <- split(rownames(cellTypes), 
                       cellTypes[,selectedResolution])

# remove extened regulons
sub_regulonAUC <- sub_regulonAUC[onlyNonDuplicatedExtended(rownames(sub_regulonAUC)),] 
dim(sub_regulonAUC)

# Calculate average expression:
regulonActivity_byGroup <- sapply(cellsPerGroup,
                                  function(cells) 
                                    rowMeans(getAUC(sub_regulonAUC)[,cells]))

# Scale expression. 
regulonActivity_byGroup_Scaled <- t(scale(t(regulonActivity_byGroup),
                                          center = T, scale=T)) 

dim(regulonActivity_byGroup_Scaled)
#[1] 402  13
regulonActivity_byGroup_Scaled=na.omit(regulonActivity_byGroup_Scaled)

#regulonActivity_byGroup_Scaled
p6<-Heatmap(
  regulonActivity_byGroup_Scaled,
  name                         = "z-score",
  col                          = colorRamp2(seq(from=-2,to=2,length=11),rev(brewer.pal(11, "Spectral"))),
  show_row_names               = TRUE,
  show_column_names            = TRUE,
  row_names_gp                 = gpar(fontsize = 6),
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  row_title_rot                = 0,
  cluster_rows                 = TRUE,
  cluster_row_slices           = FALSE,
  cluster_columns              = FALSE)
p6
pdf("TF.activity.heatmap.pdf",width = 14,height = 27);p6;dev.off()


###############################################################################################AUC
###################################
auc <- getAUC(sub_regulonAUC)
pheatmap::pheatmap(auc, show_colnames = F) 

auc_avg <- data.frame(t(auc))
auc_avg[,"group"] <- seurat.data@meta.data$merged_cell_type
auc_avg <- auc_avg %>%
  group_by(group) %>%
  summarise_all(mean)
auc_avg <- as.data.frame(auc_avg)
rownames(auc_avg ) <- auc_avg$group
colnames(auc_avg) <- c("group",rownames(auc)) 

top_reg <- c("JDP2(+)","GLI3(+)","CEBPD(+)","PPARG(+)","HOXC9(+)","RUNX1(+)","RARG(+)","MSC(+)","SOX4(+)")
auc_avg_sub <- auc_avg[c("endoMT-like_adult","endoMT-like_tumor"),top_reg]
pheatmap::pheatmap(t(auc_avg_sub), show_colnames = T, cluster_rows = F, cluster_cols = F,scale = "row") 

##############dotplot
####### ΔAUC = meanAUC_adult − meanAUC_tumor，“adult high”（ΔAUC>0）与“tumor high”（ΔAUC<0）
#######“adult high”， score_adult = ΔAUC × RSS_adult
#######“tumor high”，score_tumor = |ΔAUC| × RSS_tumor
#######top10 TFs
library(dplyr)
library(tidyr)
library(ggplot2)
library(viridis)

g1 <- "endoMT-like_adult"
g2 <- "endoMT-like_tumor"
top_k <- 10

keep_pos <- grepl("\\(\\+\\)$", rownames(auc))
if (any(keep_pos)) {
  auc <- auc[keep_pos, , drop=FALSE]
}

# RSS 
rss_mat <- as.data.frame(rss)
rss_mat <- rss_mat[rownames(auc), , drop=FALSE]

# AUC
grp <- seurat.data$merged_cell_type
cells_g1 <- which(grp == g1)
cells_g2 <- which(grp == g2)
mean_auc_g1 <- rowMeans(auc[, cells_g1, drop=FALSE], na.rm=TRUE)
mean_auc_g2 <- rowMeans(auc[, cells_g2, drop=FALSE], na.rm=TRUE)

df <- tibble::tibble(
  regulon = rownames(auc),
  meanAUC_g1 = mean_auc_g1[rownames(auc)],
  meanAUC_g2 = mean_auc_g2[rownames(auc)],
  deltaAUC   = meanAUC_g1 - meanAUC_g2,           
  RSS_g1     = rss_mat[rownames(auc), g1],
  RSS_g2     = rss_mat[rownames(auc), g2]
)

# Top10 TFs
# “adult high”： score_adult = ΔAUC * RSS_g1
df_adult <- df %>% filter(deltaAUC > 0) %>%
  mutate(score = deltaAUC * pmax(RSS_g1, 0)) %>%
  arrange(desc(score)) %>% slice_head(n = top_k)

# tumor high”： score_tumor = |ΔAUC| * RSS_g2
df_tumor <- df %>% filter(deltaAUC < 0) %>%
  mutate(score = abs(deltaAUC) * pmax(RSS_g2, 0)) %>%
  arrange(desc(score)) %>% slice_head(n = top_k)

top_regs <- unique(c(df_adult$regulon, df_tumor$regulon))

# dotplot
plot_df <- df %>%
  filter(regulon %in% top_regs) %>%
  transmute(regulon, group = list(c(g1, g2))) %>% unnest(group) %>%
  left_join(df %>% select(regulon, meanAUC_g1, meanAUC_g2, RSS_g1, RSS_g2), by = "regulon") %>%
  mutate(AUC = ifelse(group == g1, meanAUC_g1, meanAUC_g2),
         RSS = ifelse(group == g1, RSS_g1, RSS_g2))

axis_order <- c(df_adult$regulon, df_tumor$regulon)
plot_df$regulon <- factor(plot_df$regulon, levels = axis_order)

p <- ggplot(plot_df, aes(x = regulon, y = group, size = AUC, color = RSS)) +
  geom_point() +
  scale_size(range = c(3, 11), name = "Mean AUC") +
  scale_color_viridis(name = "RSS", option = "magma") +
  labs(
    x = "TF (regulon)",
    y = "Cell type",
    title = "Differential TFs (Top10 per group)",
    subtitle = "Selection = group-specific score (adult: ΔAUC×RSS_adult; tumor: |ΔAUC|×RSS_tumor)"
  ) +
  theme_classic(base_size = 13) +                
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.key.width = unit(0.9, "cm"),
    legend.box = "vertical",
    plot.subtitle = element_text(size = 11)
  )
pdf('dotplot_10.pdf',width = 14,height = 8)
p
dev.off()



#################################cytoscape
library(reshape2)
library(dplyr)
library(tidyr)

edges <- melt(regulons)                        # value=gene, L1=regulon
colnames(edges) <- c("to","from")
edges_top <- unique(na.omit(edges[edges$from %in% top_regs, ]))

## 2)  DEG.A （>0=tumor_up；<0=adult_up）
DEG.A$gene <- rownames(DEG.A)
deg_tag <- DEG.A %>%
  select(gene, avg_log2FC) %>%
  mutate(change = case_when(
    avg_log2FC >  0 ~ "tumor_up",
    avg_log2FC <  0 ~ "adult_up",
    TRUE            ~ "unknown"
  ))

# keep genes only in DEG.A 
edges_top_deg <- edges_top %>%
  inner_join(deg_tag, by = c("to" = "gene"))

## import csv
write.csv(edges_top_deg[, c("from","to")], "tf_gene_deg.csv", row.names = FALSE,quote= F)

label_gene <- edges_top_deg %>% select(gene = to, change) %>% distinct()
write.csv(label_gene, "label_gene.csv", row.names = FALSE,quote= F)

fc_gene <- DEG.A %>% filter(gene %in% label_gene$gene) %>% select(gene, avg_log2FC)
write.csv(fc_gene, "fc_gene.csv", row.names = FALSE,quote= F)

edges_top_deg <- tibble::as_tibble(edges_top_deg)
tf_change_count <- edges_top_deg %>%
  dplyr::group_by(from, change) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = change, values_from = n, values_fill = 0) %>%
  dplyr::arrange(from)
write.csv(tf_change_count, "tf_change_count.csv", row.names = FALSE,quote= F)


################################target gene
########################################################################
suppressPackageStartupMessages({
  library(reshape2); library(tibble); library(dplyr); library(tidyr)
  library(ggplot2);  library(clusterProfiler); library(org.Hs.eg.db)
  library(Seurat)
})

## 1) top_regs  TFs
edges <- reshape2::melt(regulons); colnames(edges) <- c("to","from")
edges <- unique(stats::na.omit(edges))
edges_top <- edges %>% dplyr::filter(from %in% top_regs) %>% tibble::as_tibble()

## 2) TFs filter
SeuratObject::Idents(seurat.data) <- seurat.data$merged_cell_type
DEG.A <- Seurat::FindMarkers(
  seurat.data,
  ident.1 = "endoMT-like_tumor",
  ident.2 = "endoMT-like_adult",
  only.pos = FALSE
)
DEG.A$gene <- rownames(DEG.A)
if (!"avg_log2FC" %in% colnames(DEG.A) && "average_log2FC" %in% colnames(DEG.A)) {
  DEG.A$avg_log2FC <- DEG.A$average_log2FC
}
deg_tag <- DEG.A %>% tibble::as_tibble() %>%
  dplyr::select(gene, avg_log2FC) %>%
  dplyr::mutate(change = dplyr::case_when(
    avg_log2FC >  0 ~ "tumor_up",
    avg_log2FC <  0 ~ "adult_up",
    TRUE            ~ "unknown"
  ))

edges_top_deg <- edges_top %>%
  dplyr::inner_join(deg_tag %>% dplyr::select(gene, change), by = c("to" = "gene"))

tf_prop <- edges_top_deg %>%
  dplyr::group_by(from, change) %>% dplyr::summarise(n = dplyr::n(), .groups="drop") %>%
  tidyr::pivot_wider(names_from = change, values_from = n, values_fill = 0) %>%
  dplyr::mutate(
    adult_up = dplyr::coalesce(.data$adult_up, 0L),
    tumor_up = dplyr::coalesce(.data$tumor_up, 0L),
    total    = adult_up + tumor_up,
    prop_adult = dplyr::if_else(total>0, adult_up/total, 0),
    prop_tumor = dplyr::if_else(total>0, tumor_up/total, 0),
    group = dplyr::case_when(
      prop_adult >= 0.8 ~ "adult",
      prop_tumor >= 0.8 ~ "tumor",
      TRUE              ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(group)) %>%
  dplyr::select(TF = from, group)

## 3) GOBP
tf_targets_full <- edges_top %>%
  dplyr::group_by(from) %>%
  dplyr::summarise(targets = list(unique(to)), .groups = "drop")

enrich_tf <- function(tf, genes, top_n = 2){
  eg <- clusterProfiler::enrichGO(
    gene=genes, OrgDb=org.Hs.eg.db, keyType="SYMBOL",
    ont="BP", pAdjustMethod="BH", readable=TRUE, qvalueCutoff=1
  )
  if (is.null(eg)) return(NULL)
  df <- as.data.frame(eg); if (nrow(df)==0) return(NULL)
  df %>%
    dplyr::slice_min(order_by = p.adjust, n = top_n, with_ties = FALSE) %>%
    dplyr::transmute(TF=tf, Description=.data$Description, score=-log10(.data$p.adjust+1e-300))
}

enrich_list <- lapply(tf_prop$TF, function(tf){
  genes <- tf_targets_full$targets[[which(tf_targets_full$from==tf)]]
  enrich_tf(tf, genes)
})
enrich_top2 <- dplyr::bind_rows(enrich_list) %>%
  dplyr::inner_join(tf_prop, by = "TF") %>%   
  dplyr::group_by(TF) %>%
  dplyr::mutate(rank = dplyr::row_number(dplyr::desc(score))) %>%  
  dplyr::ungroup()

## 4) plotting
library(dplyr)
library(ggplot2)

enrich_top2 <- enrich_top2 %>%
  group_by(TF) %>%
  slice_max(order_by = score, n = 2, with_ties = FALSE) %>%
  arrange(TF, desc(score)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

fill_colors <- c(adult="#1f77b4", tumor="#e74c3c")
pd <- position_dodge2(width = 0.7, preserve = "single")

max_s      <- max(enrich_top2$score, na.rm = TRUE)
label_pad  <- max(0.9, 0.20 * max_s)    
label_y_r1 <- -label_pad * 0.45         
label_y_r2 <- -label_pad * 0.90         
enrich_top2$label_y <- ifelse(enrich_top2$rank == 1, label_y_r1, label_y_r2)

tf_order <- enrich_top2 %>%
  group_by(TF) %>% summarise(best = max(score), .groups = "drop") %>%
  arrange(best) %>% pull(TF)
enrich_top2$TF <- factor(enrich_top2$TF, levels = tf_order)

p <- ggplot(enrich_top2, aes(x = TF, y = score, fill = group)) +
  geom_col(aes(group = rank), position = pd, width = 0.6, color = NA) +
  geom_text(
    aes(y = label_y, label = Description, color = group, group = rank),
    position = pd, hjust = 0, vjust = 1, size = 3
  ) +
  scale_fill_manual(values = fill_colors, guide = "none") +
  scale_color_manual(values = fill_colors, guide = "none") +
  coord_flip(clip = "off") +
  scale_y_continuous(limits = c(-label_pad * 1.15, max_s * 1.05)) +
  labs(x = "TF", y = "-log10(FDR)",
       title = "Per-TF Top2 GO:BP (two bars per TF, labels below each bar)") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.y = element_text(size = 10),
    plot.margin = unit(c(10, 24, 80, 10), "pt") 
  )
p
ggsave("TF_Top2_GO_oneplot_labels_below_nowrap.pdf", p,
       width = 12, height = max(4, 0.5 * length(unique(enrich_top2$TF)) + 2))














