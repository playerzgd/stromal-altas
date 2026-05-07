setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/merged/CoVarNet/adult/major_changed/')
library(Seurat)
library(CoVarNet)

meta <- read.csv('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/adult/adult_0612_anno_all_metadata.csv',row.names = 1)

###
##################################################################################dev
dim(meta)#600006

######filter samples
rt_sp <- names(table(meta$sample_uniq))[table(meta$sample_uniq) >= 100]
meta <- meta[meta$sample_uniq %in% rt_sp, ]

dim(meta)#590515

#####cell subset frequency matrix
##meta$adult_main_cell_type
table(meta$adult_main_cell_type)
meta$adult_main_cell_type[meta$adult_main_cell_type=='endoMT-like'] <- 'endothelial'
meta$adult_main_cell_type[meta$adult_main_cell_type=='mural cell'] <- 'fibroblast'

meta$sampleID <- meta$sample_uniq
meta$majorCluster <- meta$adult_main_cell_type
meta$subCluster <- meta$adult_cell_type

length(unique(meta$adult_cell_type))#17
length(unique(meta$adult_main_cell_type))#2
mat_fq_raw<-freq_calculate(meta)
mat_fq_norm<-freq_normalize(mat_fq_raw,normalize="minmax")
dim(mat_fq_norm)

###Performing NMF decomposition on frequency matrix
res <- nmf(mat_fq_norm, rank = 2:20, method = "nsNMF", seed = rep(123456, 6), .options = "vp")
p <- plot(res)
p

pdf('NMF_rank.pdf',width = 12,height = 8)
p
dev.off()

K=12
NMF_K12<-nmf(mat_fq_norm, K, method = "nsNMF", seed = rep(77, 6), nrun = 30)

colnames(basis(NMF_K12))=c("CM01","CM02","CM03","CM04","CM05","CM06","CM07","CM08","CM09","CM10","CM11","CM12")
rownames(coef(NMF_K12))=c("CM01","CM02","CM03","CM04","CM05","CM06","CM07","CM08","CM09","CM10","CM11","CM12")

#####Visualizing characteristics of CMs
##heatmap
p <- gr.weight_all(NMF_K12)
p
pdf('celltype_weights_in_modules.pdf',width = 8,height = 5)
p
dev.off()


##subsets
p <- gr.weight_top(NMF_K12,num=15)
p
pdf('top_celltype_in_modules.pdf',width = 12,height = 8)
p
dev.off()


#####Visualizing the distribution of CMs across samples
h<-coef(NMF_K12)
max_cm <- apply(h, 2, function(x) rownames(h)[which.max(x)])
max_cm<-gsub("CM", "CMT",max_cm)
max_cm[1:10]

##The heatmap displays CMs activity profiles across tissues. 
##Each sample is assigned a dominant CM, and all samples are ordered by their CM identities and tissue types.
colnames(meta)

######CMT
gr.distribution(NMF_K12,meta=meta,group='tissue')
pdf('CM_samples.pdf',width = 8,height = 6)
gr.distribution(NMF_K12,meta=meta,group='tissue')
dev.off()

##gr.distribution()
group <- 'tissue'
nmf_res <- NMF_K12
h = scoef(nmf_res)
sorted_rownames <- order(rownames(h))
h <- h[sorted_rownames, ]
id <- apply(h, MARGIN = 2, FUN = which.max)
meta_sp <- meta[!duplicated(meta$sampleID), ]
rownames(meta_sp) <- meta_sp$sampleID
meta_sp <- meta_sp[colnames(h), ]
meta_sp$CMT <- sprintf("CMT%02d", 1:nrow(h))[id]
meta_sp <- meta_sp[order(meta_sp$CMT, meta_sp[, group]), ]
h = h[, rownames(meta_sp)]
CMTnames <- gsub("CM", "CMT", rownames(h))
colors <- colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(nrow(h))
colors = colors[1:nrow(h)]
names(colors) = CMTnames
ann_top <- ComplexHeatmap::HeatmapAnnotation(CMT = meta_sp$CMT, 
                                             Group = meta_sp[, group], col = list(CMT = colors), 
                                             border = TRUE, annotation_name_side = "left", annotation_name_gp = grid::gpar(fontsize = 6), 
                                             annotation_legend_param = list(legend_direction = "horizontal", 
                                                                            ncol = 2, labels_gp = grid::gpar(fontsize = 6), 
                                                                            title_gp = grid::gpar(fontsize = 6), grid_width = unit(3, 
                                                                                                                                   "mm"), grid_height = unit(2, "mm")))
ht <- ComplexHeatmap::Heatmap(h, width = unit(3, "in"), 
                              height = unit(1.5, "in"), name = "CM abundance", border = TRUE, 
                              show_column_names = FALSE, row_names_side = "left", 
                              cluster_rows = FALSE, cluster_columns = FALSE, row_names_gp = grid::gpar(fontsize = 6), 
                              column_title = "CM abundance in samples", column_title_gp = grid::gpar(fontsize = 8), 
                              col = circlize::colorRamp2(seq(0, 0.5, length.out = 4), 
                                                         viridis::viridis(4)), top_annotation = ann_top, 
                              heatmap_legend_param = list(legend_direction = "horizontal", 
                                                          color_bar = "continuous", title_position = "lefttop", 
                                                          labels_gp = grid::gpar(fontsize = 6), title_gp = grid::gpar(fontsize = 6), 
                                                          grid_height = unit(3, "mm")))
ComplexHeatmap::draw(ht, heatmap_legend_side = "bottom", 
                     annotation_legend_side = "right", merge_legends = FALSE,)

pdf('CM_samples.pdf',width = 8,height = 6)
ComplexHeatmap::draw(ht, heatmap_legend_side = "bottom", 
                     annotation_legend_side = "right", merge_legends = FALSE,)
dev.off()

saveRDS(h,"NMF_h.rds")
saveRDS(meta_sp,'meta_sp.rds')

###Specifically correlated subset pairs
cor_pair<-pair_correlation(mat_fq_raw,method="pearson")
# saveRDS(cor_pair,"./result/cor_pair.rds")
head(cor_pair)

#####Interconnecting co-occurring nodes via specifically correlated edges to construct CM networks
top_n=10
source('../cm_network_new.R')
network<-cm_network_new(NMF_K12,cor_pair,top_n,corr=0.2,fdr=0.05)

each<-network$each
gr.igraph_each(each,Layout=layout_in_circle) 

pdf('network_CM.pdf',width = 15,height =6)
gr.igraph_each(each,Layout=layout_in_circle) 
dev.off()


global<-network$global
par(plt=c(0,1,0,1),fig = c(0,1,0,1))
gr.igraph_global(global,Layout=layout_with_fr)

pdf('network_global.pdf',width = 10,height = 8)
gr.igraph_global(global,Layout=layout_with_fr)
dev.off()

head(network$filter)
saveRDS(network,"./network.rds")


