setwd('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/endoMT-adult_tumor/ICELLNET/')

library(BiocGenerics)
library("org.Hs.eg.db")
library("hgu133plus2.db")
library(jetset)
library(ggplot2)
library(dplyr)
library(tidyr)
library(Matrix)
library(icellnet)
library(gridExtra)

####
cc_levels <- c("endoMT-like_adult", "endoMT-like_tumor")
partners <- c("Epith","Mono","Macroph","pDC","DC2","DC1","NK","Neutrop",
              "CD4 T cell","CD8 T cell","Treg","B cell","Endoth","SMC")
PC.col <- c(
  "Epith"="#C37B90","Mono"="#ff962c","Macroph"="#ff962c","pDC"="#ff962c",
  "DC1"="#ff962c","DC2"="#ff962c","NK"="#ff962c","Neutrop"="#ff962c",
  "CD4 T cell"="#5EA9C3","CD8 T cell"="#5EA9C3","Treg"="#5EA9C3","B cell"="#5EA9C3",
  "Endoth"= "#88b04b",  
  "SMC" = "#B39C72"
  
)


db=as.data.frame(read.csv(curl::curl(url="https://raw.githubusercontent.com/soumelis-lab/ICELLNET/master/data/ICELLNETdb.tsv"), sep="\t",header = T, check.names=FALSE, stringsAsFactors = FALSE, na.strings = ""))
db.name.couple <- name.lr.couple(db, type = "Family")

#####load partner cell types from Human Primary Cell Atlas dataset
#download PC.data.all and PC.target.all objects from the github and open them on your Rstudio session - adapt path if needed
PC.data.all=as.data.frame(read.csv("./PC.data.all.csv", sep=",", header = T, check.names=FALSE, stringsAsFactors = FALSE, na.strings = ""))
rownames(PC.data.all)=PC.data.all$ID
PC.target.all=as.data.frame(read.csv("./PC.target.all.csv", sep=",",header = T, check.names=FALSE, stringsAsFactors = FALSE, na.strings = ""))

PC.target = PC.target.all[which(PC.target.all$Class%in%partners | PC.target.all$Class%in%partners),c("ID","Class","Cell_type")]
PC.data = PC.data.all[,PC.target$ID,drop=FALSE]

### Convert the gene symbol to affy ID 
PC.affy.probes <- as.data.frame(PC.data[, 1:min(2, ncol(PC.data)), drop = FALSE])
PC.affy.probes$ID <- rownames(PC.data)

db_affy = db.hgu133plus2(db,PC.affy.probes) # creation of a new db2 database with AffyID instead of gene symbol

##Gene scaling of the partner cell dataset
PC.data.scaled <- gene.scaling(data = PC.data, n = 18, db = db_affy)


####################################################
######Load central cell: transcriptomic profiles
# Central cell data file (processed gene expression matrix)
tumor <- readRDS('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/tumor/traj_endoMT/downsampled_tumor.rds')
adult <- readRDS('/media/ggj/Guo-4T-U/zgd/endo_stromal_atlas/all_data/TYPE/adult/traj_endoMT/downsampled_adult.rds')

tumor$merged_cell_type <- paste(tumor$tumor_cell_type,'tumor',sep ='_')
adult$merged_cell_type <- paste(adult$adult_cell_type,'adult',sep ='_')
tumor$merged_main_cell_type <- paste(tumor$tumor_main_cell_type,'tumor',sep ='_')
adult$merged_main_cell_type <- paste(adult$adult_main_cell_type,'adult',sep ='_')

merged_all <- merge(adult,tumor)
table(merged_all$merged_cell_type)

merged <- subset(merged_all,subset=merged_cell_type %in% cc_levels)
table(merged$merged_cell_type)

Idents(merged) <- merged$merged_cell_type

#####filter.perc
avg.clean <- sc.data.cleaning(object = merged, db = db, filter.perc = 2, save_file = FALSE, force.file = TRUE)
CC.avg.scaled <- as.data.frame(gene.scaling(as.data.frame(avg.clean), n = 1, db = db))

CC.avg.adult <- as.data.frame(CC.avg.scaled[, cc_levels[1], drop = FALSE])
CC.avg.tumor <- as.data.frame(CC.avg.scaled[, cc_levels[2], drop = FALSE])

############
score.adult <- icellnet.score(
  direction = "out",
  PC.data   = PC.data.scaled,
  CC.data   = CC.avg.adult,
  PC.target = PC.target,
  PC        = partners,
  CC.type   = "RNAseq",
  PC.type   = "Microarray",
  db        = db
)
score.tumor <- icellnet.score(
  direction = "out",
  PC.data   = PC.data.scaled,
  CC.data   = CC.avg.tumor,
  PC.target = PC.target,
  PC        = partners,
  CC.type   = "RNAseq",
  PC.type   = "Microarray",
  db        = db
)

#######
################################
score1 <- as.data.frame(score.adult[[1]])
score2 <- as.data.frame(score.tumor[[1]])
lr1    <- score.adult[[2]]
lr2    <- score.tumor[[2]]

Scores <- cbind(score1, score2)
colnames(Scores) <- c(cc_levels[1], cc_levels[2])
print(Scores)

## -----------------------
ymax <- round(max(Scores)) + 1
scale_range <- c(round(min(Scores)) - 1, ymax)

unique_families   <- sort(unique(db$Family))
print(head(unique_families, 30))

my.family <- c(
  "Growth factor",
  "Cytokine",
  "Chemokine",
  "Notch pathway",
  "Wnt pathway",
  "ECM interaction",
  "Cell adhesion",
  "Innate immune",
  "Checkpoint",
  "HLA recognition"
)

family.col <- c(
  "Growth factor"   = "#6F93C3", 
  "Cytokine"        = "#A37FA3",  
  "Chemokine"       = "#8DB9C7", 
  "Notch pathway"   = "#B39C72",  
  "Wnt pathway"     = "#86A67A",  
  "ECM interaction" = "#C1A7A1",  
  "Cell adhesion"   = "#9FA6B3",  
  "Innate immune"   = "#C3B98E",  
  "Checkpoint"      = "#8BA39B",  
  "HLA recognition" = "#B4A2C0", 
  "other"           = "#BDBDBD"   
)

LR.family.score(lr=lr1, db.couple=db.name.couple, plot=NULL) # table of contribution of each family of molecule to the scores
LR.family.score(lr=lr1, db.couple=db.name.couple, plot="heatmap", title="family_contrib_adult") #display heatmap

LR.family.score(lr=lr2, db.couple=db.name.couple, plot=NULL) # table of contribution of each family of molecule to the scores
LR.family.score(lr=lr2, db.couple=db.name.couple, plot="heatmap", title="family_contrib_tumor") #display heatmap

pdf("family_contrib_adult_tumor.pdf", width = 8, height = 6)
LR.family.score(lr=lr1, db.couple=db.name.couple, plot="heatmap", title="family_contrib_adult")
LR.family.score(lr=lr2, db.couple=db.name.couple, plot="heatmap", title="family_contrib_tumor")
dev.off()

##########################
fam.adult <- LR.family.score(lr = lr1, db.couple = db.name.couple, plot = NULL)
fam.tumor <- LR.family.score(lr = lr2, db.couple = db.name.couple, plot = NULL)

common_fam <- intersect(rownames(fam.adult), rownames(fam.tumor))
common_pc  <- intersect(colnames(fam.adult), colnames(fam.tumor))

fam.adult2 <- fam.adult[common_fam, common_pc, drop = FALSE]
fam.tumor2 <- fam.tumor[common_fam, common_pc, drop = FALSE]

fam.diff <- fam.tumor2 - fam.adult2

library(ComplexHeatmap)
library(circlize)

max_abs <- max(abs(fam.diff), na.rm = TRUE)

col_fun <- colorRamp2(
  c(-max_abs, 0, max_abs),
  c("#b3cde3", "#ffffff", "#fbb4ae")  # soft blue, white, soft red
)

ht <- Heatmap(
  fam.diff,
  name = "Δ proportion\n(Tumor - Adult)",   
  col  = col_fun,
  column_title = "Tumor vs Adult: change in LR family contribution",
  row_title    = "Ligand–receptor family",
  column_title_side = "top",
  heatmap_legend_param = list(
    title  = "Tumor - Adult\nΔ proportion",
    at     = c(-max_abs, 0, max_abs),
    labels = c("lower in tumor", "no change", "higher in tumor")
  )
)

draw(ht)
pdf('family_change_tumor_vs_adult.pdf',width = 8,height = 8)
draw(ht)
dev.off()

#############################################################
####################LR pair
############################################################
## Balloon plot
############################################################
lr_ind=cbind(lr1[,"SMC"],lr2[,"SMC"])
colnames(lr_ind)=c("endoMT-like_adult", "endoMT-like_tumor")
balloon=icellnet::LR.balloon.plot(lr = lr_ind, sort.by="var", thresh = 25, topn=30, db.name.couple=db.name.couple, title="SMC", family.col=family.col)
balloon

pdf('topLR_paris_SMC.pdf',width = 8,height = 10)
balloon
dev.off()

###############################pvalue
# Comparison of the communication scores obtained from the endoMT-like and the different partner cells
pvalue1=icellnet.score.pvalue(direction="out", PC.data=PC.data.scaled, CC.data= CC.avg.tumor,
                              PC.target = PC.target,PC=partners, CC.type = "RNAseq",PC.type = "Microarray",
                              db = db,  between="cells", method="BH")[[1]]
pvalue.plot1=pvalue.plot(pvalue1, PC=partners)
pvalue.plot1

pvalue2=icellnet.score.pvalue(direction="out", PC.data=PC.data.scaled, CC.data= CC.avg.adult,
                              PC.target = PC.target,PC=partners, CC.type = "RNAseq",PC.type = "Microarray",
                              db = db,  between="cells", method="BH")[[1]]
pvalue.plot2=pvalue.plot(pvalue2, PC=partners)
pvalue.plot2

pdf('pvalue_tumor_and_adult.pdf',width = 8,height = 8)
pvalue.plot1
pvalue.plot2
dev.off()

######################
library(Seurat)

features_ligand <- c( "CCL11","COL10A1","COL11A1","CXCL16","TGFB1",
                      "EFNA2","COL8A2","HBEGF","NECTIN2","IGF2")

p1 <- DotPlot(merged_all,
        features = features_ligand,
        group.by = "merged_cell_type") + RotatedAxis()
p1

pdf('ligands_in_seurat.pdf',width = 10,height = 8)
p1
dev.off()


