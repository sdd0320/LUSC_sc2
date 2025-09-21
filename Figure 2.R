#############################Figure 2A##################################################
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
rm(list=ls())


library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)

setwd("..")
scRNA_harmony=readRDS("sc_anno.rds")
Idents(scRNA_harmony)="celltype"
table(scRNA_harmony@meta.data$celltype)
scRNA_harmony=subset(scRNA_harmony,idents="Epithelial_cells")
########################################################################################################################
#BiocManager::install("infercnv")
library("infercnv")
getwd()
setwd("cnv/") 
pos=read.table("human.gene.positions")
pos1=distinct(pos,V7,.keep_all = TRUE)
rownames(pos1)=pos1$V7
pos2=select(pos1,V7,V2,V3,V4)
View(pos2)
write.table(pos2, 'geneLocate.txt', row.names=F, col.names=F, sep='\t')
scRNA_harmony$orig.ident <- gsub("^X", "", scRNA_harmony$orig.ident)
sample_info <- data.frame(
  sample_id = c(
    "2018jz23", "2018jz37", "2018jz21", "2018jz46", "2018jz60", "2018jz47", "2018jz36", "2018jz13",
    "2018jz11", "2018jz12", "2018jz38", "2018jz54", "2018jz61", "2018jz63", "2018jz14", "2018jz39",
    "LUSC01", "LUSC02", "LUSC03", "LUSC04", "LUSC05", "LUSC06", "LUSC07", "LUSC08", "LUSC09",
    "2018jz15", "2018jz16", "2018jz27", "2018jz4", "2018jz5",
    "AK2831", "AK2833", "AK2834", "AK3272", "AK3273", "AK3274",
    "AK4295", "AK4296", "AK4297", "AK4298", "AK576",
    "AK650", "AK651", "AK652", "AK653",
    "AK658", "AK659", "AK660", "AK661",
    "AK831", "AK832", "AK833", "AK834"
  ),
  tissue_type = c(
    1, 1, 1, 1, 0, 0, 0, 0,
    1, 1, 1, 1, 0, 0, 0, 0,
    1, 1, 1, 1, 1, 1, 1, 1, 1,
    0, 1, 1, 1, 0,
    1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1,
    0, 0, 0, 0,
    1, 1, 1, 1,
    0, 0, 0, 0
  ),
  stringsAsFactors = FALSE
)


sample_info$tissue_label <- ifelse(sample_info$tissue_type == 1, "PT", "UN")

scRNA_harmony$tissue_origin <- sample_info$tissue_label[
  match(scRNA_harmony$orig.ident, sample_info$sample_id)
]
table(scRNA_harmony$tissue_origin)

stage_info <- data.frame(
  sample_id = c(
    "2018jz23", "2018jz37", "2018jz21", "2018jz46", "2018jz60", "2018jz47", "2018jz36", "2018jz13",
    "2018jz11", "2018jz12", "2018jz38", "2018jz54", "2018jz61", "2018jz63", "2018jz14", "2018jz39",
    "LUSC01", "LUSC02", "LUSC03", "LUSC04", "LUSC05", "LUSC06", "LUSC07", "LUSC08", "LUSC09",
    "2018jz15", "2018jz16", "2018jz27", "2018jz4", "2018jz5",
    "AK2831", "AK2833", "AK2834", "AK3272", "AK3273", "AK3274",
    "AK4295", "AK4296", "AK4297", "AK4298", "AK576",
    "AK650", "AK651", "AK652", "AK653",
    "AK658", "AK659", "AK660", "AK661",
    "AK831", "AK832", "AK833", "AK834"
  ),
  stage = c(
    "IVA", "IIIB", "IIIA", "IIA", "IVA", "IIIB", "IIIA", "IIA",
    "IB", "IIA", "IIIB", "IIIA", "IB", "IIA", "IIIB", "IIIA",
    "IVB", "IVB", "IVB", "IVB", "IVB", "IVB", "IVA", "IVA", "IVB",
    "IB", "IIIA", "IIIB", "IIB", "IIB",
    "IIB", "IIB", "IIB", "IIB", "IIB", "IIB",
    "IIB", "IIB", "IIB", "IIB", "IIB",
    "IB", "IB", "IB", "IB",
    "IB", "IB", "IB", "IB",
    "IIB", "IIB", "IIB", "IIB"
  ),
  stringsAsFactors = FALSE
)


merged_info <- merge(sample_info, stage_info, by = "sample_id")


merged_info$stage_group <- gsub("([IV]+).*", "\\1", merged_info$stage)


merged_info$stage_group_final <- ifelse(
  merged_info$tissue_label == "PT",
  merged_info$stage_group,
  "NORM"
)

scRNA_harmony$stage_group_final <- merged_info$stage_group_final[
  match(scRNA_harmony$orig.ident, merged_info$sample_id)
]
table(scRNA_harmony$stage_group_final, useNA = "ifany")


scRNA1=scRNA_harmony

exprMatrix <- as.matrix(GetAssayData(scRNA1, slot='counts'))
cellAnnota <- subset(scRNA1@meta.data, select='stage_group_final')
groupFiles='groupFiles.txt'
dim(exprMatrix)
write.table(cellAnnota,file =" groupFiles.txt",sep = '\t',col.names = F)

infercnv_obj = CreateInfercnvObject(raw_counts_matrix=exprMatrix,
                                    annotations_file=" groupFiles.txt",
                                    delim="\t",
                                    gene_order_file= "geneLocate.txt",
                                    ref_group_names="NORM")



infercnv_obj = infercnv::run(infercnv_obj,write_expr_matrix=T,
                             cutoff=0.1, # use 1 for smart-seq, 0.1 for 10x-genomics 
                             out_dir=  'cnv1/' ,  # dir is auto-created for storing outputs
                             cluster_by_groups=T,  
                             hclust_method="ward.D2",denoise=T,HMM=T, plot_steps=F,num_threads=35)




saveRDS(infercnv_obj,"infercnv.rds")


#################################################################
cnv_score_table = data.table::fread("cnv1/infercnv.observations.txt", 
                                    data.table = F) %>% 
  column_to_rownames(var = 'V1')



library(scales)
cnvScore <- function(data){
  data <- data %>% as.matrix() %>%
    t() %>% 
    scale() %>% 
    rescale(to=c(-1, 1)) %>% 
    t()
  
  cnv_score <- as.data.frame(colSums(data * data))
  return(cnv_score)
}

cnv_score <- cnvScore(cnv_score_table)
library(ggpubr)
# Combine CNV scores with cell type information
cnv_score <- cbind(cnv_score, cellAnnota[row.names(cnv_score),])
names(cnv_score) <- c('cnv_score', 'celltype')

color <- ggsci::pal_aaas()(10)


library(ggplot2)
library(ggridges)

ggplot(cnv_score, aes(x = cnv_score, y = celltype)) + geom_density_ridges()

ggplot(cnv_score, aes(x = cnv_score, y = celltype, fill = 0.5 - abs(0.5 - stat(ecdf)))) +
  stat_density_ridges(geom = "density_ridges_gradient", calc_ecdf = TRUE) +
  scale_fill_viridis_c(name = "Tail probability", direction = -1)+  
  theme_bw(base_size=10)+
  theme(axis.text = element_text(colour = 'black'))



#############################Figure 2B##################################################
library(devtools)
install_github("navinlabcode/copykat")
setwd("..")
setwd("copykat/")

table(scRNA_harmony$stage_group_final, useNA = "ifany")
Idents(scRNA_harmony)="orig.ident"
table(scRNA_harmony@active.ident)
scRNA_harmony <- NormalizeData(scRNA_harmony) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)
library(harmony)
system.time({scRNA_harmony <- RunHarmony(scRNA_harmony, group.by.vars = "orig.ident")})

ElbowPlot(object = scRNA_harmony, reduction = "pca", ndims = 30)
library(clustree)
scRNA_harmony <- FindClusters(scRNA_harmony, resolution = seq(0.1,1.5,by=0.1))##0.6
clustree(scRNA_harmony, prefix = "RNA_snn_res.")

scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.6)
scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = 1:20)
Idents(scRNA_harmony)="RNA_snn_res.0.6"
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', 
               '#E95C59', '#E59CC4', '#AB3282', '#BD956A', '#8C549C', 
               '#9FA3A8', '#E0D4CA',  '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175'
)
cluster_colors <- my36colors[1:22] 
DimPlot(scRNA_harmony,
        reduction = "umap",
        label = TRUE,
        cols = cluster_colors)


exprMatrix <- as.matrix(GetAssayData(scRNA_harmony, slot='counts'))
normal_cells <- rownames(scRNA_harmony@meta.data[scRNA_harmony$stage_group_final=="NORM",])

exp.rawdata <- exprMatrix
# Extract the "tissue_type" column from the metadata and use it as the "cell.line" value
cell.line_info <- scRNA_harmony@meta.data$tissue_origin
library(copykat)
rawmat=exp.rawdata
sam.name="Ep"
source("script.R")
copykat.test <- copykat1(rawmat=exp.rawdata, 
                         id.type="S", 
                         cell.line="cell.line_info", 
                         ngene.chr=5, 
                         win.size=25, 
                         KS.cut=0.15, 
                         sam.name="Ep", 
                         distance="euclidean", 
                         n.cores=30,reference.cells=normal_cells)
data <- read.table("Ep_copykat_prediction.txt", header = TRUE, sep = "\t")
pred.test <- data

scRNA_harmony@meta.data$copykat.pred <- pred.test$copykat.pred
Idents(scRNA_harmony)="copykat.pred"
table(scRNA_harmony$copykat.pred)
DimPlot(scRNA_harmony,
        group.by = "copykat.pred",
        label = TRUE,
        cols = c("diploid" = "#2166AC", "aneuploid" = "red3"))


#############################Figure 2C##################################################
setwd("..")
setwd("EP/")
Idents(scRNA_harmony)="RNA_snn_res.0.6"
features <- c(
  #AT1, Alveolar Type 1 epithelial cell, pneumocyte
  'AGER', 'RTKN2', 'CLIC5', 
  
  #AT2, Alveolar Type 2 epithelial cell
  'SFTPC', 'SFTPA1', 'SFTPA2',
  
  #Dividing
  'MKI67','CDK1',  'TOP2A', 
  
  #Ciliated
  'GSTA1', 'DTHD1', 'DCDC2B', 
  #Ciliated and Deuterosomal
  'PIFO', 'FOXJ1' , 'CCDC78',                      
  #Deuterosomal 
  'CDC20B', 'CDC20', 'FOXN4', 
  
  #Secretory_Club
  'SCGB3A2',  
  #Secretory_Goblet
  'MUC5AC', 'TSPAN8','CYP2F1',
  
  #SMG_Mucous, Sub-mucosal glands, mucous secreting cells
  'BPIFB2', 'MUC5B', 'TFF3',                     
  #SMG_Serous, Sub-mucosal glands, serous secreting cells
  'PRR4', 'LPO', 'PIP',
  #SMG_duct, Submucosal gland collecting duct columnar cells
  'CLU', 'PROM1', 'RARRES1',
  
  # SMG Basal, Basal cells of the sub-mucosal glands
  'PTK2B', 'MMP2', 'COL14A1',  
  
  #Basal and suprabasal
  'KRT5', 'TP63',  'S100A2',  
  #Basal airway epithelia
  'MMP10', 'KRT14', 'DLK2',  
  
  #Suprabasal
  'LY6D', 'PLAT','SERPINB4',                           
  
  #Brush
  'HEPACAM2', 'PLCG2', 'BIK', 
  
  #Neuroendocrine
  'CHGA', 'CALCA', 'ASCL1'  
  
)
features <- unique(features)
dp1 <- DotPlot(scRNA_harmony, features = features)			  
ggsave("dp1.pdf", plot = dp1, width = 30, height = 10)
scRNA_harmony <- RenameIdents(scRNA_harmony, 
                              "0" = "Basal", 
                              "1" = "AT2", 
                              "2" = "Basal", 
                              "3" = "Basal",
                              "4" = "Basal", 
                              "5" = "Basal", 
                              "6" = "Dividing", 
                              "7" = "Basal",
                              "8" = "Basal", 
                              "9" = "Ciliated", 
                              "10" = "Basal", 
                              "11" = "Club",
                              "12" = "Basal", 
                              "13" = "Basal", 
                              "14" = "Ciliated", 
                              "15" = "Basal", 
                              "16" = "Basal", 
                              "17" = "SMG_duct", 
                              "18" = "Dividing", 
                              "19" = "SMG_Serous", 
                              "20" = "SMG_Mucous", 
                              "21" = "Basal"
)
scRNA_harmony$celltype_ep=scRNA_harmony@active.ident
scRNA_harmony$celltype.1=scRNA_harmony@active.ident
setwd("..")
setwd("EP/")
saveRDS(scRNA_harmony,"ep.rds")
P4=DimPlot(scRNA_harmony, reduction = "umap", ,label = F)
setwd("..")
setwd("cnv/")
infercnv_obj=readRDS("infercnv.rds")
cnv_matrix <- infercnv_obj@expr.data
range(cnv_matrix)
cnv_score_per_cell <- apply(abs(cnv_matrix), 2, mean)
range(cnv_score_per_cell)
ref_cells <- unlist(infercnv_obj@reference_grouped_cell_indices)
norm_scores <- cnv_score_per_cell[ref_cells]
threshold <- mean(norm_scores) + 3 * sd(norm_scores)

cell_classification <- ifelse(cnv_score_per_cell > threshold, "tumor", "normal")


scRNA_harmony$CNV_based_class <- cell_classification

scRNA_harmony$inferCNV_score <- cnv_score_per_cell
setwd("..")
setwd("copykat/")
data <- read.table("Ep_copykat_prediction.txt", header = TRUE, sep = "\t")
scRNA_harmony$copykat_call <- data$copykat.pred

scRNA_harmony$tumor_status <- ifelse(
  scRNA_harmony$inferCNV_score > threshold | scRNA_harmony$copykat_call == "aneuploid",
  "Tumor", "Normal"
)
scRNA_harmony$zhushi <- ifelse(scRNA_harmony$tumor_status == "Tumor",
                               "Tumor",
                               as.character(scRNA_harmony$celltype_ep))


DimPlot(scRNA_harmony, group.by = "zhushi")



my9colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', 
              '#E59CC4', '#AB3282','#E95C59',"lightblue")

DimPlot(scRNA_harmony,
        reduction = "umap",
        group.by="zhushi",
        label = TRUE,
        cols = my9colors)




#############################Figure 2C##################################################
#read Ep_copykat_prediction.txt
setwd("..")
setwd("copykat/")
data <- read.table("Ep_copykat_prediction.txt", header = TRUE, sep = "\t")
scRNA_harmony$copykat_call <- data$copykat.pred

scRNA_harmony$tumor_status <- ifelse(
  scRNA_harmony$inferCNV_score > threshold | scRNA_harmony$copykat_call == "aneuploid",
  "Tumor", "Normal"
)
table(scRNA_harmony$tumor_status)
DimPlot(scRNA_harmony, group.by = "tumor_status")

##
setwd("..")
setwd("cnv")
scRNA_harmony <- readRDS("scRNA_cyto.rds")
nrow(scRNA_harmony@meta.data)
table(scRNA_harmony@meta.data$tumor_status)
scRNA=subset(scRNA_harmony,tumor_status=="Tumor")
scRNA <- NormalizeData(scRNA) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)
library(harmony)
system.time({scRNA <- RunHarmony(scRNA, group.by.vars = "orig.ident")})


scRNA <- FindNeighbors(scRNA, reduction = "harmony", dims = 1:20) %>% FindClusters(resolution = 0.1)
scRNA<- RunUMAP(scRNA, reduction = "harmony", dims = 1:20)
DimPlot(scRNA,label=T)
markers <- FindAllMarkers(
  object = scRNA,               
  only.pos = TRUE,             
  min.pct = 0.25,               
  logfc.threshold = 0.25        
)
write.csv(markers,"tumor.csv")
scRNA <- RenameIdents(scRNA, 
                      "0" = "T_C0", 
                      "1" = "T_C1", 
                      "2" = "T_C2", 
                      "3" = "T_C3",
                      "4" = "T_C4", 
                      "5" = "T_C5", 
                      "6" = "T_C6"
)
my9colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', 
              '#E59CC4', '#AB3282','#E95C59',"lightblue")
scRNA$celltype_t=scRNA@active.ident
DimPlot(scRNA,
        reduction = "umap",
        group.by="celltype_t",
        label = FALSE,
        cols = my9colors)


#############################Figure 2D##################################################
library(tidyverse)
library(Seurat)


table(scRNA_harmony$tumor_status)
saveRDS(scRNA_harmony,"scRNA_cyto.rds")
setwd("..")
setwd("cnv/")
scRNA_harmony <- readRDS("scRNA_cyto.rds")
library(CytoTRACE)

exp <- GetAssayData(scRNA_harmony, assay = "RNA", slot = "counts")
exp <- as.matrix(exp)  

results <- CytoTRACE(exp)

cyto=results[[1]]
cyto=as.data.frame(cyto)

# Ensure that the cell names are consistent
head(colnames(scRNA_harmony))
head(names(results$CytoTRACE))


scRNA_harmony$CytoTRACE_score <- results$CytoTRACE[colnames(scRNA_harmony)]
# 在 UMAP 上展示 CytoTRACE 分数，不分组
DimPlot(scRNA_harmony, group.by = "CytoTRACE_score", cols = colorRampPalette(c("blue",  "red3"))(100))


#############################Figure 2E##################################################
scRNA_harmony=scRNA
library(CytoTRACE)
exp <- GetAssayData(scRNA_harmony, assay = "RNA", slot = "counts")
exp <- as.matrix(exp)  

results <- CytoTRACE(exp)

cyto=results[[1]]
cyto=as.data.frame(cyto)
write.csv(cyto,"cyto.csv")
scRNA_harmony$CytoTRACE_score <- results$CytoTRACE[colnames(scRNA_harmony)]
summary(scRNA_harmony$CytoTRACE_score)
saveRDS(scRNA_harmony,"ep_cyto_score.rds")
FeaturePlot(scRNA_harmony, features = "CytoTRACE_score", cols = c("blue", "red3"))

VlnPlot(scRNA_harmony, features = "CytoTRACE_score", group.by = "seurat_clusters", pt.size = 0.1)

library(ggplot2)


meta <- scRNA_harmony@meta.data
ggplot(meta, aes(x = celltype_t, y = CytoTRACE_score, fill = celltype_t)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_minimal() +
  labs(title = "Stemness prediction by cell type", x = "Cell Type", y = "CytoTRACE Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggboxplot(
  meta,
  x = "celltype_t",
  y = "CytoTRACE_score",
  width = 0.6,
  fill = "celltype_t",           
  color = "celltype_t",                    
  palette = c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#E59CC4'),
  add = "jitter",                
  add.params = list(             
    size = 0.01,
    shape = 16,
    color = "celltype_t"        
  )
)


fill_colors <- c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#E59CC4')
border_colors <- c('#C79BB3', '#387C42', '#C89B4E', '#D8826E', '#A1BF6E', '#2E90C6', '#BC5C9E')  # 手动调暗

ggboxplot(
  meta,
  x = "celltype_t",
  y = "CytoTRACE_score",
  width = 0.6,
  fill = "celltype_t",           
  color = "celltype_t",                 
  palette = fill_colors,               
  line.color = border_colors,          
  add = "jitter",
  add.params = list(
    size = 0.01,
    shape = 16,
    color = "celltype_t"
  )
) +
  scale_color_manual(values = border_colors)  


#############################Figure 2F##################################################
r.deg <- NULL  # Initialize the results table
k <- 0         # UNM numbering starts from 0

for (i in 1:length(type)) {
  for (j in 1:length(type)) {
    if (i != j) {
      ident1 <- type[i]
      ident2 <- type[j]
      
      deg <- FindMarkers(sc.combined,
                         ident.1 = ident1,
                         ident.2 = ident2,
                         group.by = "celltype_t",
                         logfc.threshold = 0,
                         min.pct = 0.1,
                         test.use = "wilcox")
      
      deg$gene <- rownames(deg)
      deg$group1 <- ident1
      deg$group2 <- ident2
      deg$comparison <- paste0(ident1, "_vs_", ident2)
      deg$unm <- i - 1
      
      r.deg <- rbind(r.deg, deg)
    }
  }
}

write.csv(r.deg,"DEG_2F_4.csv")
r.deg <- subset(r.deg, p_val_adj < 0.05 & abs(avg_log2FC) > 0.5)
r.deg <- subset(r.deg, pct.1 > 0.6 & pct.2 < 0.6)
r.deg$threshold <- as.factor(ifelse(r.deg$avg_log2FC > 0 , 'Up', 'Down'))
dim(r.deg)

r.deg$adj_p_signi <- as.factor(ifelse(r.deg$p_val_adj < 0.01 , 'Highly', 'Lowly'))
r.deg$thr_signi <- paste0(r.deg$threshold, "_", r.deg$adj_p_signi)
r.deg$unm %<>% as.vector(.) %>% as.numeric(.)

##Customize the display to show only the gene names you want
##Here, we selected the top 5 genes based on their log2FC values for display
# Specify the genes of interest
genes_of_interest <- c("ERO1A", "PHLDA1", "CD24", "S100A14", "KRT15")

# Select these genes from the differentially expressed gene results
top_label <- r.deg %>% 
  dplyr::filter(gene %in% genes_of_interest)
top_up_label <- r.deg %>% 
  subset(., threshold%in%"Up") %>% 
  group_by(unm) %>% 
  top_n(n = 10, wt = avg_log2FC) %>% 
  as.data.frame()
# Keep only the rows where the value of "unm" in "top_up_label" is not equal to 1
top_up_label_filtered <- top_up_label %>% filter(unm != 1)

# Extract the rows from "top_label" where "unm" equals 1
top_label_selected <- top_label %>% filter(unm == 1)


top_label_combined <- rbind(top_up_label, top_label_selected)

top_down_label <- r.deg %>% 
  subset(., threshold %in% "Down") %>% 
  group_by(unm) %>% 
  top_n(n = -10, wt = avg_log2FC) %>% 
  as.data.frame()

top_label <- rbind(top_up_label,top_down_label)
top_label$thr_signi %<>% 
  factor(., levels = c("Up_Highly","Down_Highly","Up_Lowly","Down_Lowly"))


write.csv(top_label, "easy_input_label4.csv", quote = F)



colnames(r.deg)

background_position <- r.deg %>%
  dplyr::group_by(unm) %>%
  dplyr::summarise(Min = min(avg_log2FC) - 0.2, Max = max(avg_log2FC) + 0.2) %>%
  as.data.frame()
## `summarise()` ungrouping output (override with `.groups` argument)
background_position$unm %<>% as.vector(.) %>% as.numeric(.)
background_position$start <- background_position$unm - 0.4
background_position$end <- background_position$unm + 0.4


cluster_bar_position <- background_position
cluster_bar_position$start <- cluster_bar_position$unm - 0.5
cluster_bar_position$end <- cluster_bar_position$unm + 0.5

cluster_bar_position$unm %<>% 
  factor(., levels = c(0:max(as.vector(.))))


cols_thr_signi <- c("Up_Highly" = "#d7301f",
                    "Down_Highly" = "#225ea8",
                    "Up_Lowly" = "black",
                    "Down_Lowly" = "black")
cols_cluster <- c("0" = "#E5D2DD",
                  "1" = '#53A85F',
                  "2" = '#F1BB72',
                  "3" = '#F3B1A0',
                  "4" = '#D6E7A3',
                  "5" = '#57C3F3',
                  "6" = '#E59CC4',"7" = "#925bea","8" = "#db5e92" 
)
cluster_bar_position$label_y <- 0  
cluster_bar_position$label <- as.character(cluster_bar_position$unm)
p= ggplot() +
  geom_rect(data = background_position, aes(xmin = start, xmax = end, ymin = Min,
                                            ymax = Max),
            fill = "#525252", alpha = 0.1) + 
  geom_jitter(data = r.deg, aes(x =unm, y = avg_log2FC, colour = thr_signi),
              size = 1,position = position_jitter(seed = 1)) +
  scale_color_manual(values = cols_thr_signi) +
  scale_x_continuous(limits = c(-0.5, max(r.deg$unm) + 0.5),
                     breaks = seq(0, max(r.deg$unm), 1),
                     label = seq(0, max(r.deg$unm),1)) + 
  
  # Label the gene name based on the top_label
  geom_text_repel(data = top_label, aes(x =unm, y = avg_log2FC, label = gene),
                  position = position_jitter(seed = 1), show.legend = F, size = 2.5,
                  box.padding = unit(0, "lines")) +
  
  # The colored square block in the middle (width increased, extended 1 unit to both sides)
  geom_rect(data = cluster_bar_position, aes(xmin = start, xmax = end, ymin = -0.4,
                                             ymax = 0.4, fill = unm), color = "black", alpha = 1, show.legend = F) +
  scale_fill_manual(values = cols_cluster) +
  
  # Add the cluster number and center its position
  geom_text(data = cluster_bar_position,
            aes(x = as.numeric(as.character(unm)), y = label_y, label = label),
            size = 3, color = "black", fontface = "bold") +
  
  labs(x = "Cluster", y = "Average log2FC") +
  theme_bw()

plot1 <- p + theme(
  panel.grid.minor = element_blank(),  
  panel.grid.major = element_blank(),  
  panel.border = element_blank(),      
  axis.ticks.x = element_blank(),      
  axis.line.y = element_line(colour = "black"),  
  axis.text.x = element_blank()        
)


plot1


















