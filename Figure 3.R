#################################Figure3A/B/C##########################################
Idents(scRNA_harmony)="celltype"
T_cells <- subset(scRNA_harmony, subset = celltype == "T_cells")
table(T_cells@active.ident)
T_cells <- NormalizeData(T_cells) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)
library(harmony)
system.time({T_cells <- RunHarmony(T_cells, group.by.vars = "orig.ident")})
###一定要指定harmony
ElbowPlot(object = T_cells, reduction = "pca", ndims = 30)
library(clustree)
T_cells <- FindClusters(T_cells, resolution = seq(0.1,1.5,by=0.1))##选1.0
clustree(T_cells, prefix = "RNA_snn_res.")
# 创建空向量保存每个resolution对应的cluster数目
cluster_counts <- numeric(length(resolutions))

# 循环计算每个resolution对应的cluster数量
for(i in seq_along(resolutions)){
  res <- resolutions[i]
  T_cells <- FindClusters(T_cells, resolution = res, verbose = FALSE)
  clusters <- Idents(T_cells)
  cluster_counts[i] <- length(unique(clusters))
}

# 查看结果
data.frame(resolution = resolutions, cluster_number = cluster_counts)
T_cells <- FindNeighbors(T_cells, reduction = "harmony", dims = 1:20) %>% FindClusters(resolution = 1.0)
T_cells <- RunUMAP(T_cells, reduction = "harmony", dims = 1:20)

DimPlot(T_cells, reduction = "umap",label = T)

features <- c(
  #    T cells
  # 'CD3E','CD3G','CD3D', 
  # CD4 T-cells
  'CD4','CD40LG','CCR6','CXCR6', 
  # CD4_TRM 
  
  'ITGA1','ITGAE','ZNF683','CCL4','CCL5','PFN1', 'GZMA','GZMB', 
  #note CCL4, CCL5,PFN1, GZMA, GZMB are expressed in CD8 and NK, but for CD4 they are expressed mainly in the TRM population
  #  CD4_naive/CM
  'LTB','LEF1','CD28', 
  #  CD8
  'CD8A','CD8B', 
  # CD8_EM/EMRA
  'GZMH','KLRG1','PFN1','GZMA', 
  #CD8_TRM/EM
  'GZMK','EOMES','DTHD1',
  # CD8_TRM 
  'GZMB','CCL4','CCL5','ITGA1','PDCD1',
  # ILC
  'AREG','SOX4','KIT', 
  # MAIT 
  'KLRB1','IL7R','IFNGR1','SLC4A10',
  # NK_CD16hi 
  'FCER1G','GNLY','KLRF1','KIR2DL1','GZMB', 
  'FGFBP2', 'NKG7', 
  # NKT, also T cell and NK cell markers already in the marker gene list
  'S1PR1','IL32',              
  # NK_CD11d
  'ITGAD','CD247','KIR3DX1', 
  # NK_CD56bright             
  'XCL1','CMC1','CD7','CCL3',
  #  Tregs
  'FOXP3','CCR4','CTLA4','TIGIT', 
  # gdT 
  'KLRC2','TRDC'
)
features <- unique(features)
p1=DotPlot(scRNA_harmony, features = features )
ggsave("dpt0807.pdf",plot=p1,width=30,height=10,dpi=300)
Idents(scRNA_harmony)="seurat_clusters"
scRNA_harmony <- RenameIdents(scRNA_harmony,"0" = "CD4_Tn_LTB",
                              "1" = "CD8_EM_GZMA",
                              "2" = "NK_CD16hi_GNLY",
                              "3" = "CD4_Tregs_TIGIT",
                              "4" = "CD8_EM_GZMA",
                              "5" = "CD4_Tn_LTB",
                              "6" = "NK_CD16hi_NKG7",
                              "7" = "CD4_Tn_CD28",
                              "8" = "CD8_EM_GZMA",
                              "9" = "NKT_S1PR1",
                              "10" = "CD8_TRM_ITGAE",
                              "11" = "CD4_Tregs_CTLA4",
                              "12" = "CD8_TRM_ITGAE",
                              "13" = "NK_CD56bright_CD7",
                              "14" = "CD8_EM_GZMA",
                              "15" = "CD8_TRM_ITGAE",
                              "16" = "NK_CD11d_CD247",
                              "17" = "NK_CD16hi_KLRF1",
                              "18" = "CD8_EM_GZMA",
                              "19" = "CD4_Tn_LTB",
                              "20" = "CD8_EM_GZMA",
                              "21" = "gdT_KLRC2",
                              "22" = "CD8_TRM_ITGAE",
                              "23" = "gdT_KLRC2",
                              "24" = "MAIT_IL7R"
)
DimPlot(scRNA_harmony, reduction = "umap",label = F) 
table(scRNA_harmony@active.ident)
scRNA_harmony$celltype.2=scRNA_harmony@active.ident
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72',  '#D6E7A3', '#57C3F3', '#476D87',
               '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
               '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175'
)
# 设置你想要的图例顺序
desired_order <- c("CD4_Tn_LTB", "CD4_Tn_CD28",
                   "CD4_Tregs_TIGIT", 
                   "CD4_Tregs_CTLA4", 
                   "CD8_EM_GZMA", "CD8_TRM_ITGAE", 
                   "NK_CD16hi_GNLY",
                   "NK_CD16hi_NKG7","NK_CD16hi_KLRF1",
                   "NK_CD56bright_CD7","NK_CD11d_CD247",
                   "NKT_S1PR1","gdT_KLRC2",
                   "MAIT_IL7R")
# 把 celltype.1 转换成 factor 并按照这个顺序排列
scRNA_harmony$celltype.2 <- factor(scRNA_harmony$celltype.2, levels = desired_order)

# 画图
DimPlot(scRNA_harmony, group.by = "celltype.2", cols = my36colors)
T_marker= c(
  #  T cells
  'CD3E','CD3D', 
  # CD4 T cells
  'CD4',
  #  CD8
  'CD8A','CD8B', 
  # CD4 Tn
  'LTB',
  # Tregs
  'TIGIT',"CTLA4","CD28",
  # CD8_TRM 
  'GZMA',"ITGAE","ITGA1",
  # NK_CD16hi
  'GNLY','KLRF1',
  'NKG7',
  # NK_CD56bright
  'CD7','CD247',
  # MAIT 
  'S1PR1','KLRC2',"IL7R"
)
T_marker <- unique(T_marker)
DotPlot(object = scRNA_harmony, features = rev(T_marker), scale = TRUE, group.by = "celltype.2") +
  scale_colour_gradientn(colors = brewer.pal(9, "YlGnBu")) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 10)
  ) +
  coord_flip()
table(scRNA_harmony@meta.data$stage_group_final)
pB2_df <- table(scRNA_harmony@meta.data$stage_group_final,scRNA_harmony@meta.data$celltype.2) %>% melt()
colnames(pB2_df) <- c("group","celltype","Number")
order=c("NORM","I","II","III","IV")
pB2_df$group <- factor(pB2_df$group,levels = order)
library(RColorBrewer)
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = my36colors
sample_color <- col_vector[1:14] 

pB2 <- ggplot(data = pB2_df, aes(x = group, y =Number , fill = celltype)) +
  geom_bar(stat = "identity", width=0.8,position="fill")+
  scale_fill_manual(values=my36colors) +
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="",y="Ratio")+
  theme(axis.text.y = element_text(size=12, colour = "black"))+
  theme(axis.text.x = element_text(size=12, colour = "black"))+
  theme(
    axis.text.x.bottom = element_text(hjust = 1, vjust = 1, angle = 45)
  ) 
pB2
saveRDS(scRNA_harmony,"t0807.rds")




#################################Figure3D/E/F##########################################
setwd("..")
setwd("B细胞/")
scRNA_harmony=readRDS("sc_anno.rds")
Idents(scRNA_harmony)="celltype"
table(scRNA_harmony$celltype)
B_cells <- subset(scRNA_harmony, subset = celltype %in% c("B_cells"))
table(B_cells@active.ident)
T_cells <- NormalizeData(B_cells) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)
library(harmony)
system.time({T_cells <- RunHarmony(B_cells, group.by.vars = "orig.ident")})
###一定要指定harmony
ElbowPlot(object = B_cells, reduction = "pca", ndims = 30)
library(clustree)
B_cells <- FindClusters(B_cells, resolution = seq(0.1,1.5,by=0.1))##0.7
clustree(B_cells, prefix = "RNA_snn_res.")

B_cells <- FindNeighbors(B_cells, reduction = "harmony", dims = 1:20) %>% FindClusters(resolution = 0.7)
B_cells <- RunUMAP(B_cells, reduction = "harmony", dims = 1:20)

DimPlot(B_cells, reduction = "umap",label = T) 
features <- c(
  #B cell
  'CD19', 'CD79A', 
  'MS4A1',
  
  #B memory/ mature
  'CD27',  'TNFRSF13B', 
  
  #B naive
  'IGHD', 'FCER2', 'TCL1A',  
  #Proliferating cells, (Plasmablast if have plasma cell markers)
  'MKI67', 'CDK1',  'TOP2A', 
  #Plasma cells
  'MZB1', 'SDC1'
)
features <- unique(features)
p1=DotPlot(B_cells, features = features )
ggsave("dpb.pdf",plot=p1,width=30,height=10,dpi=300)
Idents(B_cells)="seurat_clusters"
B_cells <- RenameIdents(B_cells,"0" = "Bm",
                        "1" = "Plasma",
                        "2" = "Plasma",
                        "3" = "Bm",
                        "4" = "Plasma",
                        "5" = "Plasma",
                        "6" = "Bm",
                        "7" = "Bm",
                        "8" = "Bn",
                        "9" = "Plasma",
                        "10" = "Bn",
                        "11" = "Plasma",
                        "12" = "Plasma",
                        "13" = "Bm"
)
DimPlot(B_cells, reduction = "umap",label = F) 
table(B_cells@active.ident)
# Bm Plasma     Bn 
# 4122   4343    358     
T_cells$celltype.1=T_cells@active.ident
my36colors <-c('#E63863',  '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59',  '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175'
)

desired_order <- c("Bn", "Bm", 
                   "Plasma")


B_cells$celltype.1 <- factor(B_cells$celltype.1, levels = desired_order)

# 画图
DimPlot(B_cells, group.by = "celltype.1", cols = my36colors)

B_marker= c(
  #B cell
  'CD79A', 
  #B naive
  'TCL1A', 
  #B memory/ mature
  'TNFRSF13B', 
  #Plasma cells
  'MZB1'
)
B_marker <- unique(B_marker)

celltype_order <- c("Bn", "Bm", 
                    "Plasma")


B_cells$celltype.1 <- factor(B_cells$celltype.1, levels = celltype_order)
Idents(B_cells)="celltype.1"

plots <- lapply(B_marker, function(gene) {
  FeaturePlot(T_cells, features = gene, reduction = "umap", cols = c("lightgrey", "red3")) +
    ggtitle(gene)
})


wrap_plots(plots, nrow = 2)

library(viridis)
metadata=B_cells@meta.data
table(B_cells@meta.data$orig.ident)
B_cells$orig.ident <- gsub("^X", "", T_cells$orig.ident)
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

B_cells$tissue_origin <- sample_info$tissue_label[
  match(B_cells$orig.ident, sample_info$sample_id)
]
table(B_cells$tissue_origin)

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

B_cells$stage_group_final <- merged_info$stage_group_final[
  match(B_cells$orig.ident, merged_info$sample_id)
]
table(B_cells$stage_group_final, useNA = "ifany")
saveRDS(B_cells,"b.rds")
Idents(B_cells)="stage_group_final"
table(B_cells@meta.data$stage_group_final)


metadata=B_cells@meta.data
table(B_cells@meta.data$orig.ident)
Idents(B_cells)="stage_group_final"
table(B_cells@meta.data$stage_group_final)
library(reshape2)

pB2_df <- table(B_cells@meta.data$stage_group_final,B_cells@meta.data$celltype.1) %>% melt()
colnames(pB2_df) <- c("group","celltype","Number")
order=c("NORM","I","II","III","IV")
pB2_df$group <- factor(pB2_df$group,levels = order)
library(RColorBrewer)
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
sample_color <- col_vector[1:11] 

pB2 <- ggplot(data = pB2_df, aes(x = group, y =Number , fill = celltype)) +
  geom_bar(stat = "identity", width=0.8,position="fill")+
  scale_fill_manual(values=my36colors) +
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="",y="Ratio")+
  theme(axis.text.y = element_text(size=12, colour = "black"))+
  theme(axis.text.x = element_text(size=12, colour = "black"))+
  theme(
    axis.text.x.bottom = element_text(hjust = 1, vjust = 1, angle = 45)
  ) 
pB2




#################################Figure3G/H/I##########################################
Idents(scRNA_harmony)="celltype"
table(scRNA_harmony$celltype)
Mac_cells <- subset(scRNA_harmony, subset = celltype %in% c("Macrophage"))
table(Mac_cells$celltype)
Mac_cells <- NormalizeData(Mac_cells) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)
library(harmony)
system.time({Mac_cells <- RunHarmony(Mac_cells, group.by.vars = "orig.ident")})
###一定要指定harmony
ElbowPlot(object = Mac_cells, reduction = "pca", ndims = 30)
library(clustree)
Mac_cells <- FindClusters(Mac_cells, resolution = seq(0.1,1.5,by=0.1))##选0.5
clustree(Mac_cells, prefix = "RNA_snn_res.")

Mac_cells <- FindNeighbors(Mac_cells, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.5)
Mac_cells <- RunUMAP(Mac_cells, reduction = "harmony", dims = 1:20)

DimPlot(Mac_cells, reduction = "umap",label = T) 
features <- c(
  #Macrophage
  'C1QA', 'C1QB', 'C1QC', 
  
  #Macrophage alveolar, Macro_alv
  'MARCO', 'MCEMP1', 'INHBA', 
  
  #Macrophage alveolar  metallothioneins                      
  'MT2A', 'MT1X', 'MT1G', 
  #Macrophage CHIT1
  'SPP1', 'PLA2G7',  'FOLR2',
  #Macrophage interstitial
  'CXCL10', 'CXCL9',  "CXCL11",
  #Macrophage intravascular
  'LILRB5','F13A1', 'STAB1', 
  #Macrophage CCL
  'CCL4', 'CCL20', 'CCL4L2'
)
features <- unique(features)
dp1=DotPlot(Mac_cells, features = features )
ggsave("dp1.pdf", plot = dp1, width = 30, height = 10)
Idents(Mac_cells)="RNA_snn_res.0.5"
Mac_cells <- RenameIdents(Mac_cells,"0" = "MT2A_mac",
                          "1" = "FOLR2_mac",
                          "2" = "MARCO_mac",
                          "3" = "MT2A_mac",
                          "4" = "MT2A_mac",
                          "5" = "CCL4_mac",
                          "6" = "SPP1_mac",
                          "7" = "MT2A_mac",
                          "8" = "CCL4_mac",
                          "9" = "MT2A_mac",
                          "10" = "MT2A_mac",
                          "11" = "MT2A_mac",
                          "12" = "CXCL9_mac"
)
Mac_cells$celltype.1=Mac_cells@active.ident
my6colors <-c( '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3',   '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175'
)
DimPlot(Mac_cells,
        reduction = "umap",
        group.by="celltype.1",
        label = TRUE,
        cols = my6colors)

features <- c(
  #Macrophage
  'C1QA', "C1QC",
  #Macrophage alveolar  metallothioneins                      
  'MT2A', 'MT1X', 'FOLR2',
  #Macrophage alveolar, Macro_alv
  'MARCO', 'MCEMP1', 'CCL4',
  
  
  #Macrophage CHIT1
  'SPP1',  
  #Macrophage interstitial
  'CXCL10', 'CXCL9'
)
features <- unique(features)
table(mac$celltype.1)
DotPlot(object = mac, features = rev(features), scale = TRUE, group.by = "celltype.1") +
  scale_colour_gradientn(colors = brewer.pal(9, "YlGn")) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 10)
  ) +
  coord_flip()


metadata=mac@meta.data
table(mac@meta.data$orig.ident)
Idents(mac)="stage_group_final"
table(mac@meta.data$stage_group_final)
library(reshape2)

pB2_df <- table(mac@meta.data$stage_group_final,mac@meta.data$celltype.1) %>% melt()
colnames(pB2_df) <- c("group","celltype","Number")
order=c("NORM","I","II","III","IV")
pB2_df$group <- factor(pB2_df$group,levels = order)
library(RColorBrewer)
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
sample_color <- col_vector[1:11] 

pB2 <- ggplot(data = pB2_df, aes(x = group, y =Number , fill = celltype)) +
  geom_bar(stat = "identity", width=0.8,position="fill")+
  scale_fill_manual(values=my36colors) +
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="",y="Ratio")+
  theme(axis.text.y = element_text(size=12, colour = "black"))+
  theme(axis.text.x = element_text(size=12, colour = "black"))+
  theme(
    axis.text.x.bottom = element_text(hjust = 1, vjust = 1, angle = 45)
  ) 
pB2











