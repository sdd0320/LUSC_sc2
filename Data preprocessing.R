#######################################GSE194070####################################
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
rm(list=ls())
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(DoubletFinder)
set.seed(1)
library(readr)
Sys.setenv("VROOM_CONNECTION_SIZE" = 1e7) 
counts_matrix <- read_tsv("D:/A_学习/0517单细胞/lusc_data/GSE194070_Raw_gene_counts_matrix.txt.gz", col_names = TRUE)
counts_df <- as.data.frame(counts_matrix)
rownames(counts_df) <- counts_df[[1]]  
counts_df <- counts_df[, -1]  
head(counts_df)
##Obtain cell name##
cell_names <- colnames(counts_df)
##extract sample name##
sample_names <- sapply(strsplit(cell_names, "_"), `[`, 1)
table(sample_names)
##Save the data for each sample to a separate file##
##Extract the columns that start with "2018"##
filtered_data1 <- counts_df[, grepl("^2018jz11", colnames(counts_df))]
##Save as CSV file##
write.csv(filtered_data1, file = "2018jz11_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz12", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz12_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz13", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz13_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz14", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz14_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz21", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz21_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz23", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz23_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz36", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz36_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz37", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz37_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz38", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz38_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz39", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz39_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz46", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz46_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz47", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz47_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz54", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz54_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz60", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz60_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz61", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz61_expression_matrix.csv", row.names = TRUE)
filtered_data2 <- counts_df[, grepl("^2018jz63", colnames(counts_df))]
write.csv(filtered_data2, file = "2018jz63_expression_matrix.csv", row.names = TRUE)
setwd("GSE194070")
data_directory=c("2018jz11_expression_matrix.csv", "2018jz12_expression_matrix.csv", "2018jz13_expression_matrix.csv", 
                 "2018jz14_expression_matrix.csv", "2018jz21_expression_matrix.csv", 
                 "2018jz23_expression_matrix.csv", "2018jz36_expression_matrix.csv", "2018jz37_expression_matrix.csv", 
                 "2018jz38_expression_matrix.csv", "2018jz39_expression_matrix.csv", 
                 "2018jz46_expression_matrix.csv", "2018jz47_expression_matrix.csv", "2018jz54_expression_matrix.csv",
                 "2018jz60_expression_matrix.csv","2018jz61_expression_matrix.csv","2018jz63_expression_matrix.csv")
project_name=c("2018jz11", "2018jz12", "2018jz13", "2018jz14", "2018jz21", "2018jz23",
               "2018jz36", "2018jz37", "2018jz38", "2018jz39", "2018jz46", "2018jz47",
               "2018jz54", "2018jz60", "2018jz61", "2018jz63")
data("cc.genes")
seurat_standard_normalize_and_scale <- function(lung, cluster = TRUE, cluster_resolution = 0.5) { 
  lung <- NormalizeData(lung, normalization.method = "LogNormalize", scale.factor = 10000)
  
  # Find highly variable genes
  lung <- FindVariableFeatures(lung, selection.method = "vst", nfeatures = 2000)
  
  # ===== Add cell cycle scoring =====
  s.genes <- cc.genes$s.genes
  g2m.genes <- cc.genes$g2m.genes
  lung <- CellCycleScoring(lung, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
  
  # To account for differences in the cell cycle, perform data normalization (Z-score)
  lung <- ScaleData(lung, features = rownames(lung), vars.to.regress = c("S.Score", "G2M.Score"))
  
  # PCA analysis
  lung <- RunPCA(lung, features = VariableFeatures(object = lung))
  
  # clustering
  if (cluster){
    lung <- FindNeighbors(lung, dims = 1:20)
    lung <- FindClusters(lung, resolution = cluster_resolution)
  }
  
  # UMAP visualization
  lung <- RunUMAP(lung, dims = 1:20)
  
  return(lung)
}

getwd()
make_seurat_object_and_doublet_removal <- function(data_directory, project_name){
  setwd("D:/A_学习/0517单细胞/lusc_data/GSE194070")
  lung.data <- read.csv(data_directory, row.names = 1)
  currentSample <- CreateSeuratObject(counts = lung.data, project = project_name,min.cells=3)
  currentSample[["percent.mt"]] <- PercentageFeatureSet(currentSample, pattern = "^MT-")
  setwd("plot")
  pdf(paste0("./qc_plots_", project_name, "_prefiltered.pdf"))
  print(VlnPlot(currentSample, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.05))
  dev.off()
  pdf(paste0("./qc_plots_", project_name, "_prefiltered_no_points.pdf"))
  print(VlnPlot(currentSample, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0))
  dev.off()
  currentSample <- subset(currentSample, nFeature_RNA > 200 & nCount_RNA > 1000 & percent.mt < 20)
  currentSample <- seurat_standard_normalize_and_scale(currentSample, FALSE)
  nExp_poi <- round(0.08*length(currentSample@meta.data$orig.ident)*length(currentSample@meta.data$orig.ident)/10000) 
  seu_lung <- doubletFinder(currentSample, PCs = 1:20, pN = 0.25, pK = 0.09, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  print(head(seu_lung@meta.data))
  seu_lung$doublet.class <- seu_lung[[paste0("DF.classifications_0.25_0.09_",nExp_poi)]]
  seu_lung[[paste0("DF.classifications_0.25_0.09_",nExp_poi)]] <- NULL
  pann <- grep(pattern="^pANN", x=names(seu_lung@meta.data), value=TRUE)
  seu_lung$pANN <- seu_lung[[pann]]
  seu_lung[[pann]] <- NULL
  pdf(paste0("./UMAP_pre_double_removal", project_name, ".pdf"))
  print(DimPlot(seu_lung, reduction = "umap", group.by = "doublet.class", cols = c("#D51F26", "#272E6A")))
  dev.off()
  seu_lung <- subset(seu_lung, subset = doublet.class != "Doublet")
  pdf(paste0("./UMAP_post_double_removal", project_name, ".pdf"))
  print(DimPlot(seu_lung, reduction = "umap", cols = c("#D51F26", "#272E6A", "green")))
  dev.off()
  seu_lung <- DietSeurat(seu_lung, counts=TRUE, data=TRUE, scale.data=FALSE, assays="RNA")
  return(seu_lung)
}
seurat_qc_plots <- function(lung, sample_name){
  pdf(paste0("./seurat_nFeature_plots_", sample_name, ".pdf"), width = 40, height = 15)
  print(VlnPlot(lung, features = c("nFeature_RNA"), ncol = 1, pt.size = 0.2))
  dev.off()
  pdf(paste0("./seurat_nCount_plots_", sample_name, ".pdf"), width = 40, height = 15)
  print(VlnPlot(lung, features = c("nCount_RNA"), ncol = 1, pt.size = 0.2))
  dev.off()
  pdf(paste0("./seurat_pMT_plots_", sample_name, ".pdf"), width = 40, height = 15)
  print(VlnPlot(lung, features = c("percent.mt"), ncol = 1, pt.size = 0.2))
  dev.off()
}
samples <- project_name
sample1 <- make_seurat_object_and_doublet_removal(data_directory[1], samples[1])
seu_list <- sample1
for (i in 2:length(samples)){
  sc.i = make_seurat_object_and_doublet_removal(data_directory[i], samples[i])
  seu_list=merge(seu_list,sc.i)
}
table(seu_list$orig.ident)
save(seu_list, file="GSE194070.RData")	
#######################################dataset LUSC(ngdc)####################################
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
rm(list=ls())
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(DoubletFinder)
set.seed(1)
library(readr)

class(LUSC01)

write.csv(LUSC01, file = "LUSC01.csv", row.names = TRUE)
write.csv(LUSC02, file = "LUSC02.csv", row.names = TRUE)
write.csv(LUSC03, file = "LUSC03.csv", row.names = TRUE)
write.csv(LUSC04, file = "LUSC04.csv", row.names = TRUE)
write.csv(LUSC05, file = "LUSC05.csv", row.names = TRUE)
write.csv(LUSC06, file = "LUSC06.csv", row.names = TRUE)
write.csv(LUSC07, file = "LUSC07.csv", row.names = TRUE)
write.csv(LUSC08, file = "LUSC08.csv", row.names = TRUE)
write.csv(LUSC09, file = "LUSC09.csv", row.names = TRUE)
# Create a Seurat object
setwd("LUSC")
data_directory=c("LUSC01.csv", "LUSC02.csv", "LUSC03.csv", "LUSC04.csv", "LUSC05.csv", 
                 "LUSC06.csv", "LUSC07.csv", "LUSC08.csv", "LUSC09.csv")
project_name=c("LUSC01", "LUSC02", "LUSC03", "LUSC04", "LUSC05", 
               "LUSC06", "LUSC07", "LUSC08", "LUSC09")
seurat_standard_normalize_and_scale <- function(lung, cluster = TRUE, cluster_resolution = 0.5) { 
  lung <- NormalizeData(lung, normalization.method = "LogNormalize", scale.factor = 10000)
  lung <- FindVariableFeatures(lung, selection.method = "vst", nfeatures = 2000)
  s.genes <- cc.genes$s.genes
  g2m.genes <- cc.genes$g2m.genes
  lung <- CellCycleScoring(lung, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
  lung <- ScaleData(lung, features = rownames(lung), vars.to.regress = c("S.Score", "G2M.Score"))
  lung <- RunPCA(lung, features = VariableFeatures(object = lung))
  if (cluster){
    lung <- FindNeighbors(lung, dims = 1:20)
    lung <- FindClusters(lung, resolution = cluster_resolution)
  }
  lung <- RunUMAP(lung, dims = 1:20)
  return(lung)
}
getwd()
make_seurat_object_and_doublet_removal <- function(data_directory, project_name){
  setwd( "D:/A_学习/0517单细胞/lusc_data/LUSC")
  lung.data <- read.csv(data_directory, row.names = 1)
  currentSample <- CreateSeuratObject(counts = lung.data, project = project_name,min.cells=3)
  currentSample[["percent.mt"]] <- PercentageFeatureSet(currentSample, pattern = "^MT-")
  setwd("plot")
  pdf(paste0("./qc_plots_", project_name, "_prefiltered.pdf"))
  print(VlnPlot(currentSample, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.05))
  dev.off()
  pdf(paste0("./qc_plots_", project_name, "_prefiltered_no_points.pdf"))
  print(VlnPlot(currentSample, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0))
  dev.off()
  currentSample <- subset(currentSample, nFeature_RNA > 200 & nCount_RNA > 1000 & percent.mt < 20)
  currentSample <- seurat_standard_normalize_and_scale(currentSample, FALSE)
  nExp_poi <- round(0.08*length(currentSample@meta.data$orig.ident)*length(currentSample@meta.data$orig.ident)/10000) 
  seu_lung <- doubletFinder(currentSample, PCs = 1:20, pN = 0.25, pK = 0.09, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  print(head(seu_lung@meta.data))
  seu_lung$doublet.class <- seu_lung[[paste0("DF.classifications_0.25_0.09_",nExp_poi)]]
  seu_lung[[paste0("DF.classifications_0.25_0.09_",nExp_poi)]] <- NULL
  pann <- grep(pattern="^pANN", x=names(seu_lung@meta.data), value=TRUE)
  seu_lung$pANN <- seu_lung[[pann]]
  seu_lung[[pann]] <- NULL
  pdf(paste0("./UMAP_pre_double_removal", project_name, ".pdf"))
  print(DimPlot(seu_lung, reduction = "umap", group.by = "doublet.class", cols = c("#D51F26", "#272E6A")))
  dev.off()
  seu_lung <- subset(seu_lung, subset = doublet.class != "Doublet")
  pdf(paste0("./UMAP_post_double_removal", project_name, ".pdf"))
  print(DimPlot(seu_lung, reduction = "umap", cols = c("#D51F26", "#272E6A", "green")))
  dev.off()
  seu_lung <- DietSeurat(seu_lung, counts=TRUE, data=TRUE, scale.data=FALSE, assays="RNA")
  return(seu_lung)
}
seurat_qc_plots <- function(lung, sample_name){
  pdf(paste0("./seurat_nFeature_plots_", sample_name, ".pdf"), width = 40, height = 15)
  print(VlnPlot(lung, features = c("nFeature_RNA"), ncol = 1, pt.size = 0.2))
  dev.off()
  pdf(paste0("./seurat_nCount_plots_", sample_name, ".pdf"), width = 40, height = 15)
  print(VlnPlot(lung, features = c("nCount_RNA"), ncol = 1, pt.size = 0.2))
  dev.off()
  pdf(paste0("./seurat_pMT_plots_", sample_name, ".pdf"), width = 40, height = 15)
  print(VlnPlot(lung, features = c("percent.mt"), ncol = 1, pt.size = 0.2))
  dev.off()
}
samples <- project_name
sample1 <- make_seurat_object_and_doublet_removal(data_directory[1], samples[1])
seu_list <- sample1
for (i in 2:length(samples)){
  sc.i = make_seurat_object_and_doublet_removal(data_directory[i], samples[i])
  seu_list=merge(seu_list,sc.i)
}
table(seu_list$orig.ident)
save(seu_list, file="lusc.RData")	
###############################dataset(West China)#################################################
Sys.setenv("VROOM_CONNECTION_SIZE" = 1e7)
library(Seurat)
library(readr)  
library(data.table)
# Read a gzipped CSV file
counts_matrix <- fread("raw_data.csv")
colnames(counts_matrix)[1] <- "gene"
counts_matrix <- as.data.frame(counts_matrix)
rownames(counts_matrix) <- counts_matrix[, 1]
counts_matrix <- as.matrix(counts_matrix[,-1]) 
library(dplyr)
library(tidyr)
library(readr)
sample_names <- sapply(colnames(counts_matrix), function(x) unlist(strsplit(x, "_"))[1])
sample_matrices <- list()
for (sample in unique(sample_names)) {
  cells <- colnames(counts_matrix)[sample_names == sample]
  sub_matrix <- as.data.frame(counts_matrix[, cells])
  sub_matrix$Gene = rownames(counts_matrix)
  sub_matrix <- sub_matrix[c("Gene", setdiff(names(sub_matrix), "Gene"))]
  sample_matrices[[sample]] <- sub_matrix
}
for (sample in names(sample_matrices)) {
  write_csv(sample_matrices[[sample]], paste0(sample, ".csv"))
}


Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
rm(list=ls())
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(DoubletFinder)
set.seed(1)
data_directory=c("2018jz11.csv","2018jz12.csv","2018jz14.csv","2018jz15.csv","2018jz16.csv","2018jz27.csv","2018jz36.csv",
                 "2018jz37.csv","2018jz38.csv","2018jz39.csv","2018jz4.csv","2018jz46.csv","2018jz47.csv","2018jz5.csv",
                 "AK2831.csv","AK2833.csv","AK2834.csv","AK3272.csv","AK3273.csv","AK3274.csv","AK4295.csv","AK4296.csv",
                 "AK4297.csv","AK4298.csv","AK576.csv","AK650.csv","AK651.csv","AK652.csv","AK653.csv","AK658.csv","AK659.csv",
                 "AK660.csv","AK661.csv","AK831.csv","AK832.csv","AK833.csv","AK834.csv")
project_name=c("jz11","jz12","jz14","jz15","jz16","jz27","jz36",
               "jz37","jz38","jz39","jz4","jz46","jz47","jz5",
               "AK2831","AK2833","AK2834","AK3272","AK3273","AK3274","AK4295","AK4296",
               "AK4297","AK4298","AK576","AK650","AK651","AK652","AK653","AK658","AK659",
               "AK660","AK661","AK831","AK832","AK833","AK834")
seurat_standard_normalize_and_scale <- function(lung, cluster = TRUE, cluster_resolution = 0.5) { 
  lung <- NormalizeData(lung, normalization.method = "LogNormalize", scale.factor = 10000)
  lung <- FindVariableFeatures(lung, selection.method = "vst", nfeatures = 2000)
  s.genes <- cc.genes$s.genes
  g2m.genes <- cc.genes$g2m.genes
  lung <- CellCycleScoring(lung, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
  lung <- ScaleData(lung, features = rownames(lung), vars.to.regress = c("S.Score", "G2M.Score"))
  lung <- RunPCA(lung, features = VariableFeatures(object = lung))
  if (cluster){
    lung <- FindNeighbors(lung, dims = 1:20)
    lung <- FindClusters(lung, resolution = cluster_resolution)
  }
  lung <- RunUMAP(lung, dims = 1:20)
  return(lung)
}
getwd()
make_seurat_object_and_doublet_removal <- function(data_directory, project_name){
  setwd("/home/sdd/LUSC")
  lung.data <- read.csv(data_directory, header = TRUE, row.names = 1)
  currentSample <- CreateSeuratObject(counts = lung.data, project = project_name,min.cells=3)
  currentSample[["percent.mt"]] <- PercentageFeatureSet(currentSample, pattern = "^MT-")
  setwd("/mnt/sdb/sdd/real/plot/")
  pdf(paste0("./qc_plots_", project_name, "_prefiltered.pdf"))
  print(VlnPlot(currentSample, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.05))
  dev.off()
  pdf(paste0("./qc_plots_", project_name, "_prefiltered_no_points.pdf"))
  print(VlnPlot(currentSample, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0))
  dev.off()
  currentSample <- subset(currentSample, nFeature_RNA > 300 & nFeature_RNA < 8000 & nCount_RNA > 1000 & percent.mt < 15)
  currentSample <- seurat_standard_normalize_and_scale(currentSample, FALSE)
  nExp_poi <- round(0.08*length(currentSample@meta.data$orig.ident)*length(currentSample@meta.data$orig.ident)/10000) 
  seu_lung <- doubletFinder(currentSample, PCs = 1:20, pN = 0.25, pK = 0.09, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  print(head(seu_lung@meta.data))
  seu_lung$doublet.class <- seu_lung[[paste0("DF.classifications_0.25_0.09_",nExp_poi)]]
  seu_lung[[paste0("DF.classifications_0.25_0.09_",nExp_poi)]] <- NULL
  pann <- grep(pattern="^pANN", x=names(seu_lung@meta.data), value=TRUE)
  seu_lung$pANN <- seu_lung[[pann]]
  seu_lung[[pann]] <- NULL
  pdf(paste0("./UMAP_pre_double_removal", project_name, ".pdf"))
  print(DimPlot(seu_lung, reduction = "umap", group.by = "doublet.class", cols = c("#D51F26", "#272E6A")))
  dev.off()
  seu_lung <- subset(seu_lung, subset = doublet.class != "Doublet")
  pdf(paste0("./UMAP_post_double_removal", project_name, ".pdf"))
  print(DimPlot(seu_lung, reduction = "umap", cols = c("#D51F26")))
  dev.off()
  seu_lung <- DietSeurat(seu_lung, counts=TRUE, data=TRUE, scale.data=FALSE, assays="RNA")
  return(seu_lung)
}
seurat_qc_plots <- function(lung, sample_name){
  pdf(paste0("./seurat_nFeature_plots_", sample_name, ".pdf"), width = 40, height = 15)
  print(VlnPlot(lung, features = c("nFeature_RNA"), ncol = 1, pt.size = 0.2))
  dev.off()
  pdf(paste0("./seurat_nCount_plots_", sample_name, ".pdf"), width = 40, height = 15)
  print(VlnPlot(lung, features = c("nCount_RNA"), ncol = 1, pt.size = 0.2))
  dev.off()
  pdf(paste0("./seurat_pMT_plots_", sample_name, ".pdf"), width = 40, height = 15)
  print(VlnPlot(lung, features = c("percent.mt"), ncol = 1, pt.size = 0.2))
  dev.off()
}
samples <- project_name
sample1 <- make_seurat_object_and_doublet_removal(data_directory[1], samples[1])
seu_list <- sample1
for (i in 2:length(samples)){
  sc.i = make_seurat_object_and_doublet_removal(data_directory[i], samples[i])
  seu_list=merge(seu_list,sc.i)
}
table(seu_list$orig.ident)
save(seu_list, file="raw.RData")	
table(seu_list$orig.ident)
