# install.packages("devtools")
devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
library(spacexr)
library(Matrix)

library(spacexr)
library(Matrix)
library(doParallel)

library(ggplot2)


### Load in/preprocess your data, this might vary based on your file type
# directory for the reference
# refdir <- system.file("extdata",'Reference/Vignette',package = 'spacexr') 
# load in counts matrix
# counts <- read.csv(file.path(refdir,"dge.csv")) 
combin=JoinLayers(combin_chat)
counts <- GetAssayData(combin,assay = "RNA", slot="counts")
# Move first column to rownames
head(counts[,1])
# rownames(counts) <- counts[,1]
# counts[,1] <- NULL
counts[1:4,1:4]
# load in meta_data (barcodes, clusters, and nUMI)
meta_data <- combin@meta.data
head(meta_data)
# create cell_types named list
cell_types <- meta_data$celltype.1
names(cell_types) <- rownames(meta_data) 
# convert to factor data type
cell_types <- as.factor(cell_types) 
head(cell_types)
# create nUMI named list
nUMI <- meta_data$nCount_RNA
names(nUMI) <- rownames(meta_data)  
head(nUMI)
### Create the Reference object
reference <- Reference(counts, cell_types, nUMI)
str(reference)
## Examine reference object (optional)
#observe Digital Gene Expression matrix
print(dim(reference@counts)) 
#> [1] 384 475

#number of occurences for each cell type
table(reference@cell_types) 

## Save RDS object (optional)
saveRDS(reference, 'SCRef.rds')


# directory for sample Slide-seq dataset
# datadir <- system.file("extdata",'SpatialRNA/Vignette',package = 'spacexr') 
data <- Load10X_Spatial('LUSC/P17_T2/')
counts <- GetAssayData(data,assay = "Spatial", slot="counts")

# rownames(counts) <- counts[,1]
# counts[,1] <- NULL
counts[1:4,1:4]
#read tissue_positions_list.csv
positions <- read.csv("LUSC/P17_T2/spatial/tissue_positions_list.csv", header = FALSE)

colnames(positions) <- c("barcode", "in_tissue", "array_row", "array_col", "x", "y")


coords <- positions[, c("x", "y")]
rownames(coords) <- positions$barcode


head(coords)

# coords <- read.csv(file.path(datadir,"BeadLocationsForR.csv"))
# rownames(coords) <- rownames(data@meta.data) 
# coords$barcodes <- NULL
# head(coords)

# In this case, total counts per pixel is nUMI
nUMI <- colSums(counts) 
head(nUMI)

### Create SpatialRNA object
puck <- SpatialRNA(coords, counts, nUMI)
str(puck)


### Create SpatialRNA object
puck <- SpatialRNA(coords, counts, nUMI)
str(puck)

## Examine SpatialRNA object (optional)
print(dim(puck@counts))

# histogram of log_2 nUMI
hist(log(puck@nUMI,2))
print(head(puck@coords)) # start of coordinate data.frame
barcodes <- colnames(puck@counts) # pixels to be used (a list of barcode names). 


p <- plot_puck_continuous(puck, barcodes, puck@nUMI, ylimit = c(0,round(quantile(puck@nUMI,0.9))), title ='plot of nUMI') 
p
myRCTD <- create.RCTD(puck, reference, max_cores = 10)
myRCTD <- run.RCTD(myRCTD, doublet_mode = 'full')
str(myRCTD)

barcodes <- colnames(myRCTD@spatialRNA@counts)
weights <- myRCTD@results$weights
norm_weights <- normalize_weights(weights)
dim(norm_weights)
norm_weights[1:5,1:6]
head(rowSums(norm_weights))
length(barcodes)  
str(myRCTD@spatialRNA)
ncol_counts <- myRCTD@spatialRNA@counts@Dim[2]
print(ncol_counts)  
barcodes <- rownames(myRCTD@spatialRNA@counts)  

colnames(norm_weights)

head(norm_weights)

length(barcodes)  
ncol_counts <- myRCTD@spatialRNA@counts@Dim[2]
print(ncol_counts)  

norm_weights_sorted <- norm_weights[match(barcodes, rownames(norm_weights)), ]

celltype_to_plot <- "SPP1_mac"


norm_weights_sorted <- norm_weights[match(barcodes, rownames(norm_weights)), ]


p <- plot_puck_continuous(
  myRCTD@spatialRNA, 
  barcodes, 
  norm_weights_sorted[, celltype_to_plot], 
  ylimit = c(0, 0.5), 
  title = paste("Plot of", celltype_to_plot, "weights"), 
  size = 4.5, 
  alpha = 0.8
)
p


View(myRCTD)
results <- myRCTD@results
# normalize the cell type proportions to sum to 1.
norm_weights = normalize_weights(results$weights) 

#list of cell type names
cell_type_names <- myRCTD@cell_type_info$info[[2]] 
spatialRNA <- myRCTD@spatialRNA

## you may change this to a more accessible directory on your computer.
resultsdir <- 'RCTD_Plots' 
dir.create(resultsdir)
View(results[["weights"]])

plot_weights(cell_type_names, spatialRNA, resultsdir, norm_weights) 


plot_weights_unthreshold(cell_type_names, spatialRNA, resultsdir, norm_weights) 

#(saved as results/cell_type_occur.pdf')
plot_cond_occur(cell_type_names, resultsdir, norm_weights, spatialRNA)



#save the deconvolution result to the spatialobj
spatialobj=data
spatialobj@misc$RCTD<-myRCTD
spatialobj@misc$weights<-myRCTD@results$weights

# 反卷积结果
anno=myRCTD@results$weights
anno=as.data.frame(anno)
spatialobj=AddMetaData(spatialobj,metadata = anno)
colnames(spatialobj@meta.data)
#可视化
SpatialFeaturePlot(spatialobj, features = c("SPP1_mac","Fibroblast","Tumor"), pt.size.factor = 1.6, ncol = 3, crop = TRUE)
spatialobj <- NormalizeData(spatialobj, assay = "Spatial")
Layers(spatialobj[["Spatial"]])   

DefaultLayer(spatialobj[["Spatial"]]) <- "data"
SpatialFeaturePlot(
  spatialobj,
  features = c("SPP1","ITGA8","ITGB1"),
  pt.size.factor = 1.6,
  ncol = 3,
  crop = TRUE
)
SpatialFeaturePlot(spatialobj, keep.scale = NULL, features = c("SPP1","ITGB1","CD44"), image.alpha = 0)




barcodes <- colnames(myRCTD@spatialRNA@counts)
weights <- myRCTD@results$weights
norm_weights <- normalize_weights(weights)
# observe weight values
head(norm_weights)
p <- plot_puck_continuous(myRCTD@spatialRNA, barcodes, norm_weights[,"Tumor"], ylimit = c(0,0.5), 
                          title ='plot of Dentate weights', size=1.3, alpha=0.8) 
p
ggsave(  "Spaital_weights.png" , width=8, height=6, plot=p,bg="white")



# MISTy 
library(mistyR) 
library(future) 
#Seurat 
library(Seurat)
library(SeuratObject)
# Data manipulation 
library(tidyverse) 
# Distances
library(distances)

seurat_vs=spatialobj

head(seurat_vs@meta.data)


colnames(seurat_vs@meta.data)

composition <- as_tibble(seurat_vs@meta.data[, c(
  "Bm", "Bn", "CCL4_mac", "CD4_Tn_CD28", "CD4_Tn_LTB",
  "CD4_Tregs_CTLA4", "CD4_Tregs_TIGIT", "CD8_EM_GZMA", "CD8_TRM_ITGAE",
  "CXCL9_mac", "DCs", "Fibroblast", "FOLR2_mac", "gdT_KLRC2",
  "MAIT_IL7R", "MARCO_mac", "Mast", "MT2A_mac", "Neutrophils",
  "NK_CD11d_CD247", "NK_CD16hi_GNLY", "NK_CD16hi_KLRF1", "NK_CD16hi_NKG7",
  "NK_CD56bright_CD7", "NKT_S1PR1", "Normal", "Plasma", "SPP1_mac", "Tumor"
)
])


# Extract the location data
geometry <- GetTissueCoordinates(seurat_vs, cols = c("imagerow", "imagecol"), scale = NULL)
SpatialPlot(seurat_vs, keep.scale = NULL, alpha = 0) 
# Cell type proportions
SpatialFeaturePlot(seurat_vs, features = "SPP1_mac", keep.scale = NULL)


original_rownames <- rownames(geometry)

geometry_num <- geometry[, c("x", "y")]


geometry_num <- as.data.frame(lapply(geometry_num, as.numeric))

rownames(geometry_num) <- original_rownames

head(geometry_num)

geom_dist <- as.matrix(distances(geometry_num))  

dist_nn <- apply(geom_dist, 1, function(x) (sort(x)[2]))
paraview_radius <- ceiling(mean(dist_nn+ sd(dist_nn)))
# Create views

library(future)
plan(sequential)
heart_views <- create_initial_view(composition) %>%
  add_paraview(geometry_num, l= paraview_radius, family = "gaussian")
# Run misty and collect results

colSums(is.na(composition))

composition <- as.data.frame(lapply(composition, function(x) {
  x[is.na(x)] <- mean(x, na.rm = TRUE)  # 替换每列的NA为均值
  return(x)
}))

colSums(is.na(composition))

str(composition)


run_misty(heart_views, "result/vignette_structural_pipeline")
misty_results <- collect_results("result/vignette_structural_pipeline")
## Downstream Analysis
misty_results %>%
  plot_improvement_stats("multi.R2") %>% 
  plot_improvement_stats("gain.R2")
misty_results %>% plot_interaction_heatmap(view = "intra", clean = TRUE)
misty_results$importances.aggregated %>%
  filter(view == "intra", Predictor == "SPP1_mac") %>%
  arrange(-Importance)
SpatialFeaturePlot(seurat_vs, keep.scale = NULL, features = c("SPP1_mac","Fibroblast","Tumor"), image.alpha = 0)
misty_results %>% plot_interaction_heatmap(view = "para.274", clean = TRUE, 
                                           trim = 1.75, trim.measure = "gain.R2",
                                           cutoff = 0.5) 
SpatialFeaturePlot(seurat_vs, keep.scale = NULL, features = c("SPP1_mac","Fibroblast"), image.alpha = 0)
misty_results %>% plot_view_contributions()
misty_results %>% plot_interaction_heatmap(view = "intra", cutoff = 0.8)
misty_results %>% plot_interaction_heatmap(view = "para.274", cutoff = 0.5)
misty_results %>% plot_contrast_heatmap("intra", "para.274", cutoff = 0.5)
misty_results %>% plot_interaction_communities("intra")
misty_results %>% plot_interaction_communities("para.274", cutoff = 0.5)
