###############Figure 1B#################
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
scRNA_harmony=readRDS("sc_anno.rds")
library(RColorBrewer)
# Specify the display order of cell types
celltype_order <- c("T/NK_cells",  "B_cells", "Macrophage", "DCs", "Neutrophils", "Mast", "Epithelial_cells",
                    "Fibroblast")

# Set "celltype" as a factor variable, following the specified order
scRNA_harmony$celltype <- factor(scRNA_harmony$celltype, levels = celltype_order)
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
               '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
               '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175'
)


colors1<-c('#85d2e1','#e0d200','#eb5b5e','#ead2bd','#749f87','#e38501','#879da2','#02401b','#0073c2','#b40f1f','#c5cdf7','#7092d2','#e69fc4','#b6854d')
colors2<-c('#8dd1c6','#fffeb3','#bcb9d8','#80b2d4','#feb662','#b4df65','#d9d9d9','#be7fbf','#cbecc4','#ffee72','#e6bdcb')
colors3 <- c("#cbecc4",'#be7fbf','#8dd1c6','#feb662','#fffeb3','#d9d9d9','#bcb9d8','#80b2d4')
colors4 <- c('#80b2d4',"#cbecc4",'#fffeb3','#be7fbf','#bcb9d8','#d9d9d9','#8dd1c6','#feb662')
devtools::install_github("TheHumphreysLab/plot1cell")
#Install only the missing packages as needed
bioc.packages<-c("simplifyEnrichment")
BiocManager::install(bioc.packages)
dev.packages<-c("chris-mcginnis-ucsf/DoubletFinder","Novartis/hdf5r","mojaveazure/loomR")
devtools::install_github(dev.packages)#Install it again
devtools::install_github("TheHumphreysLab/plot1cell")
library(plot1cell)
library(Seurat)
library(tidyverse)
library(stringr)
library(RColorBrewer)
# Remove the prefix "X" from orig.ident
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

# Add new label columns: PT (Tumor) and UN (Normal)
sample_info$tissue_label <- ifelse(sample_info$tissue_type == 1, "PT", "UN")
# Map the data to the Seurat metadata, adding a new column named "tissue_origin"
scRNA_harmony$tissue_origin <- sample_info$tissue_label[
  match(scRNA_harmony$orig.ident, sample_info$sample_id)
]
table(scRNA_harmony$tissue_origin)
# Manually create the sample_id and stage information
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

# Merge the two tables
merged_info <- merge(sample_info, stage_info, by = "sample_id")

# Extract the TNM staging information (I, II, III, IV)
merged_info$stage_group <- gsub("([IV]+).*", "\\1", merged_info$stage)


merged_info$stage_group_final <- ifelse(
  merged_info$tissue_label == "PT",
  merged_info$stage_group,
  "NORM"
)
# Ensure that merged_info contains both sample_id and stage_group_final
scRNA_harmony$stage_group_final <- merged_info$stage_group_final[
  match(scRNA_harmony$orig.ident, merged_info$sample_id)
]
table(scRNA_harmony$stage_group_final, useNA = "ifany")



merged_info$group=merged_info$stage_group



scRNA_harmony$orig.ident <- gsub("^X", "", scRNA_harmony$orig.ident)

# Map group information to the Seurat object
scRNA_harmony$group <- merged_info$group[
  match(scRNA_harmony$orig.ident, merged_info$sample_id)
]
table(scRNA_harmony$group, useNA = "ifany")
###Prepare data for ploting 准备圈图数据
transform_coordinates <- function(
    coord_data, 
    zoom
){
  center_data<-coord_data-mean(c(min(coord_data),max(coord_data)))
  max_data<-max(center_data)
  new_data<-center_data*zoom/max_data
  new_data
}
get_metadata <- function(
    seu_obj, 
    reductions = "umap", 
    coord_scale = 0.8, 
    color
){
  metadata<-seu_obj@meta.data
  metadata$Cluster<-seu_obj@active.ident
  metadata$dim1<-as.numeric(seu_obj[[reductions]]@cell.embeddings[,1])
  metadata$dim2<-as.numeric(seu_obj[[reductions]]@cell.embeddings[,2])
  metadata$x<-transform_coordinates(metadata$dim1, zoom = coord_scale)
  metadata$y<-transform_coordinates(metadata$dim2, zoom = coord_scale)
  color_df<-data.frame(Cluster=levels(seu_obj), Colors=color)
  cellnames<-rownames(metadata)
  metadata$cells<-rownames(metadata)
  metadata<-merge(metadata, color_df, by='Cluster')
  rownames(metadata)<-metadata$cells
  metadata<-metadata[cellnames,]
  metadata
}
mk_marker_ct <- function(
    seu_obj, 
    features
){
  dat <- Seurat::FetchData(seu_obj, vars = features)
  ori_names <- rownames(dat)
  zero_ct <- dat[rowSums(dat)==0,]
  non_zero <- dat[rowSums(dat)!=0,]
  max_genes <- colnames(non_zero)[max.col(non_zero,ties.method="first")]
  non_zero <- data.frame(cells=rownames(non_zero), genes=max_genes)
  zero_ct <- data.frame(cells=rownames(zero_ct), genes='No_expr')
  all_cells <- rbind(non_zero, zero_ct)
  rownames(all_cells) <- all_cells$cells
  all_cells <- all_cells[ori_names,]
  all_cells
}
mk_color_table <- function(group){
  n=length(group)
  colors=scales::hue_pal()(n)
  color_table <- data.frame(group, colors)
  color_table
}
cell_order <- function(dat){
  celltypes <- names(table(dat$Cluster))
  new_dat <- list()
  for (i in 1:length(celltypes)){
    dat$Cluster<-as.character(dat$Cluster)
    dat1<-dat[dat$Cluster==celltypes[i],]
    dat1$x_polar<-1:nrow(dat1)
    new_dat[[i]]<-dat1
  }
  new_dat<-do.call('rbind', new_dat)
  new_dat
}
get_segment <- function(
    dat, 
    group
){
  dat<-dat[order(dat[,group],decreasing = F), ]
  rownames(dat)<-1:nrow(dat)
  dat<-dat[!duplicated(dat[,group]),]
  dat_seg<-as.integer(rownames(dat))
  dat_seg
}
plot_circlize <- function(
    data_plot,
    do.label = T,
    contour.levels = c(0.2,0.3),
    pt.size = 0.5,
    kde2d.n = 1000,
    contour.nlevels = 100,
    bg.color='#F9F2E4',
    col.use=NULL,
    label.cex = 0.5,
    repel=FALSE
) {
  data_plot %>%
    dplyr::group_by(Cluster) %>%
    summarise(x = median(x = x), y = median(x = y)) -> centers
  z <- MASS::kde2d(data_plot$x, data_plot$y, n=kde2d.n)
  celltypes<-names(table(data_plot$Cluster))
  cell_colors <- scales::hue_pal()(length(celltypes))
  if(!is.null(col.use)){
    cell_colors=col.use
    col_df<-data.frame(Cluster=celltypes, color2=col.use)
    cells_order<-rownames(data_plot)
    data_plot<-merge(data_plot, col_df, by="Cluster")
    rownames(data_plot)<-data_plot$cells
    data_plot<-data_plot[cells_order,]
    data_plot$Colors<-data_plot$color2
  }
  circos.clear()
  par(bg = bg.color)
  circos.par(cell.padding=c(0,0,0,0), track.margin=c(0.01,0),"track.height" = 0.01, gap.degree =c(rep(2, (length(celltypes)-1)),12),points.overflow.warning=FALSE)
  circos.initialize(sectors =  data_plot$Cluster, x = data_plot$x_polar2)
  circos.track(data_plot$Cluster, data_plot$x_polar2, y=data_plot$dim2, bg.border=NA,panel.fun = function(x, y) {
    circos.text(CELL_META$xcenter,
                CELL_META$cell.ylim[2]+ mm_y(4),
                CELL_META$sector.index,
                cex=0.5, col = 'black', facing = "bending.inside", niceFacing = T)
    circos.axis(labels.cex = 0.3, col = 'black', labels.col =  'black')
  })
  for(i in 1:length(celltypes)){
    dd<-data_plot[data_plot$Cluster==celltypes[i],]
    circos.segments(x0 = min(dd$x_polar2), y0 = 0, x1 = max(dd$x_polar2), y1 = 0, col = cell_colors[i],  lwd=3, sector.index = celltypes[i])
  }
  text(x = 1, y=0.1, labels = "Cluster", cex = 0.4, col = 'black',srt=-90)
  points(data_plot$x,data_plot$y, pch = 19, col = alpha(data_plot$Colors,0.2), cex = pt.size);
  contour(z, drawlabels=F, nlevels= 100, levels = contour.levels,col = '#ae9c76', add=TRUE)
  if(do.label){
    text(centers$x, centers$y, labels = centers$Cluster, cex = label.cex, col = 'black')
  } 
}
add_track <- function(
    data_plot, 
    group, 
    track_num,
    track_lwd = 3,
    colors = NULL
){
  if(track_num<2){
    stop("The first track is the cluster track. Please change the track_num to a value greater than 1")
  }
  circos.track(data_plot$Cluster, data_plot$x_polar2, y=data_plot$dim2, bg.border=NA)
  celltypes<-names(table(data_plot$Cluster))
  group_names<-names(table(data_plot[,group]))
  if(is.null(colors)){
    col_group = scales::hue_pal()(length(group_names))
  } else {
    col_group = colors
  }
  names(col_group) <- group_names
  for(i in 1:length(celltypes)) {
    data_plot_cl <- data_plot[data_plot$Cluster==celltypes[i],]
    group_names_cl <- names(table(data_plot_cl[,group]))
    col_group_cl <- as.character(col_group[group_names_cl])
    dat_seg <- get_segment(data_plot_cl, group = group)
    dat_seg2 <- c(dat_seg[-1]-1, nrow(data_plot_cl))
    scale_factor<-max(data_plot_cl$x_polar2)/nrow(data_plot_cl)
    dat_seg<-scale_factor*dat_seg
    dat_seg2<-scale_factor*dat_seg2
    circos.segments(x0 = dat_seg, y0 = 0, x1 = dat_seg2, y1 = 0, col = col_group_cl, sector.index = celltypes[i], lwd=track_lwd)
  }
  text(x = (1-0.03*(track_num-1)), y=0.1, labels = group, cex = 0.4, col = 'black',srt=-90)
}

prepare_circlize_data <- function(
    seu_obj, 
    scale =0.8
){
  celltypes<-levels(seu_obj)
  cell_colors <- scales::hue_pal()(length(celltypes))
  data_plot <- get_metadata(seu_obj, color = cell_colors, coord_scale = scale)
  data_plot <- cell_order(data_plot)
  data_plot$x_polar2 <- log10(data_plot$x_polar)
  data_plot
}
circ_data <- prepare_circlize_data(scRNA_harmony, scale = 0.8)
set.seed(1234)
# 设置细胞分群信息的颜色
Idents(scRNA_harmony)="celltype"
# 加载正确的包
library(randomcoloR)
library(circlize)
# 为 cluster 设置颜色（默认使用 active.ident）
celltype_colors <- setNames(colors4[1:length(celltype_order)], celltype_order)
cluster_colors <- celltype_colors
names(cluster_colors) <- levels(scRNA_harmony)

# 为 tissue_label 设置颜色
group_names_tissue <- names(table(scRNA_harmony$tissue_origin))
group_colors <- c("darkblue","red3")
names(group_colors) <- group_names_tissue

# 为 group 分组设置颜色（early_T, late_N 等）
group_names_stage <- names(table(scRNA_harmony$group))
rep_colors <- c('#E5D2DD', '#F1BB72', '#ffee72', '#D6E7A3')
names(rep_colors) <- group_names_stage
circ_data$Cluster <- factor(as.character(circ_data$Cluster),
                            levels = names(cluster_colors))
# cluster_colors<-rand_color(length(levels(scRNA_harmony)))
# group_colors<-rand_color(length(names(table(scRNA_harmony$tissue_origin))))
# rep_colors<-rand_color(length(names(table(scRNA_harmony$group))))
# 绘制细胞分群圈图
library(gplots)
P1=plot_circlize(circ_data,
                 do.label = TRUE,
                 pt.size = 0.01,
                 col.use = cluster_colors,
                 bg.color = 'white',
                 kde2d.n = 1000,
                 repel = FALSE,      
                 label.cex = 0.6)
add_track(circ_data,
          group = "group",
          colors = rep_colors,
          track_num = 2) ## can change it to one of the columns in the meta data of your seurat object
add_track(circ_data,
          group = "tissue_origin",
          colors = group_colors,
          track_num = 3)
ggsave("circle.pdf",plot = P1,width=15,height = 15,dpi=300)

ggsave("circle.pdf",plot = P1,width=15,height = 15,dpi=300)


###############Figure 1C#################
features <- c("CD3D", "CD79A", "CD14", "CD1C", "CSF3R", "TPSAB1", "EPCAM", "COL1A1")

P1 <- FeaturePlot(
  scRNA_harmony,
  features = features,
  reduction = "umap",
  cols = c("lightgrey", "red3"),
  ncol = 4
)
ggsave("FeaturePlot1.pdf",plot=P1,width=22,height=15,dpi=300)

###############Figure 1D#################
metadata=scRNA_harmony@meta.data
table(scRNA_harmony@meta.data$orig.ident)
Idents(scRNA_harmony)="stage_group_final"
table(scRNA_harmony@meta.data$stage_group_final)
library(reshape2)
table(scRNA_harmony@meta.data$celltype)

pB2_df <- table(scRNA_harmony@meta.data$stage_group_final,scRNA_harmony@meta.data$celltype) %>% melt()
colnames(pB2_df) <- c("group","celltype","Number")
order=c("NORM","I","II","III","IV")
pB2_df$group <- factor(pB2_df$group,levels = order)
library(RColorBrewer)
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
sample_color <- colors4
pB2 <- ggplot(data = pB2_df, aes(x = group, y =Number , fill = celltype)) +
  geom_bar(stat = "identity", width=0.8,position="fill")+
  scale_fill_manual(values=sample_color) +
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="",y="Ratio")+
  theme(axis.text.y = element_text(size=12, colour = "black"))+
  theme(axis.text.x = element_text(size=12, colour = "black"))+
  theme(
    axis.text.x.bottom = element_text(hjust = 1, vjust = 1, angle = 45)
  ) 
pB2

















