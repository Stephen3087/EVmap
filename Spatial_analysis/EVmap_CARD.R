rm(list=ls())
library(SingleCellExperiment)
library(pbmcapply)
library(CARD)
library(Seurat)
library(ggplot2)
library(cowplot)
library(dplyr)
library(jsonlite)
library(reshape2)
library(stringr)
arg=commandArgs(T)

sample_name = arg[1]
meta= arg[2]
numCell = arg[3]
print(sample_name)
print(meta)
print(numCell)
sample_name = "OSCC"
counts_path = paste0("E:/R/OCLN1/sc_ref/",sample_name,'_counts.txt')
meta_path = paste0("E:/R/OCLN1/sc_ref/",sample_name,'_meta.csv')
numCell = "10"

savepath = paste0("E:/R/OCLN1/result/",sample_name,"/",meta,"_",numCell)
if(!dir.exists(savepath)){
    dir.create(savepath,recursive=TRUE)
}

mydata <-  Load10X_Spatial(data.dir = paste0("E:/R/OCLN1/out/",sample_name),
                filename = 'filtered_feature_bc_matrix.h5',
                assay = "Spatial",
                slice = 'spatial',
                filter.matrix = T)

spatial_count <- as.data.frame(mydata@assays$Spatial$counts)
spatial_count[1:4,1:4]
spatial_count = as.matrix(spatial_count)

spatial_loca <- mydata@images$spatial$centroids@coords
spatial_loca[1:4,]
spatial_location <- spatial_loca


colnames(spatial_location) <- c("x","y")
rownames(spatial_location) <- rownames(mydata@meta.data)
spatial_location = as.data.frame(spatial_location)
spatial_location[1:4,]
 
file_extension_sc <- tools::file_ext(counts_path)
if (file_extension_sc == "csv") {
    print("csv")
    sc_count <- read.csv(counts_path,row.names=1,check.names = FALSE, header = TRUE)
    } else if (file_extension_sc == "txt") {
    print("txt")
    sc_count <- read.table(counts_path, sep = "\t", row.names = 1, header = TRUE, check.names = FALSE)
    } else {
    stop("Unsupported file type: ", file_extension)
}
sc_count = as.matrix(sc_count)
 
file_extension <- tools::file_ext(meta_path)
if (file_extension == "csv") {
    print("csv")
    sc_meta <- read.csv(meta_path, row.names = 1)
    } else if (file_extension == "txt") {
    print("txt")
    sc_meta <- read.table(meta_path, sep = "\t", row.names = 1, header = TRUE)
    } else {
    stop("Unsupported file type: ", file_extension)
}

sc_meta$sampleInfo = "sample1"

dim(sc_count)
CARD_obj = createCARDObject( 
    sc_count = sc_count, 
    sc_meta = sc_meta, 
    spatial_count = spatial_count, 
    spatial_location = spatial_location, 
    ct.varname = names(sc_meta)[1], 
    ct.select = unique(sc_meta[1]), #细胞类型列名
    sample.varname = "sampleInfo")
CARD_obj = CARD_deconvolution(CARD_object = CARD_obj)
saveRDS(CARD_obj, paste0(savepath,"/CARD_obj.rds"))

write.csv(CARD_obj@Proportion_CARD,paste0(savepath,"/Proportion_CARD.csv"))


colors_all <- list("#222222", "#F3C300", "#875692", "#F38400", "#A1CAF1", "#BE0032", "#C2B280",
                "#848482", "#008856", "#E68FAC", "#0067A5", "#F99379", "#604E97", "#F6A600", "#B3446C",
                "#DCD300", "#882D17", "#8DB600", "#654522", "#E25822", "#2B3D26", "#5A5156", "#E4E1E3",
                "#F6222E", "#FE00FA", "#16FF32", "#3283FE", "#FEAF16", "#B00068", "#1CFFCE", "#90AD1C",
                "#2ED9FF", "#DEA0FD", "#AA0DFE", "#F8A19F", "#325A9B", "#C4451C", "#1C8356", "#85660D",
                "#B10DA1", "#FBE426", "#1CBE4F", "#FA0087", "#FC1CBF", "#F7E1A0", "#C075A6", "#782AB6",
                "#AAF400", "#BDCDFF", "#822E1C", "#B5EFB5", "#7ED7D1", "#1C7F93", "#D85FF7", "#683B79",
                "#66B0FF", "#3B00FB")

processed_celltype <- list(colnames(CARD_obj@Proportion_CARD))
processed_celltype_sorted <- sort(unlist(processed_celltype))
colors_sorted <- sort(unlist(colors_all[1:length(processed_celltype_sorted)+1]))
color_data_list <- Reduce(function(x, y) c(x, list(y)), list(processed_celltype, colors_sorted))
color_data_df <- data.frame(list = color_data_list)
color_data_df <- setNames(color_data_df, c("CellType", "Color"))
color_data <- list()
for (i in seq_along(color_data_df$CellType)) {
  color_data[[color_data_df$CellType[i]]] <- color_data_df$Color[i]
}


p1<-CARD.visualize.pie(proportion = CARD_obj@Proportion_CARD,
                        spatial_location = CARD_obj@spatial_location, 
                        colors = color_data)
pdf(paste0(savepath,"/CARD.visualize.pie.pdf"),width = 10, height = 8)
print(p1)
dev.off()

valid_indices <- which(colnames(CARD_obj@Proportion_CARD) %in% as.vector(unique(sc_meta[, 1])))

card_colnames <- colnames(CARD_obj@Proportion_CARD)
unique_sc_meta <- as.vector(unique(sc_meta[, 1]))
print(unique_sc_meta[valid_indices])


p2 <- CARD.visualize.prop(
    proportion = CARD_obj@Proportion_CARD,        
    spatial_location = CARD_obj@spatial_location, 
    ct.visualize = valid_indices,    
    colors = c("#440154FF","#1F9E89FF","#FDE725FF"),
    NumCols = 4,pointSize = 0.5)     

pdf(paste0(savepath,"/CARD.visualize.prop.pdf"),width = 10, height = 8) 
print(p2)
dev.off()


scMapping = CARD_SCMapping(CARD_obj,shapeSpot="Square",numCell=as.numeric(numCell),ncore=20)
MapCellCords = as.data.frame(colData(scMapping))
write.csv(MapCellCords,paste0(savepath,"/MapCellCords.csv"))


p3 = ggplot(MapCellCords, aes(x = x, y = y, colour = CT)) + 
    geom_point(size = 1) +
    scale_colour_manual(values =  color_data) +
    theme(plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"),
            panel.background = element_rect(colour = "white", fill="white"),
            plot.background = element_rect(colour = "white", fill="white"),
            legend.position="right",
            panel.border = element_rect(colour = "grey89", fill=NA, size=0.1),
            axis.text =element_blank(),
            axis.ticks =element_blank(),
            axis.title =element_blank(),
            legend.title=element_text(size = 13,face="bold"),
            legend.text=element_text(size = 12),
            legend.key = element_rect(colour = "transparent", fill = "white"),
            legend.key.size = unit(0.45, 'cm'),
            strip.text = element_text(size = 15,face="bold"))+
    guides(color=guide_legend(title="Cell Type"))

pdf(paste0(savepath,"/CARD.visualize.MapCellCords.pdf"),width = 10, height = 8)
print(p3)
dev.off()

