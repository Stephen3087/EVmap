
library(CARD)
library(Matrix)      
library(ggplot2)

data_dir <- "C:/Users/data"

out_dir <- "C:/Users/data/results"
dir.create(out_dir, showWarnings = FALSE)


CT_COLUMN <- "cell_type_coarse"


DOWNSAMPLE_REF <- FALSE
MAX_CELLS_PER_TYPE <- 2000

message("正在读取单细胞参考 (约 1-2 分钟)...")

sc_count <- rbind(
  readMM(gzfile(file.path(data_dir, "sc_counts_part1.mtx.gz"))),
  readMM(gzfile(file.path(data_dir, "sc_counts_part2.mtx.gz")))
)
sc_genes <- read.csv(file.path(data_dir, "sc_genes.csv"))$gene
sc_meta  <- read.csv(file.path(data_dir, "sc_cell_meta.csv"))

rownames(sc_count) <- sc_genes
colnames(sc_count) <- sc_meta$cellID

sc_meta <- data.frame(
  cellID     = sc_meta$cellID,
  cellType   = sc_meta[[CT_COLUMN]],
  sampleInfo = "mouse_kidney_ref",
  row.names  = sc_meta$cellID
)

cat("参考数据:", nrow(sc_count), "个基因 x", ncol(sc_count), "个细胞\n")
cat("细胞类型分布:\n"); print(table(sc_meta$cellType))

if (DOWNSAMPLE_REF) {
  set.seed(0)
  keep <- unlist(tapply(sc_meta$cellID, sc_meta$cellType, function(ids)
    sample(ids, min(length(ids), MAX_CELLS_PER_TYPE))))
  sc_count <- sc_count[, keep]
  sc_meta  <- sc_meta[match(keep, sc_meta$cellID), ]
  cat("下采样后:", ncol(sc_count), "个细胞\n")
  gc()   # 回收内存
}

 library(hdf5r)


 sr_dir <- "C:/Users/data/outs"

 h5 <- H5File$new(file.path(sr_dir, "filtered_feature_bc_matrix.h5"), mode = "r")
 barcodes <- h5[["matrix/barcodes"]][]
 genes    <- h5[["matrix/features/name"]][]
 spatial_count <- sparseMatrix(
   i        = as.integer(h5[["matrix/indices"]][]) + 1L, 
   p        = as.integer(h5[["matrix/indptr"]][]),        
   x        = as.numeric(h5[["matrix/data"]][]),          
   dims     = h5[["matrix/shape"]][],
   dimnames = list(make.unique(genes), barcodes)
 )
 h5$close_all()

 pos_file_v1 <- file.path(sr_dir, "spatial/tissue_positions_list.csv")  
 pos_file_v2 <- file.path(sr_dir, "spatial/tissue_positions.csv")       
 if (file.exists(pos_file_v1)) {
   pos <- read.csv(pos_file_v1, header = FALSE,
                   col.names = c("barcode", "in_tissue", "array_row",
                                 "array_col", "pxl_row", "pxl_col"))
 } else {
   pos <- read.csv(pos_file_v2)   
 }
 pos <- pos[pos$in_tissue == 1, ]   

 spatial_location <- data.frame(x = pos$array_col, y = pos$array_row)
 rownames(spatial_location) <- pos$barcode
 common <- intersect(colnames(spatial_count), rownames(spatial_location))
 spatial_count    <- spatial_count[, common]
 spatial_location <- spatial_location[common, ]
 cat("空间数据:", nrow(spatial_count), "个基因 x", ncol(spatial_count), "个 spot\n")

CARD_obj <- createCARDObject(
  sc_count         = sc_count,
  sc_meta          = sc_meta,
  spatial_count    = spatial_count,
  spatial_location = spatial_location,
  ct.varname       = "cellType",
  ct.select        = unique(sc_meta$cellType),
  sample.varname   = "sampleInfo",
  minCountGene     = 100,
  minCountSpot     = 5
)

rm(sc_count, spatial_count); gc()

CARD_obj <- CARD_deconvolution(CARD_object = CARD_obj)

prop <- CARD_obj@Proportion_CARD
cat("解卷积完成! 结果维度:", nrow(prop), "spots x", ncol(prop), "细胞类型\n")
print(round(head(prop), 3))


spatial_colors <- grDevices::colorRampPalette(
  c("#440154", "#3B528B", "#21918C", "#5EC962", "#FDE725")
)(256)

POINT_SIZE_ALL <- 2.0
POINT_SIZE_KEY <- 2.0

TYPES_PER_PAGE <- 8
NUM_COLS <- 4

p_pie <- CARD.visualize.pie(
  proportion = prop,
  spatial_location = CARD_obj@spatial_location
)

ct_all <- colnames(prop)

ct_groups <- split(
  ct_all,
  ceiling(seq_along(ct_all) / TYPES_PER_PAGE)
)

p_prop_pages <- lapply(ct_groups, function(ct_use) {
  
  p <- CARD.visualize.prop(
    proportion = prop,
    spatial_location = CARD_obj@spatial_location,
    ct.visualize = ct_use,
    colors = spatial_colors,
    NumCols = min(NUM_COLS, length(ct_use)),
    pointSize = POINT_SIZE_ALL
  )

  p + ggplot2::theme(
    strip.text = ggplot2::element_text(size = 9)
  )
})

ct_key <- intersect(
  c("Astrocyte", "Oligodendrocyte", "Microglia/PVM", "Vascular"),
  ct_all
)

p_key <- NULL

if (length(ct_key) > 0) {
  
  p_key <- CARD.visualize.prop(
    proportion = prop,
    spatial_location = CARD_obj@spatial_location,
    ct.visualize = ct_key,
    colors = spatial_colors,
    NumCols = min(2, length(ct_key)),
    pointSize = POINT_SIZE_KEY
  )
  
  p_key <- p_key + ggplot2::theme(
    strip.text = ggplot2::element_text(size = 11)
  )
}

pdf(
  file.path(out_dir, "CARD_细胞类型结果图_合并.pdf"),
  width = 14,
  height = 10,
  onefile = TRUE
)

print(p_pie)

for (p in p_prop_pages) {
  print(p)
}

if (!is.null(p_key)) {
  print(p_key)
}

invisible(dev.off())

cat(
  "合并PDF已保存：",
  file.path(out_dir, "CARD_细胞类型结果图_合并.pdf"),
  "\n"
)

write.csv(prop, file.path(out_dir, "CARD_细胞类型比例.csv"))
saveRDS(CARD_obj, file.path(out_dir, "CARD_结果对象.rds"))   
cat("结果已保存到", normalizePath(out_dir), "\n")



