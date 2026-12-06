library(CellChat)
library(Seurat)
library(dplyr)
library(tidyverse)
library(NMF)
library(ggalluvial)
library(data.table)
library(future)
library(future.apply)
library(collapse) 
data_dir <- "C:/Users/A/Desktop/力果的通讯数据/OSCC-LN-"
seurat_obj <- Load10X_Spatial(
  data.dir = data_dir,
  filename = "filtered_feature_bc_matrix.h5",  
  assay = "Spatial"
)
data<-seurat_obj
decon<-read.csv("E:/R/OCLN1/result/OSCC/NA_10/Proportion_CARD.csv")
colnames(decon)
rownames(decon)
 
rownames(decon) <- decon$X
 
decon$X <- NULL
 
required_cols <- c("CD8_Tn", "CD8_Tem", "CD8_EarlyActiv", "CD8_Tex", "CD8_Tpex")
if(!all(required_cols %in% colnames(decon))) {
  stop("缺少必要的CD8列，请检查原始文件")
}
 
decon$CD8_T <- decon$CD8_Tn + decon$CD8_Tem + decon$CD8_EarlyActiv
 
decon$CD8_Tex <- decon$CD8_Tex+ decon$CD8_Tpex
 
cols_to_remove <- c("CD8_Tn", "CD8_Tem", "CD8_EarlyActiv", "CD8_Tpex")
decon <- decon[, !colnames(decon) %in% cols_to_remove]
 
head(decon[, c("barcode", "CD8_T", "CD8_Tex")])
 
write.csv(decon, "C:/Users/A/Desktop/1/Proportion_CARD_merged_CD8_2.csv", row.names = FALSE)
 
head(rownames(decon))
 
spots1[1] %in% rownames(decon)  # 应返回 TRUE
output_dir <- "C:/Users/A/Desktop/1/Cellchat/淋巴结/阴性"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
setwd(output_dir)
 
spots_df0 <- read.csv("C:/Users/A/Desktop/力果的通讯数据/LN-_Level 0_barcode(1).csv", stringsAsFactors = FALSE)
spots_df4 <- read.csv("C:/Users/A/Desktop/力果的通讯数据/LN-_Level 4_barcode(1).csv", stringsAsFactors = FALSE)
spots0 <- spots_df0[, 1]   # 假设第一列为 spot ID
spots4 <- spots_df4[, 1]

 
dim(decon)
head(decon) 
sum(is.na(decon)) 
head(rownames(decon))
cat("spots 前5个:\n")
print(head(spots, 5))

 
cat("\ndecon 行名前5个:\n")
print(head(rownames(decon), 5))

region_name <- "Region4"
spots <- spots4
cat("\n===== 开始处理区域:", region_name, " 包含 ", length(spots), " 个 spots =====\n")

data_sub <- subset(data, cells = spots)
if (ncol(data_sub) == 0) stop("子集为空，请检查 spot ID 是否匹配")
 
decon_sub <- decon[spots, , drop = FALSE]
decon_sub <- decon_sub[colnames(data_sub), , drop = FALSE]
if (any(is.na(rownames(decon_sub)))) {
  warning("部分 spot 在 decon 中不存在，将移除")
  valid <- !is.na(rownames(decon_sub))
  decon_sub <- decon_sub[valid, , drop = FALSE]
  data_sub <- subset(data_sub, cells = colnames(data_sub)[valid])
}
if (nrow(decon_sub) == 0) stop("没有有效的解卷积数据")
 
data_sub[['cell_prop']] <- CreateAssayObject(t(decon_sub))
 
pcell <- data.frame(t(as.matrix(data_sub@assays$cell_prop@data)), check.names = FALSE)
qcell <- unlist(apply(data_sub@assays$cell_prop@data, 1, function(x) quantile(x, 0.75, na.rm = TRUE)))
 
label <- apply(pcell, 1, function(s) {
  s <- s[!is.na(s)]
  if(length(s) == 0) return(character(0))
  pcell_i <- sort(s, decreasing = TRUE)[1:min(5, length(s))]
  qcell_sub <- qcell[names(pcell_i)]
  qcell_sub[is.na(qcell_sub)] <- Inf
  cells <- which(pcell_i >= qcell_sub)
  if (length(cells) == 0) {
    if (pcell_i[1] > 0.5 && names(pcell_i)[1] != "NormalEpith") {
      cells <- 1
    } else {
      cells <- 1:min(2, length(pcell_i))
    }
  }
  return(names(pcell_i)[cells])
})

if (sum(lengths(label)) == 0) stop("没有生成任何细胞类型标签，请检查 pcell 和 qcell")

meta_list <- list()
for (i in seq_along(label)) {
  times <- length(label[[i]])
  if (times == 0) next
  spot <- rep(names(label)[i], times)
  tmp <- data.frame(CellType = label[[i]], SpotID = spot, stringsAsFactors = FALSE)
  meta_list[[i]] <- tmp
}
meta <- do.call(rbind, meta_list)
meta <- meta[!meta$CellType %in% c("NormalEpith","Tumor"), ]

spot_counts <- table(meta$SpotID)
valid_spots <- names(spot_counts[spot_counts > 0])
meta <- meta[meta$SpotID %in% valid_spots, ]

rownames(meta) <- paste0("UCID", sprintf("%06d", seq_len(nrow(meta))))
ID <- meta$SpotID

expr <- GetAssayData(data_sub, layer = "counts", assay = "Spatial")
expr <- expr[, ID, drop = FALSE]
colnames(expr) <- rownames(meta)

spatial <- GetTissueCoordinates(data_sub)
spatial$SpotID <- rownames(spatial)
cord <- left_join(meta, spatial, by = 'SpotID')
cord <- cord[, c("x", "y")]
names(cord) <- c('imagerow', 'imagecol')

scale.factors <- data_sub@images[[1]]@scale.factors$spot

set.seed(123)
cord_new <- apply(cord, 1, function(x) {
  row <- sample(seq(x[1] - scale.factors, x[1] + scale.factors), 1)
  col <- sample(seq(x[2] - scale.factors, x[2] + scale.factors), 1)
  return(c(row, col))
})

cord_new <- t(cord_new)
cord_new <- as.data.frame(cord_new)
names(cord_new) <- c('Spatial_1', 'Spatial_2')

cord_new$Spatial_1 <- as.numeric(cord_new$Spatial_1)
cord_new$Spatial_2 <- as.numeric(cord_new$Spatial_2)

diameter <- 100
conversion <- diameter / scale.factors
spatial.factors <- data.frame(ratio = conversion, tol = diameter / 2)

d.spatial <- with(spatial.factors, {
  computeCellDistance <- function(coords, ratio, tol) {
    if (ncol(coords) != 2) stop("坐标必须为两列")
    colnames(coords) <- c("x_cent", "y_cent")
    d <- collapse::fdist(coords)
    if (!is.null(ratio)) d <- d * ratio
    if (!is.null(tol)) d[d > diameter + tol] <- NaN
    return(d)
  }
  computeCellDistance(cord_new, ratio, tol)
})

cellchat <- createCellChat(
  object = expr,
  meta = meta,
  group.by = "CellType",
  datatype = "spatial",
  spatial.factors = spatial.factors,
  coordinates = cord_new
)


CellChatDB <- CellChatDB.human
CellChatDB <- subsetDB(CellChatDB, 
                       search = c("Secreted Signaling", "Cell-Cell Contact","ECM-Receptor"),
                       key = "annotation")
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)

# 10. 计算通讯概率（核心）
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat,
                              type = 'truncatedMean',
                              raw.use = TRUE,
                              k.min = 3,
                              distance.use = FALSE,        
                              contact.dependent = FALSE,
                              contact.range = diameter)   
cellchat <- filterCommunication(cellchat, min.cells = 3)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

saveRDS(cellchat, file = paste0(region_name, '_cellchat.rds'))

p <- netVisual_bubble(cellchat, thresh = 0.05, remove.isolate = TRUE)
lr <- p$data[order(p$data$prob, decreasing = TRUE), ]
write.table(lr, file = paste0(region_name, '_LRpairs.txt'), row.names = FALSE, sep = '\t', quote = FALSE)

cellchat <- aggregateNet(cellchat)

str(cellchat@net$count) 

total_int <- rowSums(cellchat@net$count)

exclude_type <- "CD8-Tpex"
total_int_filtered <- total_int[names(total_int) != exclude_type]
top11_names <- names(sort(total_int_filtered, decreasing = TRUE)[1:min(11, length(total_int_filtered))])

count_sub <- cellchat@net$count[top11_names, top11_names]

vertex_weight_sub <- rowSums(count_sub)

pdf(paste0(region_name, '_chord.pdf'), width = 13, height = 8)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_circle(cellchat@net$count, 
                 vertex.weight = rowSums(cellchat@net$count),
                 weight.scale = TRUE, 
                 label.edge = FALSE, 
                 title.name = "Number of interactions")
dev.off()
pdf(paste0(region_name, '_chord_top11_no_CD8Tpex.pdf'), width = 13, height = 8)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_circle(count_sub,
                 vertex.weight = vertex_weight_sub,
                 weight.scale = TRUE,
                 label.edge = FALSE,
                 title.name = "Top 11 cell types (exclude CD8-Tpex)")
dev.off()

top_pathways <- unique(lr$pathway_name)[1:5]
pdf(paste0(region_name, '_bubble.pdf'), width = 20, height = 20)
netVisual_bubble(cellchat, thresh = 0.001, signaling = top_pathways,
                 remove.isolate = TRUE, font.size = 12)
dev.off()

pdf(paste0(region_name, '_chord_gene_Monocytes_Treg.pdf'), width = 20, height = 20)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_chord_gene(cellchat, sources.use = "Monocytes", targets.use = "Treg", slot.name = "net", title.name = "Monocytes -> Treg")
dev.off()
pdf(paste0(region_name, '_chord_gene_both.pdf'), width = 20, height = 20)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_chord_gene(cellchat, sources.use = "Tfh", targets.use = "CD8-EarlyActiv", slot.name = "net", title.name = "Tfh -> CD8-EarlyActiv")
dev.off()

cat("区域", region_name, "分析完成！\n")


library(reshape2)
library(dplyr)
library(ggplot2)

plot_bidirectional_heatmap <- function(cellchat, center_cell, region_name, fill_limits = NULL) {

  
  prob_array <- cellchat@net$prob
  all_cells <- rownames(prob_array)
  
  if(!(center_cell %in% all_cells)) {
    warning(paste("未找到细胞类型:", center_cell, "in", region_name))
    return(NULL)
  }
  
  source_idx <- which(rownames(prob_array) == center_cell)
  prob_send <- prob_array[source_idx, , ]
  df_send <- list()
  for(target in rownames(prob_send)) {
    if(target == center_cell) next
    probs <- prob_send[target, ]
    valid <- which(probs > 0)
    if(length(valid) == 0) next
    for(lr in names(probs)[valid]) {
      df_send[[paste(target, lr, sep="_")]] <- data.frame(
        direction = paste0(center_cell, " -> ", target),
        interaction_name = lr,
        prob = probs[lr],
        group = "send",
        stringsAsFactors = FALSE
      )
    }
  }
  
  target_idx <- which(colnames(prob_array) == center_cell)
  prob_recv <- prob_array[, target_idx, ]
  df_recv <- list()
  for(source in rownames(prob_recv)) {
    if(source == center_cell) next
    probs <- prob_recv[source, ]
    valid <- which(probs > 0)
    if(length(valid) == 0) next
    for(lr in names(probs)[valid]) {
      df_recv[[paste(source, lr, sep="_")]] <- data.frame(
        direction = paste0(source, " -> ", center_cell),
        interaction_name = lr,
        prob = probs[lr],
        group = "recv",
        stringsAsFactors = FALSE
      )
    }
  }
  
  all_df <- c(df_send, df_recv)
  if(length(all_df) == 0) {
    warning(paste(center_cell, "in", region_name, "没有任何双向通讯数据"))
    return(NULL)
  }
  lr_all <- do.call(rbind, all_df)
  
  top5_per_dir <- lr_all %>%
    group_by(direction) %>%
    arrange(desc(prob), .by_group = TRUE) %>%
    slice_head(n = 5) %>%
    ungroup()
  
  if(nrow(top5_per_dir) == 0) {
    warning(paste(center_cell, "in", region_name, "排除自信号后无数据"))
    return(NULL)
  }
  
  send_dirs <- top5_per_dir %>% filter(group == "send") %>% pull(direction) %>% unique()
  recv_dirs <- top5_per_dir %>% filter(group == "recv") %>% pull(direction) %>% unique()
  
  if(length(send_dirs) > 0) {
    send_order <- top5_per_dir %>%
      filter(group == "send") %>%
      group_by(direction) %>%
      summarise(mean_prob = mean(prob)) %>%
      arrange(desc(mean_prob)) %>%
      pull(direction)
  } else {
    send_order <- character(0)
  }
  if(length(recv_dirs) > 0) {
    recv_order <- top5_per_dir %>%
      filter(group == "recv") %>%
      group_by(direction) %>%
      summarise(mean_prob = mean(prob)) %>%
      arrange(desc(mean_prob)) %>%
      pull(direction)
  } else {
    recv_order <- character(0)
  }
  
  final_dir_order <- c(send_order, recv_order)
  top5_per_dir$direction <- factor(top5_per_dir$direction, levels = final_dir_order)
  
  lr_order <- top5_per_dir %>%
    group_by(interaction_name) %>%
    summarise(mean_prob = mean(prob)) %>%
    arrange(desc(mean_prob)) %>%
    pull(interaction_name)
  top5_per_dir$interaction_name <- factor(top5_per_dir$interaction_name, levels = lr_order)
  
  p <- ggplot(top5_per_dir, aes(x = direction, y = interaction_name, fill = prob)) +
    geom_tile(color = "white", size = 0.5) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          axis.text.y = element_text(size = 7),
          axis.title = element_text(size = 10),
          plot.title = element_text(hjust = 0.5)) +
    labs(x = "Direction (Sender -> Receiver)", y = "Ligand-Receptor pair",
         title = paste0(region_name, " : ", center_cell, " bidirectional interactions (Top 5 per direction)"))
  
  if(is.null(fill_limits)) {
    p <- p + scale_fill_gradient(low = "#FFE5E5", high = "red", name = "Communication probability")
  } else {
    p <- p + scale_fill_gradient(low = "#FFE5E5", high = "red", name = "Communication probability",
                                 limits = fill_limits, oob = scales::squish)
  }
  

  height <- max(6, length(unique(top5_per_dir$interaction_name)) * 0.3)
  width <- max(10, length(unique(top5_per_dir$direction)) * 0.7)
  filename <- paste0(region_name, "_heatmap_bidirectional_", center_cell, ".pdf")
  ggsave(filename, plot = p, width = width, height = height, limitsize = FALSE)
  cat("已保存:", filename, "\n")
}


uniform_limits <- c(0, 0.02)

center_cells <- c("CAF", "Tfh", "DC","B-cells","Macrophages","Neutrophils")

for (cell in center_cells) {
  plot_bidirectional_heatmap(
    cellchat = cellchat,         
    center_cell = cell,
    region_name = region_name,    
    fill_limits = uniform_limits
  )
}


all_lr <- dimnames(cellchat@net$prob)[[3]]
lr_name <- "APP_CD74"  
if(!(lr_name %in% all_lr)) {
  lr_name <- grep("APP.*CD74", all_lr, value = TRUE)
  if(length(lr_name) == 0) stop("未找到 APP-CD74 配体-受体对，请检查数据库中的确切名称")
  lr_name <- lr_name[1]
}
cat("使用的配体-受体名称:", lr_name, "\n")

prob_mat <- cellchat@net$prob[, , lr_name]   

df_prob <- as.data.frame(as.table(prob_mat)) %>%
  setNames(c("source", "target", "prob")) %>%
  filter(prob > 0)   

fill_limits <- c(0, 0.02)

library(ggplot2)
p_heatmap <- ggplot(df_prob, aes(x = target, y = source, fill = prob)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#FFE5E5", high = "red", 
                      name = "Communication probability",
                      limits = fill_limits, oob = scales::squish) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8),
        plot.title = element_text(hjust = 0.5)) +
  labs(x = "Receiver (expressing CD74)", y = "Sender (expressing APP)",
       title = paste0("APP-CD74 interaction: ", region_name))

ggsave(paste0(region_name, "_heatmap_APP_CD74.pdf"), plot = p_heatmap, width = 8, height = 6)

p_bubble <- ggplot(df_prob, aes(x = target, y = source, size = prob, color = prob)) +
  geom_point() +
  scale_size_continuous(range = c(1, 8), limits = fill_limits, name = "Probability") +
  scale_color_gradient(low = "#FFE5E5", high = "red", limits = fill_limits, 
                       oob = scales::squish, name = "Probability") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8)) +
  labs(x = "Receiver (CD74)", y = "Sender (APP)",
       title = paste0("APP-CD74 communication probability (", region_name, ")"))

ggsave(paste0(region_name, "_bubble_APP_CD74.pdf"), plot = p_bubble, width = 8, height = 6)

significant_pairs <- df_prob %>% filter(prob > 0) %>% arrange(desc(prob))
print(significant_pairs)
write.csv(significant_pairs, paste0(region_name, "_APP_CD74_interactions.csv"), row.names = FALSE)