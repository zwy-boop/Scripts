rm(list = ls())
options(stringsAsFactors = F)
{
  library(Seurat)
  library(tidyverse)
  library(clustree)
  library(harmony)
  library(gplots)
  library(SingleR)
  library(celldex)
  library(dplyr)
  library(SeuratObject)
  library(sp)
  library(SeuratDisk)
  library(pheatmap)
  library(scGate)
  library(scDblFinder)
  library(data.table)
  library(celda)
}

set.seed(42)

USE_DECONTX <- requireNamespace("celda", quietly = TRUE)
cat("decontX(celda) 可用:", USE_DECONTX, "\n")

OUT_DIR <- "D:\\zwy\\虚拟\\data\\"
dir.create(OUT_DIR, showWarnings = FALSE)
setwd(OUT_DIR)


fs <- c("19H", "19L", "21H", "21L", "24H", "24L")
base_dir <- "D:\\zwy\\虚拟\\data\\"

#  环境 RNA 标记基因
ambient_sets <- list(
  Surfactant_AT2 = c("SFTPA1", "SFTPA2", "SFTPC", "SFTPB"),
  Club_SCGB      = c("SCGB1A1", "SCGB3A2"),
  Mucus          = c("MUC5B", "MUC5AC"),
  Hemoglobin     = c("HBA1", "HBA2", "HBB")
)
ambient_blacklist <- unique(unlist(ambient_sets))

#1.读取10x + decontX环境RNA校正 + scDblFinder去双细胞（每样本独立）###########################
decontx_summary <- data.frame(sample = fs, mean_contamination = NA_real_,
                              median_contamination = NA_real_)
dbl_summary <- data.frame(sample = fs, n_cells_before = NA_integer_,
                          n_doublets = NA_integer_, doublet_rate = NA_real_)
#存储画图数据
contam_cells <- list()       # decontX 每细胞污染率
dbl_cells    <- list()       # scDblFinder 每细胞 score/class
amb_ba       <- list()       # 环境标记基因 校正前/后检出率
data <- list()

for (i in seq_along(fs)) {
  s <- fs[i]
  cat("\n========== 样本", s, "==========\n")
  raw_mtx <- Read10X(data.dir = file.path(base_dir, s))
  cor_mtx <- raw_mtx
  
  # decontX
  if (USE_DECONTX) {
    sce0 <- SingleCellExperiment::SingleCellExperiment(list(counts = raw_mtx))
    sce0 <- celda::decontX(sce0)
    contam <- sce0$decontX_contamination          # 每个细胞的污染比例估计
    decontx_summary[i, c("mean_contamination", "median_contamination")] <-
      list(round(mean(contam), 4), round(median(contam), 4))
    cat("decontX 平均污染率:", round(mean(contam) * 100, 2), "%\n")
    contam_cells[[s]] <- data.frame(sample = s, contamination = contam) 
    
    cor_mtx <- round(SummarizedExperiment::assay(sce0, "decontXcounts")) # 校正后 counts
    
    # 校正前后环境标记基因的 UMI 占比
    for (nm in names(ambient_sets)) {
      g <- intersect(ambient_sets[[nm]], rownames(raw_mtx))
      if (length(g) == 0) next
      
      # 计算每个细胞中，环境基因 UMI 占总 UMI 的百分比
      pct_bef <- Matrix::colSums(raw_mtx[g, , drop = FALSE]) / Matrix::colSums(raw_mtx) * 100
      pct_aft <- Matrix::colSums(cor_mtx[g, , drop = FALSE]) / Matrix::colSums(cor_mtx) * 100
      
      amb_ba[[length(amb_ba) + 1]] <- data.frame(
        sample = s, set = nm,
        before = round(mean(pct_bef), 4),   # 样本内所有细胞的平均 UMI 占比
        after = round(mean(pct_aft), 4)
      )
    }
  }
  obj <- CreateSeuratObject(counts = cor_mtx, min.features = 300,
                            min.cells = 3, project = s)
  
  #  scDblFinder 
  sce <- SingleCellExperiment::SingleCellExperiment(
    list(counts = obj[["RNA"]]$counts))
  sce <- scDblFinder(sce)
  obj$dbl.class <- sce$scDblFinder.class
  obj$dbl.score <- sce$scDblFinder.score
  dbl_cells[[s]] <- data.frame(sample = s, score = sce$scDblFinder.score,  # [新增图C]
                               class = sce$scDblFinder.class)
  
  n_dbl <- sum(obj$dbl.class == "doublet")
  dbl_summary[i, c("n_cells_before", "n_doublets", "doublet_rate")] <-
    list(ncol(obj), n_dbl, round(n_dbl / ncol(obj), 4))
  cat("双细胞:", n_dbl, "/", ncol(obj), "=", round(100 * n_dbl / ncol(obj), 2), "%\n")
  
  obj <- subset(obj, cells = colnames(obj)[obj$dbl.class == "singlet"])
  data[[i]] <- obj
}

print(decontx_summary); fwrite(decontx_summary, "01_decontx_contamination_summary.csv")
print(dbl_summary);     fwrite(dbl_summary, "01_doublet_summary_per_sample.csv")

#去除前后对比图 
grp <- if_else(str_sub(fs, -1) == "H", "High", "Low")

# 图A：decontX 每样本污染率分布
if (USE_DECONTX && length(contam_cells) > 0) {
  df_cont <- bind_rows(contam_cells)
  pA <- ggplot(df_cont, aes(x = sample, y = contamination)) +
    geom_violin(scale = "width", fill = "grey80") +
    geom_boxplot(width = 0.15, outlier.size = 0.2) +
    theme_classic() + labs(y = "decontX contamination per cell",
                           title = "decontX estimated contamination")
  ggsave("01A_decontx_contamination_violin.png", pA, width = 8, height = 5, dpi = 300)
}

# 图B：decontX 环境标记基因 校正前/后 检出率
if (USE_DECONTX && length(amb_ba) > 0) {
  df_ba <- bind_rows(amb_ba) %>%
    pivot_longer(c(before, after), names_to = "stage", values_to = "pct") %>%
    mutate(stage = factor(stage, levels = c("before", "after")))
  fwrite(df_ba, "01B_decontx_marker_before_after.csv")
  pB <- ggplot(df_ba, aes(x = sample, y = pct, fill = stage)) +
    geom_col(position = "dodge") + facet_wrap(~set, scales = "free_y") +
    scale_fill_manual(values = c(before = "#E5538E", after = "#3D7BC4")) +
    theme_classic() + 
    labs(y = "Mean ambient gene UMI (%)",  
         title = "Ambient marker detection before vs after decontX")
  ggsave("01B_decontx_marker_before_after.png", pB, width = 10, height = 6, dpi = 300)
}


# 图C：scDblFinder score 分布密度图
df_dbl <- bind_rows(dbl_cells)
pC <- ggplot(df_dbl, aes(x = score, fill = class)) +
  geom_density(alpha = 0.6) + facet_wrap(~sample, scales = "free_y") +
  scale_fill_manual(values = c(singlet = "#3D7BC4", doublet = "#E5538E")) +
  theme_classic() + labs(x = "scDblFinder doublet score",
                         title = "scDblFinder score distribution")
ggsave("01C_scDblFinder_score_density.png", pC, width = 10, height = 6, dpi = 300)

# 图D：每样本双细胞率柱状图
df_rate <- dbl_summary %>% mutate(group = grp)
pD <- ggplot(df_rate, aes(x = sample, y = doublet_rate * 100, fill = group)) +
  geom_col() + theme_classic() +
  labs(y = "Doublet rate (%)", title = "scDblFinder doublet rate per sample")
ggsave("01D_doublet_rate_barplot.png", pD, width = 7, height = 5, dpi = 300)

#合并
scobj <- merge(x = data[[1]], y = data[-1], add.cell.ids = fs)

#2.质控 ########################################################################
scobj[["mitoRatio"]] <- PercentageFeatureSet(scobj, pattern = "^MT-")
scobj[["log10GenesPerUMI"]] <- log10(scobj$nFeature_RNA) / log10(scobj$nCount_RNA)
scobj[["HbRatio"]]  <- PercentageFeatureSet(scobj, pattern = "^HB[^(p)]")
scobj[["RiboRatio"]] <- PercentageFeatureSet(scobj, pattern = "^RP[SL]")

VlnPlot(scobj, features = c("nFeature_RNA", "nCount_RNA", "mitoRatio", "HbRatio",
                            "RiboRatio", "log10GenesPerUMI"), ncol = 6, pt.size = 0)
ggsave("02_QC_before_filtering.png", width = 18, height = 5, dpi = 300)

scobj <- subset(scobj, subset = nFeature_RNA > 300 & nFeature_RNA < 3000 &
                  nCount_RNA > 500 & nCount_RNA < 20000 &
                  log10GenesPerUMI > 0.80 & HbRatio < 3 & mitoRatio < 12)

VlnPlot(scobj, features = c("nFeature_RNA", "nCount_RNA", "mitoRatio", "HbRatio",
                            "RiboRatio", "log10GenesPerUMI"), ncol = 6, pt.size = 0)
ggsave("02_QC_after_filtering.png", width = 18, height = 5, dpi = 300)
table(scobj$orig.ident)

#3.分组 ########################################################################
scobj$sample <- scobj$orig.ident
scobj$group  <- if_else(str_sub(scobj$orig.ident, -1) == "H", "High", "Low")
table(scobj$group, scobj$sample)

# 回应"ribosome=质量差异"质疑 
qc_by_sample <- scobj@meta.data %>%
  group_by(sample, group) %>%
  summarise(n_cells = n(),
            median_nFeature = median(nFeature_RNA),
            median_nCount   = median(nCount_RNA),
            median_mito     = median(mitoRatio),
            median_Hb       = median(HbRatio),
            median_Ribo     = median(RiboRatio), .groups = "drop")
fwrite(qc_by_sample, "02_qc_metrics_by_sample_group.csv")
print(qc_by_sample)

wilcox_qc <- sapply(c("median_nFeature", "median_nCount", "median_mito",
                      "median_Hb", "median_Ribo"), function(v) {
                        wilcox.test(qc_by_sample[[v]][qc_by_sample$group == "High"],
                                    qc_by_sample[[v]][qc_by_sample$group == "Low"])$p.value
                      })
fwrite(data.frame(metric = names(wilcox_qc), p_value = wilcox_qc),
       "02_qc_metrics_high_vs_low_wilcox.csv")
print(wilcox_qc)

scobj[["RNA"]] <- JoinLayers(scobj[["RNA"]])


#4.标准化&高变基因&归一化&PCA ##################################################
scobj <- NormalizeData(scobj)
scobj <- FindVariableFeatures(scobj, selection.method = "vst", nfeatures = 2000)
scobj <- ScaleData(scobj, features = rownames(scobj))
scobj <- RunPCA(scobj, features = VariableFeatures(object = scobj),
                reduction.name = "pca")
saveRDS(scobj, file = "03_scobj_qc_dbl_pca.rds")

scobj <- readRDS("D:/zwy/虚拟/data/03_scobj_qc_dbl_pca.rds")
                 
#5.整合（Harmony） #############################################################
scobj <- RunUMAP(scobj, reduction = "pca", dims = 1:20, reduction.name = "umap")
DimPlot(scobj, reduction = "umap", group.by = "orig.ident")
ggsave("04_umap_by_sample_before_harmony.png", width = 8, height = 6, dpi = 300)

scobj <- RunHarmony(scobj, reduction = "pca", group.by.vars = "orig.ident",
                    reduction.save = "harmony")
scobj <- RunUMAP(scobj, reduction = "harmony", dims = 1:20, reduction.name = "umap")
DimPlot(scobj, reduction = "umap", group.by = "orig.ident")
ggsave("04_umap_by_sample_after_harmony.png", width = 8, height = 6, dpi = 300)


saveRDS(scobj, file = "03_scobj_qc_dbl_pca.rds")

scobj <- readRDS("D:/zwy/虚拟/data/03_scobj_qc_dbl_pca.rds")
#6.提取CD8T细胞（scGate） ######################################################
load("F:/原始数据/Orthogonal/scGateModels.Rdata")
scobj <- scGate(scobj, scGateModels$human$generic$CD8T,
                additional.signatures = list(
                  "G1S" = scGate::genes.blacklist.default$Hs$cellCycle.G1S,
                  "G2M" = scGate::genes.blacklist.default$Hs$cellCycle.G2M))
table(scobj$is.pure, scobj$orig.ident)
scobjcd8 <- subset(scobj, subset = is.pure == "Pure")

# CD8 亚群分析################
scobjcd8 <- NormalizeData(scobjcd8)
scobjcd8 <- FindVariableFeatures(scobjcd8, selection.method = "vst", nfeatures = 2000)
scobjcd8 <- ScaleData(scobjcd8, features = rownames(scobjcd8))
scobjcd8 <- RunPCA(scobjcd8, features = VariableFeatures(object = scobjcd8),
                   reduction.name = "pca")
scobjcd8 <- RunHarmony(scobjcd8, reduction = "pca", group.by.vars = "orig.ident",
                       reduction.save = "harmony")
scobjcd8 <- RunUMAP(scobjcd8, reduction = "harmony", dims = 1:20,
                    reduction.name = "umap")


#1.降维聚类###############
ElbowPlot(scobjcd8,ndims = 50)
ggsave("ElbowPlot.pdf",width = 14,height = 12,dpi = 300)
#降维聚类流程
scobjcd8<- FindNeighbors(scobjcd8, reduction = "harmony", dims = 1:20)
### 设置多个resolution选择合适的resolution(分辨率)
scobjcd8 <- FindClusters(scobjcd8, resolution = seq(0.1,1,0.1))
DimPlot(scobjcd8, reduction = "umap", 
        group.by = paste0("RNA_snn_res.",seq(0.2,1,0.1)), 
        ncol = 3, label = T) & NoLegend()
ggsave("MUMAP.pdf",width = 12,height = 10,dpi = 300)

# 聚类树观察聚类情况
clustree(scobjcd8)
ggsave("clustree2.pdf",width = 10,height = 10,dpi = 300)

# 设置分辨率
scobjcd8$RNA_snn_res.0.2

Idents(scobjcd8) <- "RNA_snn_res.0.2"

scobjcd8$seurat_clusters <- Idents(scobjcd8)

scobjcd8<- RunUMAP(scobjcd8, dims = 1:20, reduction = "harmony")
#scobjcd8<- RunTSNE(scobjcd8, dims = 1:20, reduction = "harmony")

#scobjcd8<-subset(scobjcd8,idents = c(0,1,2,3,4,5))
DimPlot(scobjcd8,reduction = "umap",label = T,label.size = 10,pt.size = 1)  + ggtitle("Harmony")
ggsave("UMAP.pdf",width = 12,height = 10,dpi = 300)

DimPlot(scobjcd8,reduction = "umap",split.by = "orig.ident")
DimPlot(scobjcd8,reduction = "umap",split.by = "group")

##手动注释
all_markersCD8 <- FindAllMarkers(object = scobjcd8,
                                 logfc.threshold = 0.25,
                                 min.pct = 0.1)

filter.geneCD8 <- all_markersCD8 %>% dplyr::select(gene,everything()) %>% subset(p_val < 0.05)

top10CD8 <- filter.geneCD8 %>% group_by(cluster) %>% top_n(n = 10,wt = avg_log2FC)

write.csv(filter.gene2,"filter.gene2.csv",row.names = T)

marker <- c(
  "CCR7", "SELL", "LEF1", "TCF7", "IL7R",
  "ZNF683", "HOPX", "KLRC1", "XCL1", "CAPG", "LMNA", "PHLDA1", "SPRY1", "CD9",
  
  "FGFBP2", "CX3CR1", "FCGR3A", "LAIR2", "PRSS23",
  "GIMAP7", "KLRG1","EOMES", "SLAMF7", "CASP1", "GIMAP1", "GIMAP5", "CD27", 
  "GZMK", "CCL4L2", "CCL3", "CCL3L1", "IFNG","CRTAM", "TNFSF9"
)

DotPlot(scobjcd8, 
        features = marker,
        dot.scale = 14,           
        col.min = -2.5,
        col.max = 2.5,
        scale.by = "radius"
) + 
  theme_bw(base_size = 14) +
  theme(
    # 网格线 - 与原图类似的虚线网格
    panel.grid.major = element_line(color = "grey85", size = 0.8, linetype = "dotted"),
    panel.grid.minor = element_line(color = "grey92", size = 0.45, linetype = "dotted"),
    
    # 边框粗一些
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    
    # 轴文本
    axis.text.y = element_text(size = 13, color = "black"),
    axis.text.x = element_text(size = 11, angle = 45, hjust = 1, vjust = 1, color = "black"),
    axis.title = element_blank(),
    
    # 图例
    legend.position = "right",
    legend.margin = margin(0, 0, 0, 10)
  ) +
  scale_color_gradient2(
    low = "#2166ac", 
    mid = "#f7f7f7", 
    high = "#dc95b1",
    midpoint = 0,
    name = "Average Expression"
  ) +
  scale_size_continuous(
    name = "Percent Expressed",
    range = c(0.5, 10),
    breaks = c(0, 25, 50, 75, 100)
  ) +
  guides(
    color = guide_colorbar(order = 1),
    size = guide_legend(order = 2, override.aes = list(color = "black"))
  )

#2.cluster重命名####################################################################
celltype <- data.frame(clusterID = 0:5,celltype = "unkown")
celltype[celltype$clusterID %in% c(0),2] ="Tem_1"
celltype[celltype$clusterID %in% c(1,5),2] = "Trm"
celltype[celltype$clusterID %in% c(2),2] = "Naive"
celltype[celltype$clusterID %in% c(3),2] = "TEMRA_like"
celltype[celltype$clusterID %in% c(4),2] = "Tem_2"

scobjcd8@meta.data$celltype <- "NA"
for (i in 1:nrow(celltype)) {
  scobjcd8@meta.data[which(scobjcd8@meta.data$seurat_clusters == celltype$clusterID[i]),"celltype"] <- celltype$celltype[i]
}
table(scobjcd8@meta.data$celltype)
#可视化
library(RColorBrewer)

# 定义颜色
celltype_colors <- c(
  "Naive"   = "#8DD3C7",
  "TEMRA_like"   = "#F29E73",
  "Tem_1"   = "#BEBADA",
  "Tem_2"   = "#dc95b1",
  "Trm"     = "#c6d692"
)


# 提取meta.data信息
meta_data <- scobjcd8@meta.data

p1 <- meta_data %>%
  group_by(orig.ident, celltype) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(orig.ident) %>%
  mutate(proportion = count / sum(count) * 100) %>%
  ggplot(aes(x = orig.ident, y = proportion, fill = as.factor(celltype))) +
  geom_bar(stat = "identity", position = "stack") +
  labs(
    title = "Cell Type Composition by Sample",
    x = "Sample (orig.ident)",
    y = "Percentage of Cells (%)",
    fill = "Seurat Clusters"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.title = element_text(size = 12),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
  ) +
  scale_fill_manual(values = celltype_colors)  # 使用固定颜色

print(p1)



# 绘制UMAP
DimPlot(scobjcd8, 
        reduction = "umap", 
        group.by = "celltype",  
        cols = celltype_colors,
        label = F,
        repel = TRUE,split.by = "group") +
  theme_minimal() +
  ggtitle("UMAP Plot by Cell Type")


marker <- c(
  "CCR7", "SELL", "LEF1", "TCF7", "IL7R",
  "ZNF683", "HOPX", "KLRC1", "XCL1", "CAPG", "LMNA", "PHLDA1", "SPRY1", "CD9",
  "GIMAP7", "KLRG1","EOMES", "SLAMF7", "CASP1", "GIMAP1", "GIMAP5", "CD27",
  "IFNG","CRTAM", "TNFSF9",
  "FGFBP2", "CX3CR1", "FCGR3A", "LAIR2", "PRSS23",
   
  "GZMK", "CCL4L2", "CCL3", "CCL3L1"
)

DotPlot(scobjcd8,
        features = marker,
        group.by = "celltype",   
        dot.scale = 14,
        col.min = -2.5,
        col.max = 2.5,
        scale.by = "radius"
) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_line(color = "grey85", size = 0.8, linetype = "dotted"),
    panel.grid.minor = element_line(color = "grey92", size = 0.45, linetype = "dotted"),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.text.y = element_text(size = 13, color = "black"),
    axis.text.x = element_text(size = 11, angle = 45, hjust = 1, vjust = 1, color = "black"),
    axis.title = element_blank(),
    legend.position = "right",
    legend.margin = margin(0, 0, 0, 10)
  ) +
  scale_color_gradient2(
    low = "#2166ac",
    mid = "#f7f7f7",
    high = "#dc95b1",
    midpoint = 0,
    name = "Average Expression"
  ) +
  scale_size_continuous(
    name = "Percent Expressed",
    range = c(0.5, 10),
    breaks = c(0, 25, 50, 75, 100)
  ) +
  guides(
    color = guide_colorbar(order = 1),
    size = guide_legend(order = 2, override.aes = list(color = "black"))
  )

saveRDS(scobjcd8, file = "scobjcd8_dbl_pca.rds")

scobjcd8 <- readRDS("D:/zwy/虚拟/data/scobjcd8_dbl_pca.rds")
write.csv(
  data.frame(
    barcode = colnames(scobjcd8),
    raw_nCount = Matrix::colSums(GetAssayData(scobjcd8, layer = "counts"))
  ),
  "raw_ncount.csv",
  row.names = FALSE
)

#3.Milo#####################################################################################
library(miloR)
library(SingleCellExperiment)
library(edgeR)

# 确保 group 以 Low 为参照，方便后续看 High 的 logFC
scobjcd8$group <- factor(scobjcd8$group, levels = c("Low", "High"))

# 提取 Patient ID (19, 21, 24)
scobjcd8$Patient <- factor(substr(scobjcd8$sample, 1, 2))
# 检查一下是否提取正确
print(table(scobjcd8$Patient, scobjcd8$group))

# 转换为 SingleCellExperiment (Milo 要求的数据格式)
sce <- as.SingleCellExperiment(scobjcd8, assay = "RNA")


# 2. 构建 Milo 对象并定义 Neighborhoods
sce_milo <- Milo(sce)


reducedDims(sce_milo)
harmony_name <- "HARMONY" 


# 建立 KNN 图
sce_milo <- buildGraph(sce_milo, k = 30, d = 20, reduced.dim = harmony_name)
# 定义 Neighborhoods（默认 prop=0.1，即取 10% 的细胞作为中心）
sce_milo <- makeNhoods(sce_milo, prop = 0.1, k = 30, d = 20, refined = TRUE, reduced_dims = harmony_name)

# 计算每个样本在每个 neighborhood 里的细胞数
sce_milo <- countCells(sce_milo, meta.data = as.data.frame(colData(sce_milo)), sample = "sample")


# 3. 关键：设置配对模型 (Paired Design)
# 提取元数据构建 design
design_df <- data.frame(colData(sce_milo))[, c("sample", "group", "Patient")]
design_df <- unique(design_df)
rownames(design_df) <- design_df$sample

# 生成设计矩阵，将 Patient 作为协变量（即配对因素）
design <- model.matrix(~ Patient + group, data = design_df)


# 4. 差异丰度检验 (Differential Abundance)

sce_milo <- calcNhoodDistance(sce_milo, d = 20, reduced.dim = harmony_name)

# 运行检验
da_results <- testNhoods(sce_milo, 
                         design = ~ Patient + group, 
                         design.df = design_df, 
                         reduced.dim = harmony_name,
                         spatialFDR = TRUE)
# 把 celltype 注释上去
da_results <- annotateNhoods(sce_milo, da_results, coldata_col = "celltype")

# # 过滤掉混合的 Nhood
# da_results$celltype <- ifelse(da_results$celltype_fraction < 0.5, "Mixed", da_results$celltype)
# 
# # 按细胞类型画图
# 
# # 过滤掉 Mixed
# da_results_clean <- da_results[da_results$celltype != "Mixed", ]

# 画图
p_beeswarm_cell <- plotDAbeeswarm(da_results_clean, group.by = "celltype", alpha = 0.15)
ggsave("Milo_Beeswarm_celltype.pdf", p_beeswarm_cell, width = 6, height = 4)

p_beeswarm_cell <- plotDAbeeswarm(da_results, group.by = "celltype", alpha = 0.15)
ggsave("Milo_Beeswarm_celltype.pdf", p_beeswarm_cell, width = 6, height = 4)
# 查看结果：SpatialFDR 是你的显著性指标，logFC 是丰度变化
head(da_results)

# 保存结果到本地
write.csv(da_results, "Milo_DA_results_paired.csv", row.names = FALSE)


# 可视化 
# 图 A：火山图/Beeswarm 图
p_beeswarm <- plotDAbeeswarm(da_results, group.by = "group")
ggsave("Milo_Beeswarm.pdf", p_beeswarm, width = 6, height = 4)

# 图 B：在 UMAP 上显示丰度变化（红色增多，蓝色减少）
sce_milo <- buildNhoodGraph(sce_milo)
p_umap <- plotNhoodGraphDA(sce_milo, da_results, alpha = 0.15) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red")
ggsave("Milo_UMAP_DA.pdf", p_umap, width = 7, height = 6)


#图 c计算每个样本的 TEMRA_like 细胞比例
cell_prop <- scobjcd8@meta.data %>%
  group_by(sample, Patient, group) %>%
  summarise(
    total_cells = n(),
    temra_cells = sum(celltype == "TEMRA_like"),
    proportion = temra_cells / total_cells * 100,
    .groups = "drop"
  )

# 确保 group 的因子顺序
cell_prop$group <- factor(cell_prop$group, levels = c("Low", "High"))

# 2. 画配对连线图
p_paired <- ggplot(cell_prop, aes(x = group, y = proportion)) +
  # 画灰色的连线，将同一个病人的两点连起来
  geom_line(aes(group = Patient), color = "grey60", size = 1) +
  # 画点，按组别上色
  geom_point(aes(fill = group), size = 4, shape = 21, color = "black", stroke = 1) +
  # 突出显示三个病人的点
  scale_fill_manual(values = c("Low" = "#3D7BC4", "High" = "#E5538E")) +
  theme_classic() +
  labs(
    title = "TEMRA-like Cell Proportion (Paired)",
    x = "FDG Avidity Group",
    y = "TEMRA-like Proportion (%)"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave("Paired_Cell_Proportion_TEMRA.pdf", p_paired, width = 4, height = 5)


# 亚群比例的配对检验
prop_tbl <- scobjcd8@meta.data %>%
  count(patient, sample, group, celltype) %>%
  group_by(sample) %>% mutate(prop = n / sum(n)) %>% ungroup()
fwrite(prop_tbl, "07_subset_proportions_per_sample.csv")

temra_prop <- prop_tbl %>% filter(celltype == "TEMRA") %>% arrange(patient, group)
x <- temra_prop$prop[temra_prop$group == "High"]
y <- temra_prop$prop[temra_prop$group == "Low"]
print(wilcox.test(x, y, paired = TRUE))   # 配对 Wilcoxon，写入正文

#4.pseudobulk 配对 DE（edgeR, design ~ patient + group）----------
run_pseudobulk_de <- function(obj, celltypes = NULL, tag = "allCD8",
                              exclude_ribo = FALSE) {
  mdx <- obj@meta.data
  cells <- colnames(obj)
  if (!is.null(celltypes)) cells <- cells[mdx[cells, "celltype"] %in% celltypes]
  cts <- obj[["RNA"]]$counts[, cells, drop = FALSE]
  if (exclude_ribo) cts <- cts[!grepl("^RP[SL]", rownames(cts)), , drop = FALSE]
  md2 <- mdx[cells, ]
  samples <- unique(md2$sample)
  pb <- sapply(samples, function(s)
    Matrix::rowSums(cts[, md2$sample == s, drop = FALSE]))
  pb <- as.matrix(pb)
  design_df <- data.frame(
    sample  = samples,
    patient = factor(str_remove(samples, "[HL]$")),
    group   = factor(if_else(str_sub(samples, -1) == "H", "High", "Low"),
                     levels = c("Low", "High"))
  )
  design <- model.matrix(~ patient + group, data = design_df)
  y <- DGEList(counts = pb)
  keep <- filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = "groupHigh")
  res <- topTags(qlf, n = Inf)$table
  res$gene <- rownames(res)
  fwrite(res, paste0("08_DE_pseudobulk_", tag, "_HighVsLow.csv"))
  cat(tag, ": FDR<0.05 且 |logFC|>0.25 的基因数 =",
      sum(res$FDR < 0.05 & abs(res$logFC) > 0.25), "\n")
  invisible(res)
}

res_all        <- run_pseudobulk_de(scobjcd8, tag = "allCD8")
res_all_noribo <- run_pseudobulk_de(scobjcd8, tag = "allCD8_noRibo",
                                    exclude_ribo = TRUE)   # ribosome 稳健性
res_temra      <- run_pseudobulk_de(scobjcd8, celltypes = "TEMRA", tag = "TEMRA")
res_temra_noribo <- run_pseudobulk_de(scobjcd8, celltypes = "TEMRA",
                                      tag = "TEMRA_noRibo", exclude_ribo = TRUE)

# 火山图
res_all %>% mutate(sig = FDR < 0.05 & abs(logFC) > 0.25) %>%
  ggplot(aes(logFC, -log10(FDR), color = sig)) + geom_point(size = 0.6) +
  scale_color_manual(values = c("grey70", "#E5538E")) + theme_classic() +
  ggtitle("Pseudobulk DE (paired), all CD8")
ggsave("08_volcano_allCD8_paired.png", width = 6, height = 5, dpi = 300)

# 5.KEGG 富集（clusterProfiler）#############################
library(clusterProfiler); library(org.Hs.eg.db)
deg <- res_all %>% filter(FDR < 0.05, abs(logFC) > 0.25)
if (nrow(deg) > 10) {
  eg <- bitr(deg$gene, fromType = "SYMBOL", toType = "ENTREZID",
             OrgDb = org.Hs.eg.db)
  kk <- enrichKEGG(gene = eg$ENTREZID, organism = "hsa",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05)
  if (!is.null(kk) && nrow(as.data.frame(kk)) > 0) {
    fwrite(as.data.frame(kk), "09_KEGG_allCD8_pairedDEG.csv")
    ggsave("09_KEGG_dotplot.png", dotplot(kk, showCategory = 15),
           width = 8, height = 6, dpi = 300)
  }
}
# TEMRA 亚群单独富集
deg_t <- res_temra %>% filter(FDR < 0.05, abs(logFC) > 0.25)
if (nrow(deg_t) > 10) {
  eg_t <- bitr(deg_t$gene, "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db)
  kk_t <- enrichKEGG(eg_t$ENTREZID, organism = "hsa",
                     pAdjustMethod = "BH", pvalueCutoff = 0.05)
  if (!is.null(kk_t)) fwrite(as.data.frame(kk_t), "09_KEGG_TEMRA_pairedDEG.csv")
}




#6.UCell#####################################################################
library(Seurat); library(dplyr); library(ggplot2); library(ggrepel); library(limma); library(edgeR)
library(UCell); library(clusterProfiler); library(org.Hs.eg.db)

# 算UCell 打分
sig_lists <- list(
  Naive_memory   = c("TCF7","LEF1","SELL","CCR7", "CD27", "CD28", "BACH2"),
  Cytotoxicity   = c("PRF1","GZMB","GNLY","NKG7","GZMA","GZMH", "KLRD1","CTSC"),
  Exhaustion     = c("PDCD1","LAG3","HAVCR2","TOX","TIGIT", "CTLA4", "ENTPD1"),
  Tissue_Res     = c("CD69","ITGA1","CXCR6","ZNF683","ITGAE", "CXCR3"),
  Proliferation  = c("MKI67","TOP2A","STMN1"),
  Terminal_Eff   = c("KLRG1","CX3CR1","FGFBP2","FCGR3A", "TBX21", "S1PR5", "LAIR1", "NKG")
)

# 确保因子顺序合理
scobjcd8$celltype <- factor(scobjcd8$celltype, levels = c("Naive", "Tem_1", "Tem_2", "TEMRA_like", "Trm"))
scobjcd8$group <- factor(scobjcd8$group, levels = c("Low", "High"))

# 获取需要画图的基因集名称
score_cols <- c("Naive_memory_score", "Cytotoxicity_score", "Exhaustion_score", "Tissue_Res_score", "Terminal_Eff_score")


library(UCell)
library(ggplot2)
library(dplyr)
library(tidyr)


# 0. 统一的细胞类型顺序与配色 
CT_ORDER <- c("Naive", "TEMRA_like", "Tem_1", "Tem_2", "Trm")
CT_COLORS <- c("Naive"="#66C2A5", "TEMRA_like"="#FC8D62", "Tem_1"="#8DA0CB",
               "Tem_2"="#E78AC3", "Trm"="#A6D854")

# 
scobjcd8$celltype <- factor(scobjcd8$celltype, levels = CT_ORDER)
# 提取 Patient 用于配对
scobjcd8$Patient <- factor(substr(scobjcd8$sample, 1, 2))



# 图 C: 五个功能签名 × 亚群
keep_sigs <- setdiff(names(sig_lists), "Proliferation")
sig_cols_c <- paste0(keep_sigs, "_score")

pC <- VlnPlot(scobjcd8, features = sig_cols_c, group.by = "celltype",
              pt.size = 0, ncol = 5, adjust = 1.2, 
              cols = CT_COLORS) +  # <--- 使用你的自定义配色
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.title.x = element_blank(),
        plot.title = element_text(size = 10, face = "bold"),
        legend.position = "none") # VlnPlot 多图默认自带图例，可以关掉

ggsave("fig2C_signatures_violin.pdf", pC, width = 16, height = 4)



# 图 D: 全功能评分热图（患者级别）
df <- scobjcd8@meta.data %>%
  dplyr::select(sample, celltype, group, all_of(score_cols)) %>%
  group_by(sample, celltype, group) %>%
  summarise(across(all_of(score_cols), mean), .groups = "drop") %>%
  pivot_longer(all_of(score_cols), names_to = "signature", values_to = "score") %>%
  mutate(signature = gsub("_score", "", signature),
         celltype = factor(celltype, levels = CT_ORDER))

# 标准化
zdf <- df %>%
  group_by(signature) %>%
  mutate(z = as.numeric(scale(score))) %>% ungroup() %>%
  mutate(combo = paste(sample, celltype, sep = "\n"))

# 提取 TEMRA_like 热图
zdf_temra <- zdf %>% filter(celltype == "TEMRA_like")

pD <- ggplot(zdf_temra, aes(x = combo, y = signature, fill = z)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", z)), size = 2.8) +
  scale_fill_gradient2(low = "#4C72B0", mid = "white", high = "#C44E52", name = "Z-score") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
  labs(x = NULL, y = NULL, title = "Functional signatures in TEMRA_like cells")

ggsave("fig2D_functional_heatmap.pdf", pD, width = 8, height = 4)



# 图 F: TEMRA_like 终末效应评分：样本级配对（连线图）
dfF <- scobjcd8@meta.data %>%
  filter(celltype == "TEMRA_like") %>%
  group_by(sample, group, Patient) %>%
  summarise(mean_score = mean(Terminal_Eff_score), .groups = "drop")

# 画图
pF <- ggplot(dfF, aes(x = group, y = mean_score, fill = group)) +
  geom_boxplot(width = 0.45, outlier.shape = NA, alpha = 0.4) +
  # 关键：画配对连线
  geom_line(aes(group = Patient), color = "grey60", linewidth = 0.8) +
  geom_point(size = 3.5, color = "black", shape = 21) +
  scale_fill_manual(values = c(Low = "#4C72B0", High = "#DD4B4B"), guide = "none") +
  theme_classic() +
  labs(x = NULL, y = "Terminal effector score (mean per sample)",
       title = "TEMRA_like functional maturity (Paired)")

ggsave("fig2F_temra_effector_score.pdf", pF, width = 4.5, height = 5)

# 打印配对 t 检验结果
# 1. 提取 Low 组的数据，并强制按照 Patient 排序
low_vec <- dfF %>% filter(group == "Low") %>% arrange(Patient) %>% pull(mean_score)

# 2. 提取 High 组的数据，并强制按照 Patient 排序
high_vec <- dfF %>% filter(group == "High") %>% arrange(Patient) %>% pull(mean_score)

# 3. 运行配对 t 检验
paired_res <- t.test(high_vec, low_vec, paired = TRUE)
print(paired_res)

# print(paired_res)
# 
# Paired t-test
# 
# data:  high_vec and low_vec
# t = -4.1396, df = 2, p-value = 0.0537
# alternative hypothesis: true mean difference is not equal to 0
# 95 percent confidence interval:
#   -0.34298808  0.00662354
# sample estimates:
#   mean difference 
# -0.1681823 
# 
# > 

#7.########五个火山图#################
library(ggplot2)
library(ggrepel)
library(dplyr)
library(patchwork)
library(writexl) 

# 
celltypes <- c("All", "Naive", "TEMRA_like", "Tem_1", "Trm")
plot_list <- list()

# 2. 循环画每一个火山图
for (ct in celltypes) {
  df <- de_all_groups %>% filter(grp == ct)
  if (nrow(df) == 0) next
  
  df <- df %>% 
    mutate(
      plot_sig = case_when(
        FDR < 0.05 & logFC > 0.25 ~ "Up in High",
        FDR < 0.05 & logFC < -0.25 ~ "Up in Low",
        TRUE ~ "NS"
      )
    )
  
  noise_pattern <- "^RP[LS]|^MT-|^MALAT1$|^ACTB$|^B2M$"
  lab_top <- df %>% filter(plot_sig == "Up in High", !grepl(noise_pattern, gene)) %>% 
    slice_max(logFC, n = 5, with_ties = FALSE)
  lab_bot <- df %>% filter(plot_sig == "Up in Low", !grepl(noise_pattern, gene)) %>% 
    slice_min(logFC, n = 5, with_ties = FALSE)
  label_df <- bind_rows(lab_top, lab_bot)
  
  y_max <- max(-log10(df$FDR), na.rm = TRUE) * 1.1
  if(is.infinite(y_max) || is.na(y_max)) y_max <- 5
  x_max <- max(abs(df$logFC), na.rm = TRUE) * 1.1
  if(is.infinite(x_max) || is.na(x_max)) x_max <- 3
  
  # 画单个火山图
  p <- ggplot(df, aes(x = logFC, y = -log10(FDR), color = plot_sig)) +
    geom_point(data = filter(df, plot_sig == "NS"), size = 0.5, alpha = 0.4, color = "#DEDEDE") +
    geom_point(data = filter(df, plot_sig != "NS"), size = 0.8, alpha = 0.8) +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey50", size = 0.3) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50", size = 0.3) +
    geom_text_repel(data = label_df, aes(label = gene),
                    size = 2, fontface = "italic", seed = 42,
                    box.padding = 0.3, point.padding = 0.1,
                    min.segment.length = 0, segment.size = 0.2,
                    max.overlaps = Inf) +
    scale_color_manual(values = c("Up in High" = "#DD4B4B", 
                                  "Up in Low" = "#4C72B0", 
                                  "NS" = "#DEDEDE")) +
    coord_cartesian(ylim = c(0, y_max), xlim = c(-x_max, x_max)) +
    theme_classic(base_size = 10) +
    labs(title = ct, x = expression(log[2]~FC), y = expression(-log[10]~FDR)) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11, 
                                background = element_rect(fill = "grey80", color = NA), 
                                margin = margin(t = 2, b = 2)),
      legend.position = "none", 
      panel.border = element_rect(color = "black", fill = NA, size = 0.5)
    )
  
  plot_list[[ct]] <- p
}

# 3. 将 5 张图横向拼接，并提取图例放在顶部
p_final <- wrap_plots(plot_list, ncol = 5, guides = "collect") + 
  plot_annotation(
    caption = "Differential expression at patient level (Paired design, edgeR)",
    theme = theme(plot.caption = element_text(hjust = 0.5, face = "italic"))
  ) & theme(legend.position = "bottom") # 这里的 & 会把主题应用到所有子图

# 保存带图例的 PDF
ggsave("fig2_volcano_1x5_with_legend.pdf", p_final, width = 16, height = 4)


#cd8组间kegg#################
library(msigdbr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(ggplot2)
library(writexl) # 用于导出 Excel

# 1. 获取本地人类 KEGG 基因集
m_df <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG")
term2gene <- m_df[, c("gs_name", "entrez_gene")]

# 2. 修改 run_kegg_simple 函数
run_kegg_local <- function(genes, label) {
  if(length(genes) < 10) return(NULL)
  
  entrez <- tryCatch({
    bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  }, error = function(e) return(NULL))
  
  if (is.null(entrez) || length(entrez) == 0) return(NULL)
  
  res <- enricher(entrez, TERM2GENE = term2gene, pvalueCutoff = 0.1, qvalueCutoff = 0.2)
  
  if (is.null(res) || nrow(as.data.frame(res)) == 0) return(NULL)
  
  df <- as.data.frame(res)
  df$Description <- gsub("KEGG_", "", df$Description)
  df$Description <- gsub("_", " ", df$Description)
  df$Regulation <- label
  return(df)
}

# 3. 提取上下调基因
genes_up <- df_all %>% filter(PValue < 0.1, logFC > 0.25) %>% pull(gene) %>% unique()
genes_down <- df_all %>% filter(PValue < 0.1, logFC < -0.25) %>% pull(gene) %>% unique()

kegg_up <- run_kegg_local(genes_up, "Up in High")
kegg_down <- run_kegg_local(genes_down, "Up in Low (Down in High)")

# 4. 合并结果
kegg_both <- bind_rows(kegg_up, kegg_down)

if(nrow(kegg_both) > 0) {
  

  # 导出原始/干净的 KEGG 结果到 Excel
  
  
  kegg_clean_export <- kegg_both %>%
    filter(
      !grepl("ALZHEIMERS|PARKINSONS|HUNTINGTONS|AMYOTROPHIC", Description, ignore.case = TRUE),
      !grepl("CANCER|LEUKEMIA|CARCINOMA|MELANOMA", Description, ignore.case = TRUE),
      !grepl("GRAFT|ALLOGRAFT|DIABETES|ASTHMA|DILATED CARDIOMYOPATHY", Description, ignore.case = TRUE),
      !grepl("LEISHMANIA|ESCHERICHIA|AMOEBIASIS|MALARIA", Description, ignore.case = TRUE),
      !grepl("MYOCARDITIS|THYROID", Description, ignore.case = TRUE)
    )
  
  # 保存为 Excel（分为 Up in High 和 Up in Low 两个 Sheet）
  export_list <- list(
    "Up_in_High" = kegg_clean_export %>% filter(Regulation == "Up in High"),
    "Up_in_Low"  = kegg_clean_export %>% filter(Regulation == "Up in Low (Down in High)")
  )
  
  write_xlsx(export_list, "CD8_Pseudobulk_KEGG_results.xlsx")
  message("KEGG 结果已成功保存为: CD8_Pseudobulk_KEGG_results.xlsx")
  
 
  # 5. 画图
  plot_data <- kegg_clean_export %>%
    group_by(Regulation) %>%
    arrange(p.adjust) %>%
    slice_head(n = 15) %>%
    ungroup() %>%
    mutate(
      Regulation = factor(Regulation, levels = c("Up in High", "Up in Low (Down in High)"))
    )
  
  p_updown_kegg <- ggplot(plot_data, aes(x = Regulation, y = Description)) +
    geom_point(aes(size = Count, color = -log10(p.adjust))) +
    scale_color_gradientn(colours = c("#4C72B0", "#DD4B4B"), name = "-log10(p.adjust)") +
    scale_size_continuous(range = c(3, 8), name = "Gene Count") +
    theme_bw() +
    theme(
      axis.text.x = element_text(size = 12, face = "bold"),
      axis.text.y = element_text(size = 10),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text = element_text(face = "bold", size = 12),
      legend.position = "right"
    ) +
    labs(x = NULL, y = NULL, title = "KEGG enrichment of All CD8 T cells (High vs Low)")
  
  ggsave("KEGG_All_CD8_Up_vs_Down.pdf", p_updown_kegg, width = 8, height = 7)
  
} else {
  message("All_CD8 未富集到显著 KEGG 通路。")
}


########细胞类型kegg#################
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(dplyr)
library(msigdbr) # 使用本地数据库

Idents(scobjcd8) <- "celltype"
all_markersCD8 <- FindAllMarkers(scobjcd8, logfc.threshold = 0.1, min.pct = 0.1, only.pos = TRUE)
# 1. 准备本地 KEGG 基因集
m_df <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG")
term2gene <- m_df[, c("gs_name", "entrez_gene")]


celltypes_to_plot <- c("Naive", "TEMRA_like", "Tem_1", "Trm","Tem_2")

kegg_results_list <- list()

# 3. 循环提取 Marker 并做 KEGG 富集
for (ct in celltypes_to_plot) {
  message(">>> 正在处理亚群: ", ct)
  
 
  top_markers <- all_markersCD8 %>%
    filter(cluster == ct, p_val_adj < 0.05) %>%
    arrange(desc(avg_log2FC)) %>%
    slice_head(n = 100) %>%
    pull(gene)
  
  if (length(top_markers) < 10) {
    message(ct, " 的 Marker 基因太少，跳过。")
    next
  }
  
  # 基因名转换
  entrez <- tryCatch({
    bitr(top_markers, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  }, error = function(e) return(NULL))
  
  if (is.null(entrez) || length(entrez) == 0) next
  
  # 使用本地的 enricher 函数跑 KEGG
  kegg_res <- enricher(entrez, TERM2GENE = term2gene, pvalueCutoff = 0.05, qvalueCutoff = 0.2)
  
  if (is.null(kegg_res) || nrow(as.data.frame(kegg_res)) == 0) {
    message(ct, " 未富集到显著 KEGG 通路。")
    next
  }
  
  # 提取结果并打上亚群标签
  res_df <- as.data.frame(kegg_res)
  res_df$Cluster <- ct
  kegg_results_list[[ct]] <- res_df
}



# 6. 画多亚群 KEGG 汇总气泡图
p_summary_kegg <- ggplot(plot_data, aes(x = Cluster, y = Description)) +
  geom_point(aes(size = Count, color = -log10(p.adjust))) +
  scale_color_gradientn(
    colours = c("#4C72B0", "#DD4B4B"), 
    name = "-log10(p.adjust)"
  ) +
  scale_size_continuous(
    range = c(3, 8), 
    name = "Gene Count"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 13, face = "bold", color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  ) +
  labs(
    x = "CD8 Subsets", 
    y = NULL, 
    title = "KEGG pathway enrichment of functional markers across CD8 subsets"
  )

# 7. 保存图片
ggsave("fig1_KEGG_Marker_Subsets_Summary.pdf", p_summary_kegg, width = 8, height = 7.5)
message("绘图完成！已保存为 fig1_KEGG_Marker_Subsets_Summary.pdf")



clean_kegg <- combined_kegg %>%
  filter(
    !grepl("ALZHEIMERS|PARKINSONS|HUNTINGTONS|AMYOTROPHIC", Description, ignore.case = TRUE),
    !grepl("CANCER|LEUKEMIA|CARCINOMA|MELANOMA", Description, ignore.case = TRUE),
    !grepl("GRAFT|ALLOGRAFT|DIABETES|ASTHMA|DILATED CARDIOMYOPATHY", Description, ignore.case = TRUE),
    !grepl("LEISHMANIA|ESCHERICHIA|AMOEBIASIS|MALARIA", Description, ignore.case = TRUE),
    # 【新增这两行，把它们干掉】
    !grepl("MYOCARDITIS|THYROID", Description, ignore.case = TRUE) 
  ) %>%
  mutate(
    Description = gsub("KEGG_", "", Description),
    Description = gsub("_", " ", Description)
  )
# （可选）导出数据到 Excel，方便你自己查表
library(writexl)
write_xlsx(list("Marker_KEGG" = clean_kegg), "KEGG_Marker_Subsets_Data.xlsx")




#12.导出给下游 Python 流程（pySCENIC/scFates/CellOracle） ############
cnt <- scobjcd8[["RNA"]]$counts
fwrite(data.frame(gene = rownames(cnt), as.matrix(cnt), check.names = FALSE),
       "CD8_counts.csv")

meta <- scobjcd8@meta.data
meta$barcode <- colnames(scobjcd8)
meta <- meta %>% 
  select(barcode, sample, group, celltype,
         nFeature_RNA, nCount_RNA,
         mitoRatio, RiboRatio, dbl.score)



library(Seurat)
library(data.table)

# 1. 提取表达矩阵
# pySCENIC 建议输入 raw counts
cnt <- GetAssayData(scobjcd8, assay = "RNA", layer = "counts")
# scFates / CellOracle 建议输入 log-normalized data
lognorm <- GetAssayData(scobjcd8, assay = "RNA", layer = "data")


fwrite(data.frame(gene = rownames(cnt), as.matrix(cnt), check.names = FALSE),
       "CD8_counts.csv")

fwrite(data.frame(gene = rownames(lognorm), as.matrix(lognorm), check.names = FALSE),
       "CD8_lognorm.csv")
fwrite(meta, "CD8_meta.csv")



library(dplyr)
library(stringr)
library(data.table)

# 1. 提取 UMAP 坐标
umap_coords <- Embeddings(scobjcd8, reduction = "umap")
colnames(umap_coords) <- c("UMAP_1", "UMAP_2") # 统一命名

# 2. 构建完整的 meta.data
meta <- scobjcd8@meta.data
meta$barcode <- colnames(scobjcd8)
meta$Patient <- str_remove(meta$sample, "[HL]$") # 提取病人配对信息

# 合并 UMAP
meta <- cbind(meta, umap_coords)

# 选择需要的列
meta_out <- meta %>% 
  select(barcode, sample, Patient, group, celltype,
         nFeature_RNA, nCount_RNA, mitoRatio, RiboRatio, dbl.score,
         UMAP_1, UMAP_2)

# 确保分类变量是字符型，防止 fwrite 写出乱码或数字
meta_out$celltype <- as.character(meta_out$celltype)
meta_out$group <- as.character(meta_out$group)

# 导出 CSV
fwrite(meta_out, "CD8_meta.csv")


meta <- scobjcd8@meta.data
meta$barcode <- colnames(scobjcd8)
meta$patient <- str_remove(meta$sample, "[HL]$")
meta <- meta %>% select(barcode, sample, patient, group, celltype,
                        nFeature_RNA, nCount_RNA, mitoRatio, RiboRatio, dbl.score)
fwrite(meta, "CD8_meta2.csv")




