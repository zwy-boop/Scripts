#1.降维聚类###############
scobjcd8Hpatient<-subset(scobjcd8Hpatient,idents = c(0,1,2,3,4))
ElbowPlot(scobjcd8Hpatient,ndims = 50)
ggsave("ElbowPlot.pdf",width = 14,height = 12,dpi = 300)
#降维聚类流程
# 近邻图，基于 patient 校正后的 harmony
scobjcd8Hpatient <- FindNeighbors(scobjcd8Hpatient, reduction = "harmony_patient", dims = 1:20)

# 多分辨率聚类
scobjcd8Hpatient <- FindClusters(scobjcd8Hpatient, resolution = seq(0.1, 1, 0.1))

# 多分辨率 UMAP 预览
DimPlot(scobjcd8Hpatient, reduction = "umap_harmony_patient",
        group.by = paste0("RNA_snn_res.", seq(0.2, 1, 0.1)),
        ncol = 3, label = TRUE) & NoLegend()
ggsave("MUMAP_harmony_patient.pdf", width = 12, height = 10, dpi = 300)

clustree(scobjcd8Hpatient)
ggsave("clustree_harmony_patient.pdf", width = 10, height = 10, dpi = 300)

# 选定分辨率
Idents(scobjcd8Hpatient) <- "RNA_snn_res.0.3"

# 聚类 UMAP
DimPlot(scobjcd8Hpatient, reduction = "umap_harmony_patient", label = TRUE, label.size = 10, pt.size = 1) +
  ggtitle("Harmony by patient")
ggsave("UMAP_harmony_patient.pdf", width = 12, height = 10, dpi = 300)

DimPlot(scobjcd8Hpatient, reduction = "umap_harmony_patient", split.by = "orig.ident")
DimPlot(scobjcd8Hpatient, reduction = "umap_harmony_patient", split.by = "FDG_group")

# 标记基因
all_markersCD8 <- FindAllMarkers(object = scobjcd8Hpatient,
                                 logfc.threshold = 0.25,
                                 min.pct = 0.1)
filter.geneCD8 <- all_markersCD8 %>% dplyr::select(gene, everything()) %>% subset(p_val < 0.05)
top10CD8 <- filter.geneCD8 %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(filter.geneCD8, "filter.geneCD8_harmony_patient.csv", row.names = TRUE)
marker <- c(
  "CCR7", "SELL", "LEF1", "TCF7", "IL7R",
  "ZNF683", "HOPX", "KLRC1", "XCL1", "CAPG", "LMNA", "PHLDA1", "SPRY1", "CD9",
  
  "FGFBP2", "CX3CR1", "FCGR3A", "LAIR2", "PRSS23",
  "GIMAP7", "KLRG1","EOMES", "SLAMF7", "CASP1", "GIMAP1", "GIMAP5", "CD27", 
  "GZMK", "CCL4L2", "CCL3", "CCL3L1", "IFNG","CRTAM", "TNFSF9"
)

DotPlot(scobjcd8Hpatient, 
        features = marker,
        dot.scale = 14,           # 稍微增大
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
# 细胞重命名

library(dplyr)

celltype_map <- c(
  "0" = "Trm",
  "1" = "Tem_1",
  "2" = "Naive",
  "3" = "TEMRA_like",
  "4" = "Tem_2"
)

scobjcd8Hpatient$celltype <- recode(
  as.character(Idents(scobjcd8Hpatient)),
  !!!celltype_map
)

# 检查
table(scobjcd8Hpatient$celltype, useNA = "ifany")

celltype_colors <- c(
  "Naive"   = "#8DD3C7",
  "TEMRA_like"   = "#F29E73",
  "Tem_1"   = "#BEBADA",
  "Tem_2"   = "#dc95b1",
  "Trm"     = "#c6d692"
)

# 细胞比例堆叠图
p1 <- scobjcd8Hpatient@meta.data %>%
  group_by(orig.ident, celltype) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(proportion = count / sum(count) * 100) %>%
  ggplot(aes(x = orig.ident, y = proportion, fill = celltype)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "Cell Type Composition by Sample",
       x = "Sample (orig.ident)", y = "Percentage of Cells (%)", fill = "Cell type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.title = element_text(size = 12),
        legend.position = "right",
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold")) +
  scale_fill_manual(values = celltype_colors)
print(p1)

# 细胞类型 UMAP
DimPlot(scobjcd8Hpatient,
        reduction = "umap_harmony_patient",
        group.by = "celltype",
        cols = celltype_colors,
        label = FALSE, repel = TRUE, split.by = "FDG_group") +
  theme_minimal() +
  ggtitle("UMAP Plot by Cell Type (Harmony by patient)")


saveRDS(scobjcd8Hpatient, file = "scobjcd8_dbl_Harmony by patient.rds")

scobjcd8Hpatient <- readRDS("D:/zwy/虚拟/scobjcd8_dbl_Harmony by patient.rds")
library(dplyr)
library(ggplot2)

count_df <- scobjcd8Hpatient@meta.data %>%
  group_by(FDG_group, celltype) %>%
  summarise(n_cell = n(), .groups = "drop") %>%
  group_by(FDG_group) %>%
  mutate(pct = n_cell / sum(n_cell) * 100) %>%
  ungroup()

# 你的亚群配色
celltype_colors <- c(
  "Naive"       = "#8DD3C7",
  "TEMRA_like"  = "#F29E73",
  "Tem_1"       = "#BEBADA",
  "Tem_2"       = "#dc95b1",
  "Trm"         = "#c6d692"
)

ggplot(count_df, aes(x = FDG_group, y = celltype)) +
  geom_point(aes(size = pct, fill = celltype),
             shape = 21, stroke = 0.7) +
  # 细胞数标签：白色
  geom_text(aes(label = n_cell), size = 3.2, color = "white") +
  scale_fill_manual(values = celltype_colors, name = "Cell subtype") +
  scale_size_continuous(name = "Percentage within group (%)", range = c(3, 14)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5)
  ) +
  labs(
    x = "FDG group",
    y = "CD8⁺ T cell subtype",
    title = "Cell abundance comparison"
  )


library(dplyr)
library(ggplot2)

count_df_sample <- scobjcd8Hpatient@meta.data %>%
  group_by(orig.ident, celltype) %>%
  summarise(n_cell = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(pct = n_cell / sum(n_cell) * 100) %>%
  ungroup()

celltype_colors <- c(
  "Naive"       = "#8DD3C7",
  "TEMRA_like"  = "#F29E73",
  "Tem_1"       = "#BEBADA",
  "Tem_2"       = "#dc95b1",
  "Trm"         = "#c6d692"
)

# 固定y轴顺序（和前面图保持一致）
count_df_sample$celltype <- factor(
  count_df_sample$celltype,
  levels = c("Naive", "TEMRA_like", "Tem_1", "Tem_2", "Trm")
)

ggplot(count_df_sample, aes(x = orig.ident, y = celltype)) +
  geom_point(aes(size = pct, fill = celltype),
             shape = 21, stroke = 0.7) +
  geom_text(aes(label = n_cell), size = 3.2, color = "white") +
  scale_fill_manual(values = celltype_colors, name = "Cell subtype") +
  scale_size_continuous(name = "Percentage within sample (%)", range = c(3, 14)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5)
  ) +
  labs(
    x = "Sample",
    y = "CD8⁺ T cell subtype",
    title = "Cell abundance per sample"
  )


#3.Milo#####################################################################################
library(miloR)
library(SingleCellExperiment)
library(edgeR)

# 确保 group 以 Low 为参照，方便后续看 High 的 logFC
scobjcd8Hpatient$group <- factor(scobjcd8Hpatient$group, levels = c("Low", "High"))

# 提取 Patient ID (19, 21, 24)
scobjcd8Hpatient$Patient <- factor(substr(scobjcd8Hpatient$sample, 1, 2))
# 检查一下是否提取正确
print(table(scobjcd8Hpatient$Patient, scobjcd8Hpatient$group))

# 转换为 SingleCellExperiment (Milo 要求的数据格式)
sce <- as.SingleCellExperiment(scobjcd8Hpatient, assay = "RNA")


# 2. 构建 Milo 对象并定义 Neighborhoods
sce_milo <- Milo(sce)

# 【重要】确认降维名称
# Seurat转SCE后，Harmony通常会变成 "HARMONY"（大写）
# 如果不确定，跑一下 reducedDims(sce_milo) 看看
reducedDims(sce_milo)
harmony_name <- "HARMONY_PATIENT" 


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
da_results <- testNhoods(
  sce_milo,
  design = ~ Patient + group,
  design.df = design_df,
  reduced.dim = harmony_name,
  fdr.weighting = "k-distance"   # 空间 FDR 校正；"none" 则关闭
)
# 把 celltype 注释上去
da_results <- annotateNhoods(sce_milo, da_results, coldata_col = "celltype")



# 画图
p_beeswarm_cell <- plotDAbeeswarm(da_results, group.by = "celltype", alpha = 0.15)
ggsave("Milo_Beeswarm_celltype.pdf", p_beeswarm_cell, width = 6, height = 4)

p_beeswarm_cell <- plotDAbeeswarm(
  da_results,
  group.by = "celltype",
  alpha = 0.2
)
p_beeswarm_cell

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
cell_prop <- scobjcd8Hpatient@meta.data %>%
  group_by(sample, Patient, group) %>%
  summarise(
    total_cells = n(),
    temra_cells = sum(celltype == "TEMRA_like"),
    proportion = temra_cells / total_cells * 100,
    .groups = "drop"
  )

# 确保 group 的因子顺序，方便画图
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
prop_tbl <- scobjcd8Hpatient@meta.data %>%
  count(patient, sample, group, celltype) %>%
  group_by(sample) %>% mutate(prop = n / sum(n)) %>% ungroup()
fwrite(prop_tbl, "07_subset_proportions_per_sample.csv")

temra_prop <- prop_tbl %>% filter(celltype == "TEMRA") %>% arrange(patient, group)
x <- temra_prop$prop[temra_prop$group == "High"]
y <- temra_prop$prop[temra_prop$group == "Low"]
print(wilcox.test(x, y, paired = TRUE))   # 配对 Wilcoxon，写入正文



###comment2-Endothelial,Erythroid,Ambient####
library(Seurat)
library(dplyr)
library(lme4)
library(lmerTest)
library(ggplot2)
library(tidyr)

# 三套基因集
markers_list <- list(
  Endothelial = c("PECAM1", "VWF", "CDH5", "CLDN5"),
  Erythroid   = c("HBA1", "HBA2", "HBB", "HBD"),
  Ambient     = c("MALAT1", "NEAT1", "RPL13", "RPL18")
)


# 先算，不立刻重命名
scobjcd8Hpatient <- AddModuleScore(
  scobjcd8Hpatient,
  features = markers_list,
  name = "ModuleScore",
  seed = 123
)

# 查看新增的列
colnames(scobjcd8Hpatient@meta.data)

scobjcd8Hpatient$Endothelial_score <- scobjcd8Hpatient$Endothelial_score
scobjcd8Hpatient$Erythroid_score   <- scobjcd8Hpatient$Erythroid_score
scobjcd8Hpatient$Ambient_score   <- scobjcd8Hpatient$Ambient_score
scobjcd8 <- AddModuleScore(
  scobjcd8,
  features = markers_list,
  name = "ModuleScore",
  seed = 123
)
colnames(scobjcd8@meta.data)
scobjcd8$Endothelial_score <- scobjcd8$Endothelial_score
scobjcd8$Erythroid_score   <- scobjcd8$Erythroid_score
scobjcd8$Ambient_score   <- scobjcd8$Ambient_score


scobjcd8Hpatient$Ambient_score <- scobjcd8Hpatient$HbRatio
scobjcd8$Ambient_score         <- scobjcd8$HbRatio

test_score_lmm <- function(seu, score_col){
  df <- seu@meta.data %>%
    select(group, Patient, all_of(score_col)) %>%
    drop_na()
  
  fit <- lmer(
    as.formula(paste0(score_col, " ~ group + (1 | Patient)")),
    data = df
  )
  return(summary(fit))
}

test_score_lmm(scobjcd8Hpatient, "Endothelial_score")
test_score_lmm(scobjcd8Hpatient, "Erythroid_score")
test_score_lmm(scobjcd8Hpatient, "Ambient_score")

test_score_lmm(scobjcd8, "Endothelial_score")
test_score_lmm(scobjcd8, "Erythroid_score")
test_score_lmm(scobjcd8, "Ambient_score")

plot_three_scores <- function(seu, title_text = ""){
  df_long <- seu@meta.data %>%
    select(group, Patient, Endothelial_score, Erythroid_score, Ambient_score) %>%
    pivot_longer(
      cols = c(Endothelial_score, Erythroid_score, Ambient_score),
      names_to = "score_type",
      values_to = "score"
    )
  
  p <- ggplot(df_long, aes(x = group, y = score, fill = group)) +
    geom_violin(alpha = 0.4, scale = "width") +
    geom_jitter(width = 0.1, size = 0.7, alpha = 0.6) +
    geom_line(aes(group = Patient), color = "grey45", alpha = 0.5) +
    facet_wrap(~score_type, scales = "free_y") +
    theme_bw() +
    labs(title = title_text, x = "FDG group", y = "Score")
  return(p)
}

p_main <- plot_three_scores(scobjcd8Hpatient, "Patient-corrected CD8")
p_sens <- plot_three_scores(scobjcd8, "Sample-corrected CD8")
p_main
p_sens


library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)

# 1. 汇总到样本水平
df_sum <- scobjcd8Hpatient@meta.data %>%
  select(Patient, group, Endothelial_score, Erythroid_score, Ambient_score) %>%
  pivot_longer(
    cols = c(Endothelial_score, Erythroid_score, Ambient_score),
    names_to = "score_type",
    values_to = "score"
  ) %>%
  group_by(Patient, group, score_type) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    sd_score   = sd(score, na.rm = TRUE),
    .groups = "drop"
  )

# 2. 气泡图 + 配对连线
ggplot(df_sum, aes(x = group, y = score_type)) +
  # 同患者连线放在底层
  geom_line(aes(group = interaction(Patient, score_type)),
            color = "grey70", alpha = 0.5) +
  # 气泡：颜色=均值，大小=标准差
  geom_point(aes(color = mean_score, size = sd_score),
             alpha = 0.7) +
  scale_size_continuous(range = c(1, 6)) +
  scale_color_viridis_c() +
  theme_bw() +
  labs(
    x = "FDG group",
    y = "Score category",
    color = "Mean score",
    size  = "SD",
    title = "Patient-corrected CD8: contamination scores"
  )


library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)

df_group_sum <- scobjcd8Hpatient@meta.data %>%
  select(group, Endothelial_score, Erythroid_score, Ambient_score) %>%
  pivot_longer(
    cols = c(Endothelial_score, Erythroid_score, Ambient_score),
    names_to = "score_type",
    values_to = "score"
  ) %>%
  group_by(group, score_type) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    sd_score   = sd(score, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(df_group_sum, aes(x = group, y = score_type)) +
  geom_point(aes(color = mean_score, size = sd_score), alpha = 0.7) +
  scale_size_continuous(range = c(2, 8)) +
  scale_color_viridis_c() +
  theme_bw() +
  labs(
    x = "FDG group",
    y = "Score category",
    color = "Mean score",
    size  = "SD",
    title = "Patient-corrected CD8"
  )
ggsave("Patient_corrected_CD8_dotplot.png", width = 6, height = 4, dpi = 300)
ggplot(df_group_sum, aes(x = group, y = score_type)) +
  geom_point(aes(color = mean_score, size = sd_score), alpha = 0.7) +
  scale_size_continuous(range = c(2, 8)) +
  scale_color_viridis_c() +
  theme_bw() +
  labs(
    x = "FDG group",
    y = "Score category",
    color = "Mean score",
    size  = "SD"
  )

ggplot(df_sum, aes(x = group, y = score_type)) +
  geom_line(aes(group = interaction(Patient, score_type)),
            color = "grey70", alpha = 0.5) +
  geom_point(aes(size = sd_score), color = "grey40", alpha = 0.7) +
  scale_size_continuous(range = c(1, 6)) +
  theme_bw() +
  labs(x = "FDG group", y = "Score category", size = "SD")


genes <- c("CD3D","CD8A","CD8B","TRAC","TRDC","TRDV2","TRDV1","NCAM1","TRAV10","SLC4A10","ZBTB16")
DotPlot(scobjcd8, features = genes, group.by = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

genes <- c("CD3D","CD8A","TRAC","TRDC","TRDV2","TRDV1","NCAM1","TRAV10","SLC4A10","ZBTB16")
p <- FeaturePlot(scobjcd8, features = genes, ncol = 5)
p

Idents(scobjcd8) <- "celltype"
de_all <- FindAllMarkers(scobjcd8, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.3)
# 全表导出
write.csv(de_all,
          file = "D:/zwy/虚拟/de_all_CD8_clusters.csv",
          row.names = FALSE)

# 提取每个 cluster top 10
top_de <- de_all %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)

genes <- c("GZMK","CXCR4","HLA-A","HLA-C","CD27","CST7","GZMA","CORO1A","LIMD2",
           "HLA-DQB1","CD69","TOX","GPR183","SLA","MAML2","CHORDC1",
           "MAN2A1","ATF7IP","ARHGEF7","LRBA")


# 只保留 Tem_1、Tem_2
sub_obj <- subset(scobjcd8, celltype %in% c("Tem_1", "Tem_2"))

DotPlot(sub_obj, features = genes, group.by = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))




library(dplyr)

# 假设 meta 包含：patient, group (High/Low), celltype, ucell_cytotoxic, ucell_terminal
# 先过滤到 TEMRA_like
temra_meta <- scobjcd8@meta.data %>%
  filter(celltype == "TEMRA_like")

# 按患者+组汇总均值、细胞数
patient_sum <- temra_meta %>%
  group_by(Patient, group) %>%
  summarise(
    n_cells = n(),
    mean_cytotoxic = mean(Cytotoxicity, na.rm = TRUE),
    mean_terminal  = mean(Terminal_Eff, na.rm = TRUE),
    .groups = "drop"
  )

# 转为宽表，一行一个患者
patient_wide <- patient_sum %>%
  tidyr::pivot_wider(
    names_from = group,
    values_from = c(n_cells, mean_cytotoxic, mean_terminal)
  )

# 只保留 High、Low 都存在的患者
complete_pairs <- patient_wide %>%
  filter(!is.na(n_cells_High) & !is.na(n_cells_Low))

# 计算差值 d_i = High − Low
complete_pairs <- complete_pairs %>%
  mutate(
    d_cytotoxic = mean_cytotoxic_High - mean_cytotoxic_Low,
    d_terminal  = mean_terminal_High - mean_terminal_Low
  )

# 如果正好 3 对齐全
if (nrow(complete_pairs) == 3) {
  d_c <- complete_pairs$d_cytotoxic
  d_t <- complete_pairs$d_terminal
  
  mean_d_c <- mean(d_c)
  sd_d_c   <- sd(d_c)
  ci_c <- mean_d_c + c(-1, 1) * 4.303 * sd_d_c / sqrt(3)
  
  mean_d_t <- mean(d_t)
  sd_d_t   <- sd(d_t)
  ci_t <- mean_d_t + c(-1, 1) * 4.303 * sd_d_t / sqrt(3)
}

qc_sum <- temra_meta %>%
  group_by(Patient, group) %>%
  summarise(
    n_cells = n(),
    med_nCount = median(nCount_RNA),
    med_nFeature = median(nFeature_RNA),
    med_mito = median(mitoRatio),
    .groups = "drop"
  )
qc_sum


# 查看配对结果
complete_pairs

# 计算均值差、CI
d_c <- complete_pairs$d_cytotoxic
d_t <- complete_pairs$d_terminal

mean_d_c <- mean(d_c)
sd_d_c   <- sd(d_c)
ci_c <- mean_d_c + c(-1, 1) * 4.303 * sd_d_c / sqrt(3)

mean_d_t <- mean(d_t)
sd_d_t   <- sd(d_t)
ci_t <- mean_d_t + c(-1, 1) * 4.303 * sd_d_t / sqrt(3)

# 汇总成一个简洁结果表
summary_table <- tibble(
  Signature = c("Cytotoxicity", "Terminal_Eff"),
  Mean_paired_diff_High_minus_Low = c(mean_d_c, mean_d_t),
  SD_diff = c(sd_d_c, sd_d_t),
  CI_lower = c(ci_c[1], ci_t[1]),
  CI_upper = c(ci_c[2], ci_t[2])
)

summary_table

# 保存
write.csv(complete_pairs, "TEMRA_like_paired_UCell_per_patient.csv", row.names = FALSE)
write.csv(summary_table, "TEMRA_like_paired_summary_CI.csv", row.names = FALSE)


library(ggplot2)
qc_long <- qc_sum %>%
  pivot_longer(cols = c(med_nCount, med_nFeature, med_mito),
               names_to = "metric", values_to = "value")

ggplot(qc_long, aes(x = group, y = value, group = Patient, color = Patient)) +
  geom_line() + geom_point(size = 2) +
  facet_wrap(~metric, scales = "free_y") +
  theme_bw()
temra_meta <- scobjcd8@meta.data %>% filter(celltype == "TEMRA_like")


library(dplyr)
library(tidyr)
library(ggplot2)

temra_meta <- scobjcd8@meta.data %>%
  filter(celltype == "TEMRA_like")

cell_qc_long <- temra_meta %>%
  dplyr::select(Patient, group, nCount_RNA, nFeature_RNA, mitoRatio) %>%
  tidyr::pivot_longer(
    cols = c(nCount_RNA, nFeature_RNA, mitoRatio),
    names_to = "metric",
    values_to = "value"
  )


# 先算中位数用于连线
median_qc <- temra_meta %>%
  group_by(Patient, group) %>%
  summarise(
    med_nCount = median(nCount_RNA, na.rm = TRUE),
    med_nFeature = median(nFeature_RNA, na.rm = TRUE),
    med_mito = median(mitoRatio, na.rm = TRUE),
    .groups = "drop"
  )


ggplot(cell_qc_long, aes(x = group, y = value, color = Patient)) +
  geom_jitter(alpha = 0.3, size = 0.8, width = 0.2) + # 所有细胞散点，浅一点
  geom_boxplot(aes(group = interaction(group, Patient)), width = 0.3, outlier.shape = NA, alpha = 0.2) +
  geom_line(data = qc_long, aes(group = Patient), linewidth = 1) +
  geom_point(data = qc_long, size = 2.5) +
  facet_wrap(~metric, scales = "free_y") +
  theme_bw() +
  labs(x = "FDG group")



plot_qc_pair <- function(meta, var, ylab){
  df_cell <- meta %>% select(Patient, group, all_of(var))
  df_med <- meta %>% group_by(Patient, group) %>% summarise(!!var := median(.data[[var]]), .groups = "drop")
  
  ggplot() +
    geom_jitter(data = df_cell, aes(x = group, y = .data[[var]], color = Patient),
                alpha = 0.25, width = 0.2) +
    geom_line(data = df_med, aes(x = group, y = .data[[var]], group = Patient, color = Patient), linewidth = 1) +
    geom_point(data = df_med, aes(x = group, y = .data[[var]], color = Patient), size = 3) +
    theme_bw() +
    labs(y = ylab, x = "FDG group")
}

p1 <- plot_qc_pair(temra_meta, "nCount_RNA", "nCount_RNA")
p2 <- plot_qc_pair(temra_meta, "nFeature_RNA", "nFeature_RNA")
p3 <- plot_qc_pair(temra_meta, "mitoRatio", "mitochondrial ratio")

library(patchwork)
p1 | p2 | p3


plot_qc_pair <- function(meta, var, ylab){
  df_cell <- meta %>%
    dplyr::select(Patient, group, all_of(var))
  
  df_med <- meta %>%
    dplyr::group_by(Patient, group) %>%
    dplyr::summarise(!!var := median(.data[[var]]), .groups = "drop")
  
  ggplot() +
    geom_jitter(
      data = df_cell,
      aes(x = group, y = .data[[var]], color = Patient),
      alpha = 0.25, width = 0.2
    ) +
    geom_line(
      data = df_med,
      aes(x = group, y = .data[[var]], group = Patient, color = Patient),
      linewidth = 1
    ) +
    geom_point(
      data = df_med,
      aes(x = group, y = .data[[var]], color = Patient),
      size = 3
    ) +
    theme_bw() +
    labs(y = ylab, x = "FDG group")
}

p1 <- plot_qc_pair(temra_meta, "nCount_RNA", "nCount_RNA")
p2 <- plot_qc_pair(temra_meta, "nFeature_RNA", "nFeature_RNA")
p3 <- plot_qc_pair(temra_meta, "mitoRatio", "Mitochondrial ratio")

library(patchwork)
p1 / p2 / p3

library(ggplot2)

temra_meta <- as.data.frame(scobjcd8@meta.data)
temra_meta <- temra_meta[temra_meta$celltype == "TEMRA_like", ]

# 按 group 求均值、标准差
sum_qc <- aggregate(
  cbind(nCount_RNA, nFeature_RNA, mitoRatio) ~ group,
  data = temra_meta,
  FUN = function(x) c(mean = mean(x), sd = sd(x))
)
# 拆成干净长表
sum_qc <- do.call(data.frame, sum_qc)
colnames(sum_qc) <- c("group", "nCount_mean", "nCount_sd",
                      "nFeature_mean", "nFeature_sd",
                      "mitoRatio_mean", "mitoRatio_sd")

# 转长格式绘图
sum_long <- data.frame(
  group = rep(sum_qc$group, 3),
  metric = rep(c("nCount_RNA", "nFeature_RNA", "mitoRatio"), each = 2),
  mean = c(sum_qc$nCount_mean, sum_qc$nFeature_mean, sum_qc$mitoRatio_mean),
  sd = c(sum_qc$nCount_sd, sum_qc$nFeature_sd, sum_qc$mitoRatio_sd)
)

ggplot(sum_long, aes(x = group, y = mean, fill = group)) +
  geom_col(width = 0.6, alpha = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                width = 0.2, linewidth = 1) +
  facet_wrap(~metric, scales = "free_y") +
  theme_bw() +
  labs(x = "FDG group", y = "Mean value")


# 提取 UMAP 坐标
umap_emb <- Embeddings(scobjcd8, "umap")
temra_cells <- rownames(scobjcd8@meta.data)[scobjcd8$celltype == "TEMRA_like"]
umap_temra <- umap_emb[temra_cells, ]

# 用 RANN 找 kNN
library(RANN)
knn_res <- nn2(umap_temra, k = 30)

# 然后循环统计每个细胞邻居里面 celltype 是 TEMRA_like 的比例
# 得到 concordance 向量，再标记 high_conf = concordance >= 0.70




library(Seurat)

# 查看对象里所有降维结果
Reductions(scobjcd8Hpatient)

# 查看元数据字段
colnames(scobjcd8@meta.data)

# 看患者和组别
table(
  scobjcd8$Patient,
  scobjcd8$group,
  useNA = "ifany"
)

# 看细胞亚群
table(
  scobjcd8$celltype,
  useNA = "ifany"
  
)


# ============================================================
# 导出 CD8 轨迹分析所需的数据
#
# 输出：
#   1. CD8_meta.csv
#   2. CD8_lognorm.csv
#   3. CD8_pca.csv
#   4. CD8_harmony_patient.csv
#   5. export_information.txt
#
# 说明：
#   PCA 与 Harmony 坐标必须来自同一套上游分析。
# ============================================================

library(Seurat)

# ------------------------------------------------------------
# 0. 参数设置
# ------------------------------------------------------------

# 你的 CD8 Seurat 对象
obj <- scobjcd8Hpatient

# 输出目录
outdir <- "D:\\zwy\\虚拟"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 请根据 Reductions(obj) 的实际结果修改
pca_reduction <- "pca"
harmony_reduction <- "harmony_patient"
umap_reduction <- "umap_harmony_patient"

# 期望的维度数
# 如果实际不足30维，后面会自动选择共同可用的维度
requested_dims <- 30


# ------------------------------------------------------------
# 1. 基础检查
# ------------------------------------------------------------

cat("对象中的降维结果：\n")
print(Reductions(obj))

required_reductions <- c(
  pca_reduction,
  harmony_reduction,
  umap_reduction
)

missing_reductions <- setdiff(
  required_reductions,
  Reductions(obj)
)

if (length(missing_reductions) > 0) {
  stop(
    "以下 reduction 不存在，请检查名称：",
    paste(missing_reductions, collapse = ", ")
  )
}

cells <- colnames(obj)

if (anyDuplicated(cells)) {
  stop("细胞 barcode 存在重复，请先检查。")
}

md <- obj@meta.data

if (!all(cells %in% rownames(md))) {
  stop("部分细胞在 metadata 中找不到。")
}

md <- md[cells, , drop = FALSE]


# ------------------------------------------------------------
# 2. 统一 metadata 字段
# ------------------------------------------------------------

# 如果没有 sample，但存在 orig.ident，则复制一列
if (!"sample" %in% colnames(md)) {
  
  if (!"orig.ident" %in% colnames(md)) {
    stop("metadata 中没有 sample，也没有 orig.ident。")
  }
  
  md$sample <- md$orig.ident
}

required_meta <- c(
  "sample",
  "Patient",
  "group",
  "celltype"
)

missing_meta <- setdiff(
  required_meta,
  colnames(md)
)

if (length(missing_meta) > 0) {
  stop(
    "metadata 缺少字段：",
    paste(missing_meta, collapse = ", ")
  )
}

# 转换为字符，避免因子水平影响导出
md$sample <- as.character(md$sample)
md$Patient <- as.character(md$Patient)
md$group <- as.character(md$group)
md$celltype <- as.character(md$celltype)

if (anyNA(md[, required_meta, drop = FALSE])) {
  stop("sample、Patient、group 或 celltype 中存在缺失值。")
}

cat("\nPatient × group 细胞数量：\n")
print(
  table(
    md$Patient,
    md$group,
    useNA = "ifany"
  )
)

cat("\nsample × group 细胞数量：\n")
print(
  table(
    md$sample,
    md$group,
    useNA = "ifany"
  )
)

cat("\ncelltype × group 细胞数量：\n")
print(
  table(
    md$celltype,
    md$group,
    useNA = "ifany"
  )
)

if (!all(c("High", "Low") %in% unique(md$group))) {
  stop(
    "group 中没有同时找到 High 和 Low。请检查组名。"
  )
}

if (!all(c("Naive", "TEMRA_like") %in% unique(md$celltype))) {
  stop(
    "celltype 中没有找到 Naive 或 TEMRA_like。请检查亚群名称。"
  )
}


# ------------------------------------------------------------
# 3. 提取 PCA、Patient Harmony 和 UMAP 坐标
# ------------------------------------------------------------

pca_all <- Embeddings(
  obj,
  reduction = pca_reduction
)

harmony_all <- Embeddings(
  obj,
  reduction = harmony_reduction
)

umap_all <- Embeddings(
  obj,
  reduction = umap_reduction
)

# 检查所有细胞是否都包含在坐标中
if (!all(cells %in% rownames(pca_all))) {
  stop("PCA 坐标缺少部分细胞。")
}

if (!all(cells %in% rownames(harmony_all))) {
  stop("Harmony 坐标缺少部分细胞。")
}

if (!all(cells %in% rownames(umap_all))) {
  stop("UMAP 坐标缺少部分细胞。")
}

# 使用两种高维坐标都具有的维度
ndim <- min(
  requested_dims,
  ncol(pca_all),
  ncol(harmony_all)
)

if (ndim < 2) {
  stop("PCA 或 Harmony 坐标少于2维。")
}

pca_mat <- pca_all[
  cells,
  seq_len(ndim),
  drop = FALSE
]

harmony_mat <- harmony_all[
  cells,
  seq_len(ndim),
  drop = FALSE
]

umap_mat <- umap_all[
  cells,
  1:2,
  drop = FALSE
]

if (
  !all(is.finite(pca_mat)) ||
  !all(is.finite(harmony_mat)) ||
  !all(is.finite(umap_mat))
) {
  stop("坐标矩阵中存在 NA、NaN 或 Inf。")
}

stopifnot(
  identical(rownames(pca_mat), cells),
  identical(rownames(harmony_mat), cells),
  identical(rownames(umap_mat), cells)
)

cat("\n使用的维度数：", ndim, "\n")
cat("PCA matrix:", dim(pca_mat), "\n")
cat("Harmony matrix:", dim(harmony_mat), "\n")


# ------------------------------------------------------------
# 4. 将 UMAP 坐标加入 metadata
# ------------------------------------------------------------

md$UMAP_1 <- umap_mat[, 1]
md$UMAP_2 <- umap_mat[, 2]

# 原 Python 脚本需要这些质量控制字段。
# 如果你使用不同字段名，请在这里手动对应。
qc_cols <- c(
  "nFeature_RNA",
  "nCount_RNA",
  "mitoRatio",
  "RiboRatio"
)

missing_qc <- setdiff(
  qc_cols,
  colnames(md)
)

if (length(missing_qc) > 0) {
  message(
    "以下 QC 列不存在，将写入 NA：",
    paste(missing_qc, collapse = ", ")
  )
  
  for (x in missing_qc) {
    md[[x]] <- NA_real_
  }
}

meta_cols <- c(
  "sample",
  "Patient",
  "group",
  "celltype",
  qc_cols,
  "UMAP_1",
  "UMAP_2"
)

meta_export <- md[, meta_cols, drop = FALSE]


# ------------------------------------------------------------
# 5. 提取 RNA log-normalized 表达矩阵
# ------------------------------------------------------------

DefaultAssay(obj) <- "RNA"

seurat_ver <- packageVersion("Seurat")
seurat_major <- as.integer(strsplit(as.character(seurat_ver), "\\.")[[1]][1])


if (seurat_major >= 5) {
  
  # 如果 RNA assay 是分开的 layers，先合并
  obj <- JoinLayers(
    obj,
    assay = "RNA"
  )
  
  expr <- LayerData(
    obj,
    assay = "RNA",
    layer = "data"
  )
  
} else {
  
  expr <- GetAssayData(
    obj,
    assay = "RNA",
    slot = "data"
  )
}

if (nrow(expr) == 0 || ncol(expr) == 0) {
  stop(
    "RNA data 层为空。请确认已经完成与原分析一致的归一化。"
  )
}

if (!all(cells %in% colnames(expr))) {
  stop("表达矩阵缺少部分 CD8 细胞。")
}

expr <- expr[, cells, drop = FALSE]

if (anyDuplicated(rownames(expr))) {
  stop("表达矩阵中存在重复基因名。")
}

stopifnot(
  identical(colnames(expr), cells),
  identical(rownames(meta_export), cells)
)


# ------------------------------------------------------------
# 6. 导出四个 CSV
# ------------------------------------------------------------

write.csv(
  meta_export,
  file = file.path(outdir, "CD8_meta.csv"),
  row.names = TRUE
)

write.csv(
  pca_mat,
  file = file.path(outdir, "CD8_pca.csv"),
  row.names = TRUE
)

write.csv(
  harmony_mat,
  file = file.path(outdir, "CD8_harmony_patient.csv"),
  row.names = TRUE
)

# 注意：as.matrix 可能占用较大内存
write.csv(
  as.matrix(expr),
  file = file.path(outdir, "CD8_lognorm.csv"),
  row.names = TRUE
)


# ------------------------------------------------------------
# 7. 保存分析记录
# ------------------------------------------------------------

info <- c(
  paste("Export time:", Sys.time()),
  paste("Cells:", length(cells)),
  paste("Genes:", nrow(expr)),
  paste("PCA reduction:", pca_reduction),
  paste("Harmony reduction:", harmony_reduction),
  paste("UMAP reduction:", umap_reduction),
  paste("Dimensions exported:", ndim),
  "",
  "请人工记录以下信息：",
  "1. Harmony 的 group.by.vars 是否确实为 Patient",
  "2. Harmony 是否在大群中运行",
  "3. PCA 是否是该 Harmony 的输入 PCA",
  "4. UMAP 使用的是哪个 reduction 和多少维",
  "",
  capture.output(sessionInfo())
)

writeLines(
  info,
  con = file.path(outdir, "export_information.txt")
)

cat("\n导出完成：", outdir, "\n")
cat("请确认 Patient Harmony 的输入变量和输入 PCA。\n")
