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
}

#1.读取数据10x############################################################################

fs <- list.files("/Users/zhangwanying/Desktop/humanlung/data/")

data <- list()

for (i in 1:length(fs)){
  seurat_data <- Read10X(data.dir = paste0("/Users/zhangwanying/Desktop/humanlung/data/", fs[i]))
  seurat_obj <- CreateSeuratObject(counts = seurat_data,min.features = 300,min.cells = 3,
                                   project = fs[i])
 data[[i]] <- assign(fs[i], seurat_obj)
  remove(seurat_data)
 remove(seurat_obj)
}

scobj <- merge(x=data[[1]], y = data[-1], add.cell.ids = fs)

#2.质控#######################################################################################
scobj[["mitoRatio"]] <- PercentageFeatureSet(scobj, pattern = "^MT-")
scobj[["log10GenesPerUMI"]] <- log10(scobj$nFeature_RNA)/log10(scobj$nCount_RNA)
scobj[["HbRatio"]] <- PercentageFeatureSet(scobj, pattern = "^HB[^(p)]")
##查看相关性
# FeatureScatter(scobj,"nCount_RNA","nFeature_RNA",group.by="orig.ident")
# ggsave("xgx.pdf",width = 15,height = 7,dpi = 300)
# FeatureScatter(scobj,"nCount_RNA","mitoRatio",group.by="orig.ident")
# ggsave("xgx2.pdf",width = 15,height = 7,dpi = 300)
VlnPlot(scobj, 
        features = c("nFeature_RNA", "nCount_RNA", "mitoRatio", "HbRatio", "log10GenesPerUMI"), 
        ncol = 5, 
        pt.size = 0)   

ggsave("QC_before.png",width = 15,height = 5,dpi = 300)

table(scobj$orig.ident)
### 开始质控
scobj <- subset(scobj, subset = nFeature_RNA > 300 & nFeature_RNA < 3000 & nCount_RNA > 500 & nCount_RNA < 20000 &
                  log10GenesPerUMI > 0.80 & HbRatio < 3 & mitoRatio < 12)

VlnPlot(scobj, 
        features = c("nFeature_RNA", "nCount_RNA", "mitoRatio", "HbRatio", "log10GenesPerUMI"), 
        ncol = 5, 
        pt.size = 0)  

ggsave("QC_after.pdf",width = 15,height = 5,dpi = 300)

table(scobj$orig.ident)   
#3.分组#######################################################################################
group <- str_split(colnames(scobj@assays$RNA),"_",simplify = T)[,1]
group <- ifelse(str_detect(group,"H"),"High",ifelse(str_detect(group,"L"),"low","pow"))
table(group)

scobj$group <- group

table(scobj$group)
#合并样品counts和data
#要注意当前的layer是根据stim批次拆分开的，在进行任何的differential expression analysis之前都要先使用JoinLayers函数进行rejoin the layers
scobj[["RNA"]] <- JoinLayers(scobj[["RNA"]])

# # 保存质控后的 Seurat 对象为 .rds 文件
# saveRDS(scobj, file = "scobj_qcafterreview.rds")


#4.标准化&筛选高变基因&归一化&PCA##########################################################
scobj <- NormalizeData(scobj)  #标准化

scobj <- FindVariableFeatures(scobj, selection.method = "vst", nfeatures = 2000) #筛选高变基因
#归一化
scobj <- ScaleData(scobj, features = rownames(scobj))
#PCA
scobj <- RunPCA(scobj, features = VariableFeatures(object = scobj),reduction.name = "pca")
#保存
save(scobj,file = "scobj.Rdata")
#加载
load("scobj.Rdata")

#5.去除细胞周期###############################
scobj <- CellCycleScoring(scobj,
                          g2m.features=cc.genes.updated.2019$g2m.genes,
                          s.features = cc.genes.updated.2019$s.genes)
DimPlot(scobj,reduction = "pca",group.by = "Phase")
ggsave("细胞周期.pdf",width = 12,height = 12,dpi = 300)

#6.整合（去除批次效应）########################
#Harmony整合
scobj <- RunHarmony(scobj,reduction = "pca",group.by.vars = "orig.ident",reduction.save = "harmony")
scobj<- RunUMAP(scobj, reduction = "harmony", dims = 1:20,reduction.name = "umap")

#7.提取CD8T细胞##############################################################################################
load("/Users/zhangwanying/Desktop/humanlung/scGateModels.Rdata")

scobj <- scGate(scobj, scGateModels$human$generic$CD8T, 
               additional.signatures = list("G1S"=scGate::genes.blacklist.default$Hs$cellCycle.G1S,
                                            "G2M"=scGate::genes.blacklist.default$Hs$cellCycle.G2M))
table(scobj$is.pure,scobj$orig.ident)
scobj <- subset(scobj, subset=is.pure=="Pure")
scobjcd8 <- scobj
#标准化
scobjcd8 <- NormalizeData(scobjcd8)
scobjcd8 <- FindVariableFeatures(scobjcd8, selection.method = "vst", nfeatures = 2000)
scobjcd8 <- ScaleData(scobjcd8,features = rownames(scobjcd8))
scobjcd8 <- RunPCA(scobjcd8, features = VariableFeatures(object = scobjcd8),reduction.name = "pca")

load("scobjcd8.Rdata")
