######################figure1########################
#figure1A
rm(list = ls())
library(FactoMineR)
library(factoextra)
library(corrplot)
library(pheatmap)
library(tidyverse)
library("preprocessCore")
## 样本之间的相关性-PCA----
# 第一步，数据预处理
exprSet <- read.csv("Multi-Tissue_TPM.csv",row.names = 1)
rna_seq_data <- exprSet
# 检查每一行（基因）是否有任何值大于等于1
keep_genes <- apply(rna_seq_data,1,function(row) any(row >= 1))
filtered_genes_data <- rna_seq_data[selected_genes, ]
write.csv(filtered_genes_data,file = "filter_Multi-Tissue_TPM.csv")
dat <- log2(filtered_genes_data+1)
# 查看这些基因的表达量
dat[1:4,1:4]
dat <- na.omit(dat)#去除缺失值
dat <- as.data.frame(t(dat))
dat_pca <- PCA(dat, graph = FALSE)
group <- read.csv("group.csv", header = T)
group_list <- group[match(rownames(dat),group$sample), 2]
group_list
# geom.ind: point显示点，text显示文字
# PCA分析
pca_scores <- dat_pca$ind$coord
pca_scores <- as.data.frame(pca_scores)
pca_scores$tissue <- group_list
library(ggplot2)
#######绘图#######
ggplot(pca_scores, aes(x = Dim.1, y = Dim.2, color = tissue)) +
  geom_point() +
  labs(x = paste0("PC1 (", round(dat_pca$eig[1, 2], 2), "%)"),
       y = paste0("PC2 (", round(dat_pca$eig[2, 2], 2), "%)")) +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  theme(plot.title = element_text(hjust = 1)) +
  scale_color_manual(values =c("#55B7E6","#193E8F","#E53528","#F09739","#FFC107","#28A745","#2A5522","#17A2B8","#6F42C1","#FF5733"), name = "tissue")+
  theme(legend.title = element_text(size = 12), 
        legend.text = element_text(size = 12))
#figure1B
library(corrplot)
library(pheatmap)
library(tidyverse)
library(ComplexHeatmap)
library(ggplot2)
library(ggnewscale)
# 选择差异变化大的基因算样本相关性
express_cpm <- exprSet
exprSet <- express_cpm
exprSet = exprSet[names(sort(apply(exprSet, 1, mad),decreasing = T)[1:10000]),]
dim(exprSet)
# 计算相关性
M <- cor(exprSet,method = "spearman")
M
# 构造注释条
group <- read.csv("group_list.csv")
anno <- data.frame(group=group$group,row.names = group$sample)
# 保存结果
map <- pheatmap(M,display_numbers = F,
                annotation_col =anno ,
                fontsize = 5,cellheight = 1,
                cellwidth = 1,cluster_rows = T,
                cluster_cols = T,show_rownames=F,show_colnames=F)  # 减少颜色渐变的级数
