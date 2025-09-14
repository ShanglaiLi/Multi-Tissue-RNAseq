#####fig2#####
setwd("/Users/shanglaili/Desktop/Mac/lishanglai/Project/Multi-Tissue RNAseq/analysis/R_data/fig2")
#fig2A
tissue <- c("hypothalamic","pituitary","pineal","muscle","liver","oviduct","testis","ovary","placenta","uters")
count <- c(352,208,729,318,581,957,1791,474,685,490)
data <- data.frame(Tissue = tissue, Count = count)
desired_order <- c("oviduct","uters","ovary","muscle","placenta","pineal","hypothalamic","testis","pituitary","liver")
data$tissue <- factor(data$Tissue, levels = desired_order)
library(ggplot2)
p1 <- ggplot(data, aes(x = count)) +
  geom_bar(aes(y = tissue), stat = "identity", fill = c("#55B7E6","#193E8F","#E53528","#F09739","#FFC107","#28A745","#2A5522","#17A2B8","#6F42C1","#FF5733"), alpha = 0.7) +
  #geom_text(aes(y = count, label = count), vjust = 0.5, color = "black") +  # 在点上方添加文本标签
  scale_x_continuous(name = "No.of tissue specific genes", sec.axis = sec_axis(~., name = "")) 
p1+theme_classic()
#fig2B
average_gene <- read.csv("Multi-Tissue_avereps_expression.csv",header = T,row.names = 1)
mat <- as.matrix(average_gene)
gene <- read.csv("tissue-specific genes/gene.csv")
gene <- gene[!duplicated(gene[, 1]), ]
mat1 = mat[rownames(mat) %in% unique(gene$gene),]
for (i in 1:nrow(mat1)) mat1[i, ] <- scale(log(unlist(mat1[i, ] + 1), 2))
mat2 <- t(mat1)
#mat1 <- log2(mat1+1)
library("pheatmap")
desired_order <- c("liver","pituitary","testis","hypothalamic","pineal","placenta","muscle","ovary","uters","oviduct")
group1 <- c("hypothalamic","pituitary","pineal","muscle","liver","oviduct","testis","ovary","placenta","uters")
group2 <- c("hypothalamic","pituitary","pineal","muscle","liver","oviduct","testis","ovary","placenta","uters")
group <-  data.frame(group1 = group1, group2 = group2)
rownames(group) <- group1
group <- as.data.frame(group)
group <- group[,-1]
data <- data.frame(Tissue = tissue, Count = count)
pheatmap(mat2[desired_order,],
         #cellheight=1,
         cluster_cols=T,
         cluster_rows=F,
         show_colnames=F,
         legend = TRUE, 
         color = colorRampPalette(colors = c("#FFFFFF","#F6EEEE", "#C48C8C", "#8B1A1A"))(5),
         show_rownames = F,
         annotation_row = group,   #添加列注释信息
         annotation_legend = F,    #是否显示注释信息图例
         annotation_names_row = TRUE, #是否显示行注释的名称
         annotation_names_col = TRUE,  #是否显示列注释的名称
         annotation_colors = list(group = c("hypothalamic"="#55B7E6","pituitary"="#193E8F","pineal"="#E53528","muscle"="#F09739","liver"="#FFC107",
                                            "oviduct"="#28A745","testis"="#2A5522","ovary"="#17A2B8","placenta"="#6F42C1","uters"="#FF5733")))
dev.off()

#基因占比图绘制
# Data setup
categories <- c("protein-coding", "lncRNA", "other")
genome_counts <- c(21257, 4442, 5718)
pituitary_counts <- c(170, 30, 8)
# Calculate proportions
genome_total <- sum(genome_counts)
pituitary_total <- sum(pituitary_counts)
genome_props <- genome_counts / genome_total * 100
pituitary_props <- pituitary_counts / pituitary_total * 100
# Plotting
library(ggplot2)
library(tidyr)
# Prepare data for ggplot
data <- data.frame(
  category = rep(categories, 2),
  proportion = c(genome_props, pituitary_props),
  type = rep(c("genome", "pituitary"), each = length(categories))
)
# Plot
ggplot(data, aes(x = type, y = proportion, fill = category)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = c("#D87659","#E9C46A","#299D8F" )) +
  labs(y = "Proportions", fill = "Type") +
  theme_minimal() +
  theme(axis.title.x = element_blank())

ggplot(data, aes(x = type, y = proportion, fill = category)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = c("#D87659","#E9C46A","#299D8F" )) +
  labs(y = "Proportions", x = "Type", fill = "Category") +
  theme_minimal() +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10,angle = 45,colour = "black"),
        axis.text.y = element_text(size = 10,colour = "black"),
        axis.line = element_line(colour = "black"))+ # 设置坐标轴线) 
  geom_text(aes(label = paste0(round(proportion, 1), "%")),
            position = position_stack(vjust = 0.5), color = "black", size = 3) 

