#####WGCNA analysis#####
#####导入R包####
library(impute)
library(WGCNA)
setwd("~/Multi_Tissue_RNAseq/analysis/WGCNA/")
##导入表达量数据
TPM <- read.csv("Multi-Tissue_TPM.csv", header=TRUE,row.names = 1)
##筛选中位绝对偏差前75%的基因，至少MAD大于0.01
m.mad <- apply(TPM,1,mad)
dataExprVar <- TPM[which(m.mad > max(quantile(m.mad, probs=seq(0, 1, 0.25))[2],0.01)),]
## 转换为样品在行，基因在列的矩阵
datExpr <- as.data.frame(t(dataExprVar))
## 导入表型数据
datTraits <- read.csv("group.csv",header=TRUE)
rownames <- datTraits[,1]
datTraits <- datTraits[,-1]
datTraits <- as.data.frame(datTraits)
rownames(datTraits) <- rownames
####3.查看是否有离群样品####
sampleTree = hclust(dist(datExpr), method = "average")
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="")
#######4.确定最佳beta值####
powers = c(c(1:10), seq(from = 12, to=30, by=2)) #建立一个numeric，前面是1:10，后面是12:30，间隔为2。

#pickSoftThreshold这个函数的英文解释是Analysis of scale free topology for multiple soft thresholding powers. The aim is to help the user pick an appropriate soft-thresholding power for network construction
#其实就是选一个软阈值，用于构建拓扑结构。
sft = pickSoftThreshold(datExpr, powerVector = powers,verbose = 5)
View(sft)
# Plot the results
par(mfrow = c(1,2)) #实现一页多图，1行2列。
cex1 = 0.9 #设置图中数字字体的大小，也可以后面直接设置cex即可。
# sft$fitIndices[,1]表示powers，-sign(sft$fitIndices[,3])*sft$fitIndices[,2]虽然知道每一项是什么，但是不知道为什么这么计算。
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers, cex=cex1, col="red")
# this line corresponds to using an R^2 cut-off of h，加上cutoff的线，这里是0.9（网上的资料都是0.9，应该试试其他的参数，看看有什么不同。）
abline(h=0.90,col="red")  #得到了结果，发现能够达到0.9的最小的软阈值是3，所以后续软阈值应该就是3.

# Mean connectivity as a function of the soft-thresholding power，还有一个connectivity的结果，但是我还不太清楚正常的结果和异常的结果之间到底有什么区别，先这样吧。
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
#####5.1构建共表达矩阵####
## 有了表达矩阵和估计好的最佳beta值，就可以直接构建共表达矩阵。 
#blockwiseModules：This function performs automatic network construction and module detection on large expression datasets in a block-wise manner.
#参数networkType 有"unsigned"、"signed"等选择，"signed"与"unsigned"方法的不同会导致阈值和网络的不同，建议选择"signed"。不过即使该步与之后TOMsimilarityFromExpr()函数均选择"signed"，最终输出用于Cytoscape可视化的网络时仍显示"undirected"。
net = blockwiseModules(
  datExpr,
  power = sft$powerEstimate, #这就是刚才确定的软阈值。
  maxBlockSize = 21446, #貌似这个值不能小于你datExpr当中基因的数目。
  TOMType = "signed", minModuleSize = 500,
  reassignThreshold = 0, mergeCutHeight = 0.25,
  numericLabels = TRUE, pamRespectsDendro = FALSE,
  saveTOMs = F, #设置为T时会自动保存每一个模块到工作目录，可以设置为F
  verbose = 3)
table(net$colors) 
net$colors
#可视化module
# labels2colors：Converts a vector or array of numerical labels into a corresponding vector or array of colors corresponding to the labels. 将每个基因对应的数值转换成颜色。
mergedColors = labels2colors(net$colors)
table(mergedColors)
# plotDendroAndColors ：This function plots a hierarchical clustering dendrogram and color annotation(s) of objects in the dendrogram underneath. 就是画图。
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03, 
                    addGuide = TRUE, guideHang = 0.05)
###5.2构建共表达矩阵（逐渐构建网络 + 模块识别）####
#Step_1:Co-expression similarity and adjacency
softPower = 3
adjacency = adjacency(datExpr, power = softPower)
#Step_2:计算拓扑重叠矩阵（TOM）
TOM = TOMsimilarity(adjacency)
dissTOM = 1-TOM 
#Step_3:使用TOM(拓扑重叠矩阵)进行聚类，绘制聚类得到的树形图。
# Call the hierarchical clustering function 
geneTree = hclust(as.dist(dissTOM), method = "average")
# Plot the resulting clustering tree (dendrogram) 
sizeGrWindow(12,9)#设置图像大小
plot(geneTree, xlab="", sub="", main = "Gene clustering on TOM-based dissimilarity", labels = FALSE, hang = 0.04)
#Step_6:保存模块相关变量，用于后续的分析.需要保存的变量有①模块的特征基因②模块的数字标签③模块的颜色标签④基因的树形图。
# Rename to moduleColors 
moduleColors = mergedColors 
# Construct numerical labels corresponding to the colors
colorOrder = c("grey", standardColors(50))
moduleLabels = match(moduleColors, colorOrder)-1
MEs = mergedMEs
# Save module colors and labels for use in subsequent parts
save(MEs, moduleLabels, moduleColors, geneTree, file = "2.1WGCNA_moudle.RData")
#### 6展示模块之间的相关性####
# module eigengene, 可以绘制线图，作为每个模块的基因表达趋势的展示
MEs = net$MEs
### 不需要重新计算，改下列名字就好
### 官方教程是重新计算的，其实可以不用这么麻烦
MEs_col = MEs
library(stringr)
colnames(MEs_col) = paste0("ME", labels2colors(as.numeric(str_replace_all(colnames(MEs),"ME",""))))
MEs_col = orderMEs(MEs_col)
# 根据基因间表达量进行聚类所得到的各模块间的相关性图
# marDendro/marHeatmap 设置下、左、上、右的边距
plotEigengeneNetworks(MEs_col, "Eigengene adjacency heatmap", 
                      marDendro = c(3,3,2,4),
                      marHeatmap = c(3,4,2,2), plotDendrograms = T, 
                      xLabelsAngle = 90)
###7可视化基因网络 (TOM plot)####
# 如果采用分步计算，或设置的blocksize>=总基因数，直接load计算好的TOM结果
# 否则需要再计算一遍，比较耗费时间
# TOM = TOMsimilarityFromExpr(dataExpr, power=power, corType=corType, networkType=type)
load(net$TOMFiles[1], verbose=T)
## Loading objects:
##   TOM
TOM <- as.matrix(TOM)
dissTOM = 1-TOM
# Transform dissTOM with a power to make moderately strong 
# connections more visible in the heatmap
plotTOM = dissTOM^7
# Set diagonal to NA for a nicer plot
diag(plotTOM) = NA
# Call the plot function
# 这一部分特别耗时，行列同时做层级聚类
TOMplot(plotTOM, net$dendrograms, moduleColors, 
        main = "Network heatmap plot, all genes")
####step8 模块和形状的关联分析####
table(datTraits$datTraits) #列出形状数据中subtype的信息。
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)
design=model.matrix(~0+ datTraits$datTraits) #将subtype当中的质量性状转换成0和1的数值矩阵，有几个质量性状，就是几列的矩阵。
#myt1 <- factor(datTraits$subtype)
#myt2 <- levels(myt1)
colnames(design)=levels(factor(datTraits$datTraits))#这一步骤是将design的矩阵的列名修改为具体的质量性状。之前网上的那个版本不对，这里修改了一下就好了。
moduleColors <- labels2colors(net$colors)
# Recalculate MEs with color labels
MEs0 = moduleEigengenes(datExpr, moduleColors)$eigengenes #关于module中Eigengenes的具体含义以及算法参加以下链接（http://www.sci666.net/59227.html)。 
MEs = orderMEs(MEs0) ##不同颜色的模块的ME值矩 (样本vs模块) 。这个order完了之后可以自己View一下看看。
moduleTraitCor = cor(MEs, design , use = "p") #模块和性状关联分析。
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples) #根据基因数目，计算P值。

sizeGrWindow(10,6)
# Will display correlations and their p-values
textMatrix = paste(signif(moduleTraitCor, 2), "\n(",signif(moduleTraitPvalue, 1), ")", sep = "") #这里定义表上的数值的格式。上面是moduleTraitCor，保留小数后两位；回车之后括号里面是P值，保留小数后一位。
dim(textMatrix) = dim(moduleTraitCor) #把几行几列的信息给textMatrix。
png("Module-trait-relationships.png",width = 800,height = 1200,res = 120) #搞个画布
par(mar = c(5,8, 3, 3)) #设置一下外边距（margin size (mar)）。这四个数字的顺序为bottom, left, top, and right. 默认的参数是 c(5.1, 4.1, 4.1, 2.1)。
# Display the correlation values within a heatmap plot
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = colnames(design),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = greenWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = paste("Module-trait relationships"))
dev.off() ##或者你也可以不输出到png，直接在R里面显示然后保存，都可以。
####step9 筛选关键模块Select module####
black = "black";
# Select module probes
probes = colnames(datExpr) ## 我们例子里面的probe就是基因
black_inModule = (moduleColors==black);
black_modProbes = probes[black_inModule]; 
head(black_modProbes)
# 如果使用WGCNA包自带的热图就很丑。
which.module=c("black","blue","brown","magenta","yellow","green","greenyellow","pink","purple","tan","grey")
dat=datExpr[,moduleColors==which.module ] 
dat=t(datExpr[,moduleColors==which.module ] )
write.csv(dat,file = "greenyellow_pituitary.csv")
library(pheatmap)
pheatmap(dat ,show_colnames =F,show_rownames = F) #对那些提取出来的1000个基因所在的每一行取出，组合起来为一个新的表达矩阵
n=t(scale(t(log(dat+1)))) # 'scale'可以对log-ratio数值进行归一化
n[n>2]=2 
n[n< -2]= -2
n[1:4,1:4]
pheatmap(n,show_colnames =F,show_rownames = F)
group_list=datTraits$datTraits
ac=data.frame(g=group_list)
rownames(ac)=colnames(n) 
pheatmap(dat,  
         color = colorRampPalette(c('blue','white',"red"))(100), 
         border_color = NA,
         scale = "row",
         cluster_rows = F, 
         cluster_cols = F, 
         legend = TRUE, 
         show_rownames =F, 
         show_colnames = F,
         fontsize = 8, 
         annotation_row = combined_data,   #添加行注释信息
         annotation_col = group_list,   #添加列注释信息
         annotation_legend = TRUE,    #是否显示注释信息图例
         annotation_names_row = TRUE, #是否显示行注释的名称
         annotation_names_col = TRUE,  #是否显示列注释的名称
         annotation_colors = list(module = c(black = "black", blue = "blue", turquoise = "turquoise",yellow = "yellow")))
# 可以很清晰的看到，所有的形状相关的模块基因
# 其实未必就不是差异表达基因。
####step10:感兴趣性状的模块的具体基因分析####
# names (colors) of the modules
modNames = substring(names(MEs), 3)
geneModuleMembership = as.data.frame(cor(datExpr, MEs, use = "p"));
## 算出每个模块跟基因的皮尔森相关系数矩阵
## MEs是每个模块在每个样本里面的值
## datExpr是每个基因在每个样本的表达量
MMPvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples));
names(geneModuleMembership) = paste("MM", modNames, sep="");
names(MMPvalue) = paste("p.MM", modNames, sep="");
#再计算性状与基因的相关性矩阵

## 只有连续型性状才能只有计算
## 这里把是否属于 Luminal 表型这个变量用0,1进行数值化。
Luminal = as.data.frame(design[,4]);
names(Luminal) = "Luminal"
geneTraitSignificance = as.data.frame(cor(datExpr, Luminal, use = "p"));
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples));
names(geneTraitSignificance) = paste("GS.", names(Luminal), sep="");
names(GSPvalue) = paste("p.GS.", names(Luminal), sep="");
#最后把两个相关性矩阵联合起来,指定感兴趣模块进行分析
module = "turquoise"
column = match(module, modNames);
moduleGenes = moduleColors==module;
verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                   abs(geneTraitSignificance[moduleGenes, 1]),
                   xlab = paste("Module Membership in", module, "module"),
                   ylab = "Gene significance for Luminal",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)
#对不同阶段基因进行富集分析
library(clusterProfiler)
yellow_go <- enricher(gene =rownames(dat_yellow),
                      TERM2GENE=term2gene,
                      TERM2NAME=term2name,
                      pAdjustMethod = "BH",
                      #pvalueCutoff  = 0.05)
                      pvalueCutoff  = 0.99) 
dotplot(yellow_go,showCategory=10)