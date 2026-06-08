#library(pheatmap)
#library(ggplot2)
#library(psych)
library(Hmisc)
library(dplyr)#加载包

library(argparser, quietly=TRUE)#参数解析器包

p <- arg_parser("run PCA")
# Add command line arguments#创建命令行参数
p <- add_argument(p, "--meta", help="差异代谢物富集分析结果",type="character")#样本中代谢物峰面积数值
p <- add_argument(p, "--gene", help="差异基因富集分析结果",type="character")#样本分组信息
p <- add_argument(p,"--output",help = "output file name",type = "character")#输出文件
p <- add_argument(p, "--dirout", help="输出文件夹 ", type="character")#分组信息所选列
p <- add_argument(p, "--reverse", help="Whether the order is reversed ", type="logical", default=FALSE) #是否颠倒顺序

# Parse the command line arguments#分析命令行参数
argv <- parse_args(p)
meta1 <- argv$meta
gene1 <-argv$gene
output <- argv$output
dirout <- argv$dirout
reverse <- argv$reverse
# reverse = TRUE
if (!dir.exists(dirout)) {
  dir.create(dirout, recursive = TRUE)  # recursive = TRUE 可创建多层文件夹
}
# setwd("/share/nas1/wanghj/project/zx-20241126-895_ref_30buckwheat/plant/join_analysis/res/03.差异相关性分析/03.1.九象限图")
# meta1 = "TEG-A24_vs_CK-B24.all.xls"
# gene1 = "gene.CK-B24_vs_TEG-A24.xlsx"

# 代谢组与转录组的关联分析---------------------------------------------------------

# 读取转录组表格
rnaseq<-read.csv(gene1,row.names = 1)
# 读取代谢组表格
metabolic<-read.csv(meta1,row.names = 1)
print(1)
# 转置
gene <- as.data.frame(t(rnaseq[,1:6]))
# 转置
meta <- as.data.frame(t(metabolic[,1:6]))

# #计算相关性
cor.result<-Hmisc::rcorr(as.matrix(gene),as.matrix(meta))
#cor.result.r<-cor.result$r
#cor.result.p<-cor.result$P

#自定义函数将这个结果转换成一个四列的数据框格式
flattenCorrMatrix <- function(cormat, pmat) {
  ut <- upper.tri(cormat)
  data.frame(
    row = rownames(cormat)[row(cormat)[ut]],
    column = rownames(cormat)[col(cormat)[ut]],
    cor  =(cormat)[ut],
    p = pmat[ut]
  )
}
#source("flattenCorrMatrix.R")
res1 <- flattenCorrMatrix(cor.result$r,cor.result$P)

geneid<-data.frame(gene_id=colnames(gene))
metaid<-data.frame(gene_id=colnames(meta))

#填充成两组之间的比对
res.final<- res1 %>% 
  merge(geneid,by.x="row",by.y = "gene_id") %>% 
  merge(metaid,by.x = "column",by.y = "gene_id")

colnames(res.final) <- c("meta","gene","cor","cor.pvalue")

#write.csv(res.final,"correlation and pvalue.csv")

#导入基因与代谢物的差异倍数数据#
#metafc <- read.csv("meta_log2fc.csv",header = T)
#colnames(metafc) <- c("meta","m.Log2FC")  
#metafc <- as.matrix(metafc)
#genefc <- read.csv("gene_log2fc.csv",header = T)  
#colnames(genefc) <- c("gene","g.Log2FC")
#genefc <- as.matrix(genefc)
print(4)
#metafc <- read.csv(meta,header = T) 
#file.exists(meta)
metafc <- read.csv(meta1,header = T) 
metafc<- as.data.frame(metafc[,c(1,8)])
colnames(metafc) <- c("meta","m.Log2FC")  
print(6)
genefc <- read.csv(gene1,header = T)  
genefc<-as.data.frame(genefc[,c(1,8)])
colnames(genefc) <- c("gene","g.Log2FC")
print(5)
if (reverse){
  metafc$m.Log2FC <- -metafc$m.Log2FC
}
  
#将差异倍数数据与相关性数据res.final合并成一个数据#
jiuxiangxian <- merge(res.final,genefc,by="gene")
jiuxiangxian <- merge(jiuxiangxian,metafc,by="meta")


#筛选相关性绝对值大于0.8，p值小于0.05#
jiuxiangxian[,3] <- as.numeric(jiuxiangxian[,3])
jiuxiangxian[,4] <- as.numeric(jiuxiangxian[,4])
jiuxiangxian[,5] <- as.numeric(jiuxiangxian[,5])
jiuxiangxian[,6] <- as.numeric(jiuxiangxian[,6])
#jxx <- jiuxiangxian[which(abs(jiuxiangxian$cor)>0.8),]
jxx <- jiuxiangxian[which(abs(jiuxiangxian$cor)>0.9),]
#jxx <- jxx[which(jxx$cor.pvalue<0.05),]
jxx <- jxx[which(jxx$cor.pvalue<0.01),]

library(reshape2) 
data1<- jiuxiangxian[,1:3]
wide.cor <- dcast(data1,gene~meta)
data2<- jiuxiangxian[,c("meta","gene","cor.pvalue")]
wide.p <- dcast(data2,gene~meta)

print(2)
write.csv(wide.cor,file=paste(dirout,"/",output,".corr.csv",sep=""),row.names = F)
write.csv(wide.p,file=paste(dirout,"/",output,".pvalue.csv",sep=""),row.names = F)
print(3)


#输出相关系数correlation及pvalue，其中，corr>0.8，p<0.05
#write.csv(jxx[,1:4],file=paste(dirout,"/",output,".corr_filtered0.8.csv",sep=""),row.names = F)
write.csv(jxx[,1:4],file=paste(dirout,"/",output,".corr_filtered0.9.csv",sep=""),row.names = F)
#按九象限对数据分类#
#jxx增加一列#
ninequadrants <- NA
jxx <- cbind(jxx[,1:6],ninequadrants)

#去除LogFC值为NA的行，即第5、6列为NA的行#
jxx <- jxx[complete.cases(jxx[,5:6]),]


#九象限位置填充#
for(i in 1:dim(jxx)[1]){
  if((jxx[i,5]<=-1)&&(jxx[i,6]>=1))
  {jxx[i,7] <- 1}
  else if(((jxx[i,5]<1)&&(-1<jxx[i,5]))&&(jxx[i,6]>=1))
  {jxx[i,7] <- 2}
  else if((jxx[i,5]>=1)&&(jxx[i,6]>=1))
  {jxx[i,7] <- 3}
  else if((jxx[i,5]<=-1)&&((jxx[i,6]<1)&&(-1<jxx[i,6])))
  {jxx[i,7] <- 4}
  else if(((jxx[i,5]<1)&&(-1<jxx[i,5]))&&((jxx[i,6]<1)&&(-1<jxx[i,6])))
  {jxx[i,7] <- 5}
  else if((jxx[i,5]>=1)&&((jxx[i,6]<1)&&(-1<jxx[i,6])))
  {jxx[i,7] <- 6}
  else if((jxx[i,5]<=-1)&&(jxx[i,6]<=-1))
  {jxx[i,7] <- 7}
  else if(((jxx[i,5]<1)&&(-1<jxx[i,5]))&&(jxx[i,6]<=-1))
  {jxx[i,7] <- 8}
  else if((jxx[i,5]>=1)&&(jxx[i,6]<=-1))
  {jxx[i,7] <- 9}
}



data_1 <- jxx[jxx$ninequadrants==1,]
data_2 <- jxx[jxx$ninequadrants==2,]
data_4 <- jxx[jxx$ninequadrants==4,]
data_3 <- jxx[jxx$ninequadrants==3,]
data_7 <- jxx[jxx$ninequadrants==7,]
data_6 <- jxx[jxx$ninequadrants==6,]
data_8 <- jxx[jxx$ninequadrants==8,]
data_9 <- jxx[jxx$ninequadrants==9,]
data_5 <- read.csv("/share/work/wanghj/project_scr/trans_metabolism/data_5.csv",header = T)

#绘制
pdf(paste(dirout,"/",output,".9quadrant.pdf",sep=""),width = 8,height = 6)
plot(data_5$logFC1,data_5$logFC2,xlim = c(-4,4),ylim = c(-3,4),
     col = "black",pch=16,cex=1.5,
     xlab = "log2FC ratio of gene",ylab = "log2FC ratio of metabolin")
points(data_1$g.Log2FC,data_1$m.Log2FC,col="blue",pch=16,cex=0.8)
points(data_2$g.Log2FC,data_2$m.Log2FC,col="green",pch=16,cex=0.8)
points(data_3$g.Log2FC,data_3$m.Log2FC,col="blue",pch=16,cex=0.8)
points(data_4$g.Log2FC,data_4$m.Log2FC,col="red",pch=16,cex=0.8)
points(data_6$g.Log2FC,data_6$m.Log2FC,col="red",pch=16,cex=0.8)
points(data_7$g.Log2FC,data_7$m.Log2FC,col="blue",pch=16,cex=0.8)
points(data_8$g.Log2FC,data_8$m.Log2FC,col="green",pch=16,cex=0.8)
points(data_9$g.Log2FC,data_9$lm.Log2FC,col="blue",pch=16,cex=0.8)
abline(v=c(-1,1),h=c(-1,1),lty=6)
title(main=output)

 dev.off()

 png(paste(dirout,"/",output,".9quadrant.png",sep=""),width = 480,height = 360)
plot(data_5$logFC1,data_5$logFC2,xlim = c(-4,4),ylim = c(-3,4),
     col = "black",pch=16,cex=1.5,
     xlab = "log2FC ratio of gene",ylab = "log2FC ratio of metabolin")
points(data_1$g.Log2FC,data_1$m.Log2FC,col="blue",pch=16,cex=0.8)
points(data_2$g.Log2FC,data_2$m.Log2FC,col="green",pch=16,cex=0.8)
points(data_3$g.Log2FC,data_3$m.Log2FC,col="blue",pch=16,cex=0.8)
points(data_4$g.Log2FC,data_4$m.Log2FC,col="red",pch=16,cex=0.8)
points(data_6$g.Log2FC,data_6$m.Log2FC,col="red",pch=16,cex=0.8)
points(data_7$g.Log2FC,data_7$m.Log2FC,col="blue",pch=16,cex=0.8)
points(data_8$g.Log2FC,data_8$m.Log2FC,col="green",pch=16,cex=0.8)
points(data_9$g.Log2FC,data_9$lm.Log2FC,col="blue",pch=16,cex=0.8)
abline(v=c(-1,1),h=c(-1,1),lty=6)
title(main=output)

 dev.off()
