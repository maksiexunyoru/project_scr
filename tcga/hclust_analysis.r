#!/usr/bin/Rscript

############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.05.23
#version 1.0
#学习R课程：
#R 语言入门与基础绘图：
# https://zzw.h5.xeknow.com/s/2G8tHr
#R 语言绘图ggplot2等等：
# https://zzw.h5.xeknow.com/s/26edpc

###############################################################################################



#设置镜像，
local({r <- getOption("repos")  
r["CRAN"] <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"   
options(repos=r)}) 



#2 安装bioconductor常用包
options(BioC_mirror="https://mirrors.tuna.tsinghua.edu.cn/bioconductor")



p="argparse"

if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
  install.packages(p,  warn.conflicts = FALSE)
  suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
}

parser <- ArgumentParser(description='Hierarchical Clustering and  plot：https://www.omicsclass.com/article/1493')

parser$add_argument( "-i", "--input", type="character",required=T,
                     help="input the dataset martix [required]",
                     metavar="filepath")

parser$add_argument("-d", "--distance", type="character",required=F,default="euclidean",
                    help="the distance measure to be used to compute the dissimilarity matrix. This must be one of: \"euclidean\", \"maximum\", \"manhattan\", \"canberra\", \"binary\", \"minkowski\" . By default, distance=\"euclidean\".",
                    metavar="distance")


parser$add_argument("-m", "--method", type="character",required=F,default="ward.D",
                    help="the cluster analysis method to be used. This should be one of: \"ward.D\", \"ward.D2\", \"single\", \"complete\", \"average\", \"mcquitty\", \"median\", \"centroid\". by default method=ward.D",
                    metavar="method")


parser$add_argument( "-T", "--top", type="integer",required=F, default=NULL,
                     help="select top gene to analysis [default NULL]",
                     metavar="top")
parser$add_argument( "-S", "--scale", action='store_true',
                     help="scale data sd=1 mean=0 [default FALSE]")
parser$add_argument( "-M", "--max.nc", type="integer",required=F,default=15,
                     help="maximal number of clusters for nbclust, between 2 and (number of objects - 1), greater or equal to min.nc. By default [optional, default: 15]",
                     metavar="max.nc")
parser$add_argument( "-k", "--bestk", type="integer",required=F,default=NULL,
                     help="set bestk  or nbclust choose bestk [optional, default: NULL]",
                     metavar="bestk")

parser$add_argument("-X", "--x.lab", type="character", default="sample",
                    help="the label for x axis [optional, default: sample ]",
                    metavar="x.lab")
parser$add_argument("-Y", "--y.lab", type="character", default="Distance",
                    help="the label for y axis [optional, default: Distance ]",
                    metavar="y.lab")
parser$add_argument("-t", "--title", type="character", default="Cluster Dendrogram",
                    help="the label for main title [optional, default: Cluster Dendrogram]",
                    metavar="title")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="path")
# parser$add_argument("-n", "--name", type="character", default="demo",
#                     help="out file name prefix [default demo]",
#                     metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default 5]",
                     metavar="number")
parser$add_argument("-W", "--width", type="double", default=10,
                    help="the width of pic   inches [default 10]",
                    metavar="number")
opt <- parser$parse_args()

#parser$print_help()
#set some reasonable defaults for the options that are needed,
#but were not specified.
if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}



#包的加载

package_list <- c("tidyverse","RColorBrewer","NbClust","factoextra","dendextend")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

# package_list <- c("GSVA","limma","GSEABase","cmapR","ConsensusClusterPlus")
# 
# for(p in package_list){
#   if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install(p)
#     suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
#   }
# }



mycolorc=list(
  brewer.pal(5, "Blues"),
  brewer.pal(5, "BuGn"),
  brewer.pal(5, "BuPu"),
  brewer.pal(5, "Oranges"),
  brewer.pal(5, "Reds"),
  brewer.pal(5, "Greys"))
mycolor=c(
  brewer.pal(9, "Set1"),
  brewer.pal(8, "Set2"),
  brewer.pal(12, "Set3"),
  brewer.pal(12, "Paired"),
  brewer.pal(8, "Dark2"),
  brewer.pal(8, "Accent"))
#-----------------------------------------------------------------
# reading data
#-----------------------------------------------------------------
# reading data
#注意跳过第一行：skip=1
df<-read.table(opt$input,header=T,row.names=1,check.names = F,stringsAsFactors = F,sep="\t")

df=df[!rownames(df)%in%c("P-value",	"Correlation",	"RMSE"),]


df <- df[rowSums(df)>0,]

if(!is.null(opt$top)){
  probesetvar <- apply(df, 1, var) #表达变化大的基因
  df <- df[order(probesetvar, decreasing=TRUE)[1:opt$top],]
}


#metadata<-read.table(opt$metadata,header=T,check.names = F,row.names=1,stringsAsFactors = F,sep="\t",comment.char = "")


#(nrow(data)-1)/3  perplexity

df=t(df)


if(opt$scale){
  
  df<-scale(df,center = T)
  
}

#"euclidean", "maximum", "manhattan", "canberra", "c" or "minkowski"。

# euclidean 欧几里德距离，就是平方再开方
# maximum 切比雪夫距离
# manhattan 绝对值距离
# canberra Lance 距离
# minkowski 明科夫斯基距离，使用时要指定p值
# binary 定性变量距离.

d<-dist(df,method = opt$distance)

#"ward.D", "ward.D2", "single", "complete", "average" (= UPGMA), "mcquitty" (= WPGMA), "median" (= WPGMC) or "centroid" (= UPGMC).
#层次聚类法。先计算样本之间的距离。每次将距离最近的点合并到同一个类。然后，再计算类与类之间的距离，将距离最近的类合并为一个大类。不停的合并，直到合成了一个类。其中类与类的距离的计算方法有：最短距离法，最长距离法，中间距离法，类平均法等。比如最短距离法，将类与类的距离定义为类与类之间样本的最段距离。
# single 最短距离法
# complete 最长距离法
# median 中间距离法
# mcquitty 相似法
# average 类平均法
# centroid 重心法
# ward 离差平方和法

hc<-hclust(d,method =  opt$method)

bestk=NA


# 容易报错
# if(is.null(opt$bestk)){
#   pdf(file=paste(opt$outdir,"/","NbClust.pdf",sep=""), height=5, width=5)
#   #cat(opt$max.nc)
#   nc<-NbClust(df,distance = opt$distance,min.nc = 2,max.nc = opt$max.nc,method = opt$method,index="all")
#   
#   dev.off()
#   
#   best=table(nc$Best.nc[1,])
#   bestk=as.integer(names(best[which(best==max(best),arr.ind=T)]))
#   
#   
# }else{
#   bestk=opt$bestk
# }


if(is.null(opt$bestk)){
  pdf(file=paste(opt$outdir,"/","NbClust.pdf",sep=""), height=5, width=5)
  
  p=fviz_nbclust(df, hcut, method = "wss",diss=dist(df, method = opt$distance))
  print(p)
  p=fviz_nbclust(df, hcut, method = "silhouette",diss=dist(df, method = opt$distance))
  print(p)
  p=fviz_nbclust(df, hcut, method = "gap_stat",diss=dist(df, method = opt$distance))
  print(p)
  
  dev.off()
  
  print("check NbClust.pdf and choose bestk, then rerun this script with set -k  ")
  q(status = 0)
  
}else{
  bestk=opt$bestk
}


clusters<-cutree(hc,k=bestk)

cl<-data.frame(barcode=names(clusters),subtype.hclust=paste0("S",clusters),check.names = F)

write.table(cl,file = paste(opt$outdir,"/","hclusters.tsv",sep="") ,quote = F,sep="\t",row.names = F)

mycol=c(brewer.pal(9,"Set1"),brewer.pal(7,"Set2"),brewer.pal(12,"Set3"),brewer.pal(12,"Paired"),brewer.pal(8,"Dark2"),brewer.pal(7,"Accent"))
shape.value <- c(15:20,1:14,21:25)




p=fviz_dend(hc, k = bestk,                 # Cut   groups
          cex = 0.5,                 # label size
          k_colors = mycol,
          color_labels_by_k = TRUE,  # color labels by groups
          ggtheme = theme_gray()     # Change theme
)+  xlab(opt$x.lab) + ylab(opt$y.lab)+
  labs(title=opt$title)+ theme(  
    panel.background=element_blank(),
    panel.border=element_blank(),
    panel.grid.major=element_blank(),
    panel.grid.minor=element_blank()
    )



pdf(file=paste(opt$outdir,"/","tree.pdf",sep=""), height=opt$height, width=opt$width)
print(p)
png(filename=paste(opt$outdir,"/","tree.png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(p)
dev.off()




#kmeans











