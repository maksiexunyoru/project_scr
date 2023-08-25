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

parser <- ArgumentParser(description='Partitioning Around Medoids (PAM) clustering approach and  plot ')

parser$add_argument( "-i", "--input", type="character",required=T,
                     help="input the dataset martix [required]",
                     metavar="filepath")

 parser$add_argument("-d", "--distance", type="character",required=F,default="euclidean",
                     help="the distance measure to be used to compute the dissimilarity matrix. This must be one of: \"euclidean\", \"manhattan\", default distance=\"euclidean\".",
                     metavar="distance")


#parser$add_argument("-m", "--method", type="character",required=F,default="average",
#                    help="the cluster analysis method to be used. This should be one of: \"ward.D\", \"ward.D2\", \"single\", \"complete\", \"average\", \"mcquitty\", \"median\", \"centroid\". by default method=average",
#                    metavar="method")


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
parser$add_argument( "-E", "--seed", type="integer",required=F, default=2021,
                     help="set random seed [default 2021]",
                     metavar="seed")
parser$add_argument( "-s", "--pointsize", type="integer",required=F,default=1.5,
                     help="point size [optional, default: 1.5]",
                     metavar="pointsize")
# parser$add_argument("-a", "--alpha", type="double", default=1,
#                     help="point transparency [0-1] [optional, default: 1]",
#                     metavar="alpha")
parser$add_argument("-e", "--ellipse", action='store_true',
                    help="whether draw ellipse [optional, default: False]")
parser$add_argument("-L", "--label", action='store_true',
                    help="whether show pionts sample name [optional, default: False]")
parser$add_argument("-X", "--x.lab", type="character", default="sample",
                    help="the label for x axis [optional, default: sample ]",
                    metavar="x.lab")
parser$add_argument("-Y", "--y.lab", type="character", default="Distance",
                    help="the label for y axis [optional, default: Distance ]",
                    metavar="y.lab")
parser$add_argument("-t", "--title", type="character", default="pam cluster plot",
                    help="the label for main title [optional, default: pam cluster plot]",
                    metavar="title")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
# parser$add_argument("-n", "--name", type="character", default="demo",
#                     help="out file name prefix [default demo]",
#                     metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default 5]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double", default=5,
                    help="the width of pic   inches [default 5]",
                    metavar="width")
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

package_list <- c("tidyverse","RColorBrewer","NbClust","factoextra","dendextend","cluster")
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



if(is.null(opt$bestk)){
  pdf(file=paste(opt$outdir,"/","pam.NbClust.pdf",sep=""), height=5, width=5)
  
  p=fviz_nbclust(df, pam, method = "wss")
  print(p)
  p=fviz_nbclust(df, pam, method = "silhouette")
  print(p)
  p=fviz_nbclust(df, pam, method = "gap_stat")
  print(p)
  
  dev.off()
  
  print("check NbClust.pdf and choose bestk, then rerun this script with set -k  ")
  q(status = 0)
  
}else{
  bestk=opt$bestk
}

set.seed(opt$seed)


k <- pam(df, k = bestk,metric=opt$distance)

clusters<-k$cluster

cl<-data.frame(barcode=names(clusters),subtype.pam=paste0("S",clusters))

write.table(cl,file = paste(opt$outdir,"/","pamclusters.tsv",sep="") ,quote = F,sep="\t",row.names = F)



mycol=c(brewer.pal(9,"Set1"),brewer.pal(7,"Set2"),brewer.pal(12,"Set3"),brewer.pal(12,"Paired"),brewer.pal(8,"Dark2"),brewer.pal(7,"Accent"))
shape.value <- c(15:20,1:14,21:25)



p<-fviz_cluster(k, data=df,
                geom = "point",
                pointsize=opt$pointsize,
             palette =mycol,
             ellipse=opt$ellipse,
             ellipse.type ="convex",   #"t", "norm", "euclid"  
             repel =opt$label,
             #shape = shape.value,
             ggtheme =theme_bw())+
  labs(title=opt$title)+ 
  theme(panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
    axis.text.x=element_text(colour="black"),
    axis.text.y=element_text(colour="black"),
    panel.border=element_rect(colour = "black"),
    legend.key = element_blank(),plot.title = element_text(hjust = 0.5))







pdf(file=paste(opt$outdir,"/","pam_scatter",".pdf",sep=""), height=opt$height, width=opt$width)
print(p)
png(filename=paste(opt$outdir,"/","pam_scatter",".png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(p)
dev.off()




#pam https://mlforanalytics.com/2020/05/23/pam-clustering-using-r/


# 
# Distances used
# In order to create the distance matrix in PAM, we can use the following two distances:
#   
#   Euclidean distance: This distance is the root of sum-of-squares of the differences.
# Manhattan distance: This distance is the sum of absolute differences.
# When to use what distance?
#   If the data you are having contains outliers, manhattan distance is much better in that case that Euclidean distance. This is because Euclidean distance is going to amplify that distance unusually due to the squares done to obtain it. Manhattan distance uses absolute distances so this is more robust to outliers.
# If outliers are not the cause of concern, then use any of them. They will be producing the same results.
# Why PAM?
#   The method of finding mean in K-means algorithm is highly sensitive to outliers. This results in incorrect assignment of objects or observations to different clusters. The K-medoids or PAM clustering is highly robust to outliers.






