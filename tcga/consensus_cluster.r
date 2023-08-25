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

parser <- ArgumentParser(description='ConsensusCluster analysis')

parser$add_argument( "-i", "--input", type="character",required=T,
		help="input the immune martix [required]",
		metavar="filepath")
parser$add_argument( "-r", "--maxK", type="integer",required=F,default=6,
                     help="set max number cluster  [default=6]",
                     metavar="maxK")
parser$add_argument( "-m", "--method", type="character",required=F, default="hc",
		help="specification of the cluster algorithm ,  'hc' hierarchical (hclust), 'pam' for paritioning around medoids, 'km' for k-means upon data matrix,  [default hc]",
		metavar="method")
parser$add_argument( "-d", "--distance", type="character",required=F, default="euclidean",
                     help="character value. 'pearson', 'spearman' , 'euclidean', 'binary', 'maximum', 'canberra', 'minkowski'  [default euclidean]",
                     metavar="distance")
parser$add_argument( "-s", "--seed", type="integer",required=F, default=2021,
		help="set random seed [default 2021]",
		metavar="seed")
parser$add_argument( "-n", "--reps", type="integer",required=F, default=1000,
    help="number of reps to perform. [default 1000]",
    metavar="reps")
parser$add_argument( "-T", "--top", type="integer",required=F, default=NULL,
                     help="select top gene to analysis [default NULL]",
                     metavar="top")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
		help="output file directory [default cwd]",
		metavar="outdir")
# parser$add_argument("-p", "--prefix", type="character", default="demo",
# 		help="out file name prefix [default demo]",
# 		metavar="prefix")
# parser$add_argument( "-H", "--height", type="double", default=12,
# 		help="the height of pic   inches  [default 12]",
# 		metavar="height")
# parser$add_argument("-W", "--width", type="double", default=12,
# 		help="the width of pic   inches [default 12]",
# 		metavar="width")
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

package_list <- c("tidyverse","reshape2","RColorBrewer","NMF")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
	if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
		install.packages(p,  warn.conflicts = FALSE)
		suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
	}
}

package_list <- c("GSVA","limma","GSEABase","cmapR","ConsensusClusterPlus")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}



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


#library(ALL)
#data(ALL)
#这是个表达 数据示例
#dataset <- exprs(ALL)
#取前五行、前五列看看长什么样子
#dataset[1:5,1:5]
#title="D:/TCGA_GEO_immu/consensus"
# results <- ConsensusClusterPlus(as.matrix(df), maxK = opt$maxK,
#                                 reps = opt$reps, pItem = 0.8,
#                                 pFeature = 0.8,
#                                 clusterAlg = opt$method,
#                                 seed=opt$seed,
#                                 distance = opt$distance,
#                                 title = opt$outdir,
#                                 plot = "png")
results <- ConsensusClusterPlus(as.matrix(df), maxK = opt$maxK,
                                reps = opt$reps, pItem = 0.8,
                                pFeature = 0.8,
                                clusterAlg = opt$method,
                                seed=opt$seed,
                                distance = opt$distance,
                                title = opt$outdir,
                                plot = "pdf")

#maxK是指输出的最大的K值，默认是从2开始；

#reps是指进行重复的次数，一般选择1000左右，这里选择了50；

#title是指生成的图片存放的路径；

#clusterAIG是指采用的聚类方法，包括的有hc，KNN，pam等，这里选择了hc；



for(i in 2:opt$maxK){
  
  #tre=results[[i]][["consensusTree"]] 
  cluster=results[[i]][["consensusClass"]]
  
  df=data.frame(barcode=names(cluster),subtype.consensus=paste0("S",cluster))
  write.table(df,file=paste0(opt$outdir,"/cluster",i,".tsv"),sep="\t",quote = F,row.names = F)
  
}


