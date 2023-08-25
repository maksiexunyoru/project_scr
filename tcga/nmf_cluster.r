#!/usr/bin/Rscript

############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.05.20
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

parser <- ArgumentParser(description='plot immune  bar plot')

parser$add_argument( "-i", "--input", type="character",required=T,
		help="input the immune martix [required]",
		metavar="filepath")
parser$add_argument( "-r", "--rank", type="character",required=F,default="2:10",
                     help="set rank  NMF cluster  [default=2:10]",
                     metavar="rank")
parser$add_argument( "-m", "--method", type="character",required=F, default="brunet",
		help="specification of the NMF algorithm [default brunet]",
		metavar="method")
parser$add_argument( "-s", "--seed", type="integer",required=F, default=2021,
		help="set random seed [default 2021]",
		metavar="seed")
parser$add_argument( "-n", "--nrun", type="integer",required=F, default=50,
    help="number of runs to perform. [default 50]",
    metavar="nrun")
parser$add_argument( "-T", "--top", type="integer",required=F, default=NULL,
                     help="select top gene to analysis [default NULL]",
                     metavar="top")
parser$add_argument( "--abs",action='store_true',
                     help="computes the absolute value of data [default FALSE]")


parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
		help="output file directory [default cwd]",
		metavar="outdir")
parser$add_argument("-p", "--prefix", type="character", default="demo",
		help="out file name prefix [default demo]",
		metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=12,
		help="the height of pic   inches  [default 12]",
		metavar="height")
parser$add_argument("-W", "--width", type="double", default=12,
		help="the width of pic   inches [default 12]",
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

#Hierarchical Clustering
#hclust(d, method = "complete", members = NULL)



#一致性聚类ConsensusCluster


# maxK是指输出的最大的K值，默认是从2开始；
# 
# reps是指进行重复的次数，一般选择1000左右，这里选择了50；
# 
# title是指生成的图片存放的路径；
# 
# clusterAIG是指采用的聚类方法，包括的有hc，KNN，pam等，这里选择了hc；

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

seed = opt$seed
#df[1:6,1:6]

if(opt$abs){
  df=abs(df)
}


if(grepl(":",opt$rank)){
  
  rks=eval(parse(text =opt$rank))
  cat(rks,"\n")
  
  estim.nmf <- nmf(df, 
                   rank = rks, 
                   nrun= opt$nrun,
                   seed = seed, 
                   method = opt$method)
  

  
  # x：待分解非负矩阵，数据格式可以是matrix，data.frame， ExpressionSet
  # rank：分解的基数量，对于单细胞数据，可以设置为期望的细胞类型数量或表达模式数量
  # method：因式分解的常用方法，这里介绍三种常用的,可通过nmfAlgorithm()函数查看，默认brunet。
  # 1、基于KL 散度进行度量目标函数的多重迭代梯度下降算法——brunet(默认算法)
  # 2、基于欧几里得距离度量目标函数的多重迭代梯度下降算法——lee
  # 3、交替最小二乘法(Alternating Least Squares(ALS))——snmf/r  
  # seed：因式分解的初始化种子    
  # nrun：运行次数 
  #.options:可以设置是否保留每次的运算结果：keep.all=T。例：.options=list(keep.all=TRUE);
  # [1] "brunet"    "KL"        "lee"       "Frobenius" "offset"    "nsNMF"    
  # [7] "ls-nmf"    "pe-nmf"    "siNMF"     "snmf/r"    "snmf/l"   


  #		 具体怎么选择rank，官方文档是这样建议的：
  #		 (Brunet2004) proposed to take the first value of r for which the cophenetic coefficient starts decreasing, (Hutchins2008) suggested to choose the first value where the RSS curve presents aninflection point, and (Frigyesi2008) considered the smallest value at which the decrease in the RSS is lower than the decrease of the RSS obtained from random data.
  #		 文章用了三个指标：cophenetic, dispersion 和silhouette。判断最佳rank值的准则就是，cophenetic值随K变化的最大变动的前点，上面结果中cophenetic值在rank为4-5时是第一个变化最大的拐点，所以选择最佳rank值为4。文章中也是4。

      #print("plot")
      p=plot(estim.nmf)
      png(filename=paste0(opt$outdir,"/",opt$prefix,".","ranks_",opt$method,".png"), height=opt$height*500, width=opt$width*500, res=500, units="px")
      print(p) 
      dev.off()
      #print("plot2")
      
      pdf(file=paste0(opt$outdir,"/",opt$prefix,".","ranks_",opt$method,".pdf"), height=opt$height, width=opt$width)
      print(p)   
      dev.off()
      

      #print("plot4")
#      pdf(file=paste0(opt$outdir,"/",opt$prefix,".",opt$method,"_consensus_heatmap_all_rank",".pdf"), height=opt$height, width=opt$width)
#      consensusmap(estim.nmf,     
#                   labRow = NA,
#                   labCol = NA)
#      dev.off()
#      #print("plot3")
#      png(filename=paste0(opt$outdir,"/",opt$prefix,".",opt$method,"_consensus_heatmap_all_rank",".png"), height=opt$height*500, width=opt$width*500, res=500, units="px")
#      consensusmap(estim.nmf ,   
#                   labRow = NA,
#                   labCol = NA)
#      dev.off()
      
    
  


}else{
   #NMF 聚类
  opt$rank=as.integer(opt$rank)
  estim.nmf <- nmf(df, 
                   rank = opt$rank, 
                   nrun=opt$nrun,
                   seed = seed, 
                   method = opt$method)
  

  markers=rownames(df)
  #分组中贡献最大的，重要的signature ，（gene），
  index <- extractFeatures(estim.nmf,method ="max",format="list")
  
  f<-function(i){markers[i]}
  
  sig.names=unlist(sapply(index, f))
  sig.cluster=sapply(index, length)
  sig.cluster.group=rep(1:length(index),sig.cluster)
  
  sig<-data.frame(signature.import=sig.names,sig.cluster.group=sig.cluster.group)

  write.table(sig,file=paste0(opt$outdir,"/",opt$prefix,"_signature.import.tsv"),sep="\t",quote=F,row.names=F)
  
  #分组亚型提取
  group.basis <- predict(estim.nmf,what="columns") # 提出亚型
  group.consensus <- predict(estim.nmf,what="consensus")
  #table(group)
  
  group.res=data.frame(barcode=names(group.basis),subtype.nmf.basis=paste0("S",group.basis),subtype.nmf.consensus=paste0("S",group.consensus))
  
  write.table(group.res,file=paste0(opt$outdir,"/",opt$prefix,"_cluster_group.tsv"),sep="\t",quote=F,row.names=F)
  
  
  #jco <- c("#2874C5","#EABF00","#C6524A","#868686")
  #jco=brewer.pal(3, "RdYlBu")

  pdf(file=paste0(opt$outdir,"/",opt$prefix,".","consensus_heatmap",".pdf"), height=opt$height, width=opt$width)
  consensusmap(estim.nmf,
              # hclustfun = "average",
               color = "-RdYlBu",
               labRow = NA,
               labCol = NA
               #annCol = data.frame("basis"=group.basis)
               #annColors = list(basis=mycolor)
               ) 
  dev.off()
  png(filename=paste0(opt$outdir,"/",opt$prefix,".","consensus_heatmap",".png"), height=opt$height*500, width=opt$width*500, res=500, units="px")
  
  consensusmap(estim.nmf,
               #  hclustfun = "average",
               color = "-RdYlBu",
               labRow = NA,
               labCol = NA
               #annCol = data.frame("basis"=group.basis),
               #annColors = list(basis=mycolor)
  )
  dev.off()
  
  # The coefficient matrix of the result can be plotted using the function coefmap. The default
  # behaviour for multiple NMF runs is to add two annotation tracks that show the clusters obtained
  # by the best fit and the hierarchical clustering of the consensus matrix3
  # . In the legend, these tracks
  # are named basis and consensus respectively. For single NMF run or NMF model objects, no
  # consensus data are available, and only the clusters from the fit are displayed.
  # 
  
  
  
  # opt$rank=as.integer(opt$rank)
  # estim.nmf <- nmf(df, 
  #                  rank = opt$rank, 
  #                  nrun=opt$nrun,
  #                  seed = seed, 
  #                  method =  list('lee', 'brunet', 'nsNMF'))
  # consensusmap(res_methods)
  
}
