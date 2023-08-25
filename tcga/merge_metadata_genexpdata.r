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

parser <- ArgumentParser(description='merge metadata and   gene expression：https://www.omicsclass.com/article/1536')


parser$add_argument("-m", "--metadata", type="character",required=T,
                    help="input metadata file path with suvival time [required]",
                    metavar="metadata")
parser$add_argument( "-g", "--expset", type="character",required=T,
                     help="input gene expression set file [required]",
                     metavar="expset")

parser$add_argument( "-b", "--by", type="character",required=T,
                     help="input sample ID column name in metadata [required]",
                     metavar="by")

parser$add_argument( "--log2", action='store_true',
                     help="whether do log2 transfrom for expression data [optional, default: False]")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument("-p", "--prefix", type="character", default="cox",
                    help="out file name prefix [default cox]",
                    metavar="prefix")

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

package_list <- c("tidyverse")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}


metadata<-read.table(opt$metadata,header=T,check.names = F,stringsAsFactors = F,sep="\t",comment.char = "")
geneExpset<-read.table(opt$expset,header=T,check.names = F,row.names=1,stringsAsFactors = F,sep="\t",comment.char = "")


#合并表达数据,样本取交集

sampleID<-metadata[,opt$by]
geneExpset=geneExpset[,sampleID]


if(opt$log2){
  print("log2 transform:  ")
  geneExpset=log2(geneExpset+1)
}

#合并临床数据与表达数据

coxdata=cbind(metadata,t(geneExpset))


write.table(coxdata,file = paste0(opt$outdir,"/",opt$prefix,".tsv"),sep="\t",quote = F,row.names = F)

