#!/usr/bin/Rscript
############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.05.19
#version 1.0
#学习R课程：
#R 语言入门与基础绘图：
# https://zzw.h5.xeknow.com/s/2G8tHr
#R 语言绘图ggplot2等等：
# https://zzw.h5.xeknow.com/s/26edpc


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


#######命令行参数设置################################################################################
parser <- ArgumentParser(description='get subset  by ID: more help：https://www.omicsclass.com/article/1487')

parser$add_argument( "-i", "--input", type="character",required=T,
                     help="input  data matrix  data [required]",
                     metavar="input")
parser$add_argument( "-m", "--idlist", type="character",required=T,
                     help="input idlist  [required]",
                     metavar="idlist")
parser$add_argument( "-c", "--colname", type="character",required=F,
                     help="match column name in  idlist and input",
                     metavar="colname")
parser$add_argument( "-a", "--colname_a", type="character",required=F,
                     help="match column name in input",
                     metavar="colname_a")
parser$add_argument( "-b", "--colname_b", type="character",required=F,
                     help="match column name in  idlist",
                     metavar="colname_b")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument( "-p", "--prefix", type="character", default="demo",
                     help="output file name prefix [default demo]",
                     metavar="prefix")
opt <- parser$parse_args()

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


expset<-read.table(opt$input,head=T, stringsAsFactors=FALSE, sep="\t",check.names = F,comment.char = "")
id<-read.table(opt$idlist, head=T,stringsAsFactors=FALSE, sep="\t",check.names = F,comment.char = "")
if(!is.null(opt$colname)){
  subdata<-expset[expset[,opt$colname] %in% id[,opt$colname],]
}else if(!is.null(opt$colname_a) & !is.null(opt$colname_b) & is.null(opt$colname)){
  subdata<-expset[expset[,opt$colname_a] %in% id[,opt$colname_b],]
}else{
  print("input collective column name or respective column names")
}

write.table(subdata,file=paste0(opt$outdir,"/",opt$prefix,".tsv"),row.names = F,sep="\t",quote = F)




