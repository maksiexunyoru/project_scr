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
parser <- ArgumentParser(description='get data matrix from gct file')

parser$add_argument( "-i", "--input", type="character",required=T,
                     help="input gct format file [required]",
                     metavar="input")
parser$add_argument( "-p", "--prefix", type="character", default="demo",
                     help="output file name prefix [default demo]",
                     metavar="prefix")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")

opt <- parser$parse_args()

if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}





package_list <- c("cmapR")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}



ds=parse_gctx(opt$input)


rdesc <- meta(ds, dimension = "row")
cdesc <- meta(ds, dimension = "column")

rid <- ids(ds, dimension = "row")
cid <- ids(ds, dimension = "column")

rownames(rdesc)<-rid
rownames(cdesc)<-cid


m <- mat(ds)


write.table(m,file = paste0(opt$outdir,"/",opt$prefix,".tsv"),sep="\t",quote = F,row.names = T)
write.table(rdesc,file = paste0(opt$outdir,"/",opt$prefix,".row.info.tsv"),sep="\t",quote = F,row.names = T)
write.table(cdesc,file = paste0(opt$outdir,"/",opt$prefix,".column.info.tsv"),sep="\t",quote = F,row.names = T)







