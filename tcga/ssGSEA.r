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
parser <- ArgumentParser(description='ssGSEA免疫侵润分析，更多帮助见：https://www.omicsclass.com/article/1490')

parser$add_argument( "-i", "--expset", type="character",required=T,
                     help="input gene expression set matrix from RNA-seq data csv format [required]",
                     metavar="expset")
parser$add_argument( "-g", "--geneset", type="character",required=T,
                     help="input gene set database  [required]",
                     metavar="geneset")
parser$add_argument( "-m", "--method", type="character",required=F,default="ssgsea",
                     help="Method to employ in the estimation of gene-set enrichment scores per sample. By default this is set to gsva (Hänzelmann et al, 2013) and other options are ssgsea (Barbie et al, 2009), zscore (Lee et al, 2008) or plage (Tomfohr et al, 2005). The latter two standardize first expression profiles into z-scores over the samples and, in the case of zscore, it combines them together as their sum divided by the square-root of the size of the gene set, while in the case of plage they are used to calculate the singular value decomposition (SVD) over the genes in the gene set and use the coefficients of the first right-singular vector as pathway activity profile.  [default %(default)s]",
                     metavar="method")
parser$add_argument( "-k", "--kcdf", type="character",required=F,default="Gaussian",
                     help="Character string denoting the kernel to use during the non-parametric estimation of the cumulative distribution function of expression levels across samples when method=\"gsva\". By default, kcdf=\"Gaussian\" which is suitable when input expression values are continuous, such as microarray fluorescent units in logarithmic scale, RNA-seq log-CPMs, log-RPKMs or log-TPMs. When input expression values are integer counts, such as those derived from RNA-seq experiments, then this argument should be set to kcdf=\"Poisson\". [default %(default)s]",
                     metavar="kcdf")
parser$add_argument( "--log2", action='store_true',
                     help="whether do log2 transfrom for expression data [optional, default: False]")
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

package_list <- c("GSVA")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}
# 
# library(GSVA)
# library(tidyverse)



geneset=read.table(opt$geneset,sep="\t",header = T,check.names = F,stringsAsFactors = F)

gset.list <- split(geneset$Symbol,geneset$CellType)

expr=read.table(opt$expset,sep="\t",header = T,row.names = 1,check.names = F,stringsAsFactors = F)


expr<-as.matrix(expr)

if(opt$log2){
  expr<-log2(expr+1)
}
ssGSEA <- gsva(expr,gset.list,
	method=opt$method,         #c("gsva", "ssgsea", "zscore", "plage")
	kcdf=opt$kcdf,    #c("Gaussian", "Poisson", "none")
	ssgsea.norm=T,            ###ssgsea.norm参数用最大值与最小值间的绝对差对ssGSEA分数进行标准化
	abs.ranking=TRUE) 

write.table(data.frame(cell_type=rownames(ssGSEA),ssGSEA,check.names = F),file=paste0(opt$outdir,"/",opt$prefix,".tsv"),sep="\t",quote=F,row.names=F)



