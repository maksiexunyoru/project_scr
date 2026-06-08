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
parser <- ArgumentParser(description='RNA seq 免疫侵润分析. In general values should be TPM-normalized ,not log-transformed. for more help: https://www.omicsclass.com/article/1489')

parser$add_argument( "-i", "--expset", type="character",required=T,
                     help="input gene expression set matrix from RNA-seq data tsv format [required]",
                     metavar="expset")
# parser$add_argument( "-g", "--gene.info", type="character",required=F,
#                      help="input gene info data [required]",
#                      metavar="gene.info")
parser$add_argument( "-t", "--type", type="character",required=F,
                     help="TIMER uses indication-specific reference profiles. for example: \"kich\" \"blca\" \"brca\" \"cesc\" \"gbm\"  \"hnsc\" \"kirp\" \"lgg\"  \"lihc\" \"luad\"                          \"lusc\" \"prad\" \"sarc\" \"pcpg\" \"paad\" \"tgct\" \"ucec\" \"ov\"   \"skcm\" \"dlbc\"                           \"kirc\" \"acc\"  \"meso\" \"thca\" \"uvm\"  \"ucs\"  \"thym\" \"esca\" \"stad\" \"read\"                        \"coad\" \"chol\" [optional]",
                     metavar="type")
parser$add_argument( "--tpm", action='store_true',
                     help="whether convert fpkm to tpm    [optional, default: False]")
parser$add_argument( "-l", "--log2", action="store_true",
                     help="Whether to do  log2 transformation of gene expression [default FALSE]")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")

opt <- parser$parse_args()

if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}



#######################
# TIMER 支持的癌症类型，不指定不输出TIMER结果
# "kich" "blca" "brca" "cesc" "gbm"  "hnsc" "kirp" "lgg"  "lihc" "luad"
# "lusc" "prad" "sarc" "pcpg" "paad" "tgct" "ucec" "ov"   "skcm" "dlbc"
# "kirc" "acc"  "meso" "thca" "uvm"  "ucs"  "thym" "esca" "stad" "read"
# "coad" "chol"

#包的加载

package_list <- c("tidyverse","remotes","getopt")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

package_list <- c("GSVA","limma","GSEABase","cmapR")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}



#特殊包的安装

if(!suppressWarnings(suppressMessages(require("estimate", character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
  rforge <- "https://r-forge.r-project.org"
  install.packages("estimate", repos=rforge, dependencies=TRUE)
}


if(!suppressWarnings(suppressMessages(require("immunedeconv", character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
  remotes::install_github("icbi-lab/immunedeconv")
}

###########################有用的一些功能方法##############################
countToTpm <- function(counts, effLen)
{
  rate <- log(counts) - log(effLen)
  denom <- log(sum(exp(rate)))
  exp(rate - denom + log(1e6))
}

countToFpkm <- function(counts, effLen)
{
  N <- sum(counts)
  exp( log(counts) + log(1e9) - log(effLen) - log(N) )
}

fpkmToTpm <- function(fpkm)
{
  exp(log(fpkm) - log(sum(fpkm)) + log(1e6))
}

countToEffCounts <- function(counts, len, effLen)
{
  counts * (len / effLen)
}



## 2.1 数据准备代码

#读取表达数据
geneExpSet.tpm<-read.table(opt$expset, head=T, stringsAsFactors=FALSE, sep="\t",row.names=1,check.names = F,comment.char = "")

sample.id=colnames(geneExpSet.tpm)

#是否TPM转化，如果输入的为FPKM表达

if(opt$tpm){
  geneExpSet.tpm=apply(geneExpSet.tpm,2,fpkmToTpm)
}

#是否log转化，
if(opt$log2){
  geneExpSet.tpm=log2(geneExpSet.tpm+1)
}


#my_ds <- new("GCT", mat=as.matrix(geneExpSet.tpm))

#write_gct(my_ds, paste0(opt$outdir,"/geneExpSet"))
write.table(geneExpSet.tpm,file=paste0(opt$outdir,"/geneExpSet.txt"),sep="\t",quote = F,row.names = T)



# 
# immunedeconv包免疫分析的工具：
# quantiseq
# timer
# cibersort
# cibersort_abs
# mcp_counter   经常需要下载数据容易报错
# xcell
# epic
# 官方网址：https://github.com/icbi-lab/immunedeconv

#quantiseq
#geneExpSet.tpm[1:5,1:5]
quantiseq.res = deconvolute(geneExpSet.tpm, "quantiseq")
colnames(quantiseq.res)<-c("cell_type",sample.id)
write.table(quantiseq.res,file = paste0(opt$outdir,"/quantiseq.res.tsv"),sep="\t",quote = F,row.names = F)


#cibersort
scriptdir <- get_Rscript_filename()
source(paste(dirname(scriptdir),"CIBERSORT/CIBERSORT.R" ,sep="/"))

#perm给的是置换的次数，QN如果是芯片设置为T，如果是测序就设置为F，测序数据最好是TPM :https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4739640/
cibersort.res.p <- CIBERSORT(paste0(dirname(scriptdir),"/CIBERSORT/LM22.txt" ),opt$expset ,  perm=1000, QN=FALSE)

cibersort.res.p=t(cibersort.res.p)
cibersort.res=cibersort.res.p[!rownames(cibersort.res.p)%in%c("P-value",	"Correlation",	"RMSE"),]
write.table(data.frame(cell_type=rownames(cibersort.res),cibersort.res,check.names = F),file = paste0(opt$outdir,"/cibersort.res.tsv"),sep="\t",quote = F,row.names = F)

write.table(data.frame(cell_type=rownames(cibersort.res.p),cibersort.res.p,check.names = F),file = paste0(opt$outdir,"/cibersort.res.pvalue.tsv"),sep="\t",quote = F,row.names = F)

#timer
if(! is.null(opt$type)){
  immunedeconv::timer_available_cancers
  timer.res=deconvolute(geneExpSet.tpm, "timer",
                        indications=rep(opt$type,ncol(geneExpSet.tpm)))
  colnames(timer.res)<-c("cell_type",sample.id)
  write.table(timer.res,file = paste0(opt$outdir,"/timer.res.tsv"),sep="\t",quote = F,row.names = F)
  
}




#####################################################################################################
#ESTIMATE R包计算肿瘤纯度，免疫得分，基质得分等
####################################################################################################

#转换gct文件
filterCommonGenes(input.f=paste0(opt$outdir,"/geneExpSet.txt"),
                  output.f=paste0(opt$outdir,"/geneExpSetCommonGenes.gct"),
                  id="GeneSymbol")

#完成数据格式转换后，使用estimateScore对gct格式的input表达矩阵进行计算，得到基质评分、免疫评分，以及估计分数，并保存到本地文件中。支持的平台：c("affymetrix", "agilent", "illumina")
estimateScore(input.ds = paste0(opt$outdir,"/geneExpSetCommonGenes.gct"),
              output.ds=paste0(opt$outdir,"/estimate_score.gct"),
              platform="illumina")

#plotPurity函数，即Plot tumor purity，用于绘制肿瘤纯度。该函数需要estimateScore方法输出的包含每个样品的基质，免疫，估计值和肿瘤纯度GCT文件。这一步可以将每个样本生成散点图，绘制肿瘤纯度与ESTIMATE得分的相关性图，并导出PNG文件。然而目前这个函数仅支持Affymetrix平台。

#if( !file.exists("estimated_purity_plots") ){
#  dir.create("estimated_purity_plots", showWarnings = FALSE, recursive = TRUE)
#}
#plotPurity(scores="estimate_score.gct", samples="all_samples",
# platform="illumina",output.dir="estimated_purity_plots")

#整理数据准备输出
scores=read.table(paste0(opt$outdir,"/estimate_score.gct"),skip = 2,header = T)

rownames(scores)=scores[,1]

scores=as.data.frame(t(scores[,3:ncol(scores)]))

#cos (0.6049872018+0.0001467884 × ESTIMATE score)
TumourPurity = cos(0.6049872018 + 0.0001467884 * scores$ESTIMATEScore)
scores$TumourPurity=TumourPurity

#scores$barcode<-sample.id
write.table(data.frame(barcode=sample.id,scores,check.names = F),file=paste0(opt$outdir,"/estimate_score.tsv"),row.names = F,sep = "\t",quote = F)




#epic
epic.res=deconvolute(geneExpSet.tpm, "epic")
colnames(epic.res)<-c("cell_type",sample.id)
write.table(epic.res,file = paste0(opt$outdir,"/epic.res.tsv"),sep="\t",quote = F,row.names = F)




#xcell
xcell.res=deconvolute(geneExpSet.tpm, "xcell")
colnames(xcell.res)<-c("cell_type",sample.id)
write.table(xcell.res,file = paste0(opt$outdir,"/xcell.res.tsv"),sep="\t",quote = F,row.names = F)

#mcp_counter
mcp_counter.res=deconvolute(geneExpSet.tpm, "mcp_counter")
colnames(mcp_counter.res)<-c("cell_type",sample.id)
write.table(mcp_counter.res,file = paste0(opt$outdir,"/mcp_counter.res.tsv"),sep="\t",quote = F,row.names = F)

