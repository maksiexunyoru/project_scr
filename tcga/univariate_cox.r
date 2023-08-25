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

parser <- ArgumentParser(description='unvariate cox regression:https://www.omicsclass.com/article/1534')

parser$add_argument("-i", "--data", type="character",required=T,
                    help="input data  file  path[required]",
                    metavar="data")

parser$add_argument( "-t", "--time", type="character",required=T,
                     help="set suvival time column name [required]",
                     metavar="time")
parser$add_argument( "-e", "--event", type="character",required=T, 
                     help="set event  column name must 0 or 1 code format [required]",
                     metavar="event")
parser$add_argument( "-v", "--variate", type="character",nargs='+',required=T, 
                     help=" variate  for cox analysis [required]",
                     metavar="variate")
parser$add_argument( "-b", "--blocksize", type="integer",required=F, default=2,
                     help="Number of variables Parallel to test in each   [default 2]",
                     metavar="blocksize")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument("-p", "--prefix", type="character", default="cox",
                    help="out file name prefix [default cox]",
                    metavar="prefix")
# parser$add_argument( "-H", "--height", type="double", default=5,
#                      help="the height of pic   inches  [default 5]",
#                      metavar="height")
# parser$add_argument("-W", "--width", type="double", default=5,
#                     help="the width of pic   inches [default 5]",
#                     metavar="width")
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

package_list <- c("tidyverse","survival")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

package_list <- c("RegParallel")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}



# mycolorc=list(
#   brewer.pal(5, "Blues"),
#   brewer.pal(5, "BuGn"),
#   brewer.pal(5, "BuPu"),
#   brewer.pal(5, "Oranges"),
#   brewer.pal(5, "Reds"),
#   brewer.pal(5, "Greys"))
# mycolor=c(
#   brewer.pal(9, "Set1"),
#   brewer.pal(8, "Set2"),
#   brewer.pal(12, "Set3"),
#   brewer.pal(12, "Paired"),
#   brewer.pal(8, "Dark2"),
#   brewer.pal(8, "Accent"))
#-----------------------------------------------------------------
# reading data
#-----------------------------------------------------------------

coxdata<-read.table(opt$data,header=T,check.names = F,row.names=1,stringsAsFactors = T,sep="\t",comment.char = "")

Variable=opt$variate

c(opt$time,opt$event,Variable)
c(opt$time,opt$event,Variable) %in% colnames(coxdata)


coxdata=coxdata[,c(opt$time,opt$event,Variable)]
index=3
#write.table(coxdata,file = paste0(opt$outdir,"/",opt$prefix,".metadata-exp.tsv"),sep="\t",quote = F,row.names = F)

#coxdata=lung


coxdata<-na.omit(coxdata)
str(coxdata)

f=paste0("Surv(",opt$time,",",opt$event,")~ [*]")


res5 <- RegParallel(
  data = coxdata,
  formula = f,
  FUN = function(formula, data)
    coxph(formula = formula,
          data = data,
          ties = 'breslow',
          singular.ok = TRUE),
  FUNtype = 'coxph',
  variables = colnames(coxdata)[index:ncol(coxdata)],
  blocksize = opt$blocksize,
  p.adjust = "none")
res5 <- res5[!is.na(res5$P),]




res5<-as.data.frame(res5)
res5 <- res5[order(res5$P, decreasing = FALSE),]


#mycol<-c("Variable",	"Term",	"Beta",	"StandardError",	"Z",	"P",	"LRT",	"Wald",	"LogRank"	,"HR",	"HRlower",	"HRupper")
mycol<-c("Variable",	"Term",	"Beta"	,"HR",	"HRlower",	"HRupper",		"P")

res5<-res5[,mycol]
write.table(res5,file = paste0(opt$outdir,"/",opt$prefix,".all.res.tsv"),sep="\t",quote = F,row.names = F)


