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

parser <- ArgumentParser(description='scattor correlateion plot: https://www.omicsclass.com/article/1488 ')


parser$add_argument( "-e", "--expset", type="character",required=T, 
                     help="set event  column name [required]",
                     metavar="expset")
parser$add_argument("-i", "--immu", type="character",required=T,
                    help="input data  file  path[required]",
                    metavar="immu")
parser$add_argument( "-m", "--method", type="character",required=F, default="pearson",
                     help="a character string indicating which correlation coefficient (or covariance) is to be computed. One of \"pearson\", \"kendall\", or \"spearman\". [default pearson]",
                     metavar="method")
parser$add_argument( "-a", "--alternative", type="character",required=F, default="two.sided",
                     help="a character string specifying the alternative hypothesis, must be one of \"two.sided\" , \"greater\" or \"less\". You can specify just the initial letter. [default two.sided]",
                     metavar="alternative")
parser$add_argument( "-n", "--ncol", type="integer",required=F, default=4,
                     help="column num [default  [default %(default)s]",
                     metavar="ncol")
parser$add_argument( "-l", "--log2", action="store_true",
                     help="Whether to do  log2 transformation of gene expression [default FALSE]")

parser$add_argument( "-x", "--label.x.npc", type="double",required=F, default=0,
                     help="value should be between 0 and 1. Coordinates to be used for positioning the label, expressed in \"normalized parent coordinates\". [default 0]",
                     metavar="label.x.npc")
parser$add_argument( "-y", "--label.y.npc", type="integer",required=F, default=1,
                     help="value should be between 0 and 1. Coordinates to be used for positioning the label, expressed in \"normalized parent coordinates\". [default 1]",
                     metavar="label.y.npc")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
# parser$add_argument("-p", "--prefix", type="character", default="cor",
#                     help="out file name prefix [default cor]",
#                     metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default 5]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double", default=10,
                    help="the width of pic   inches [default 10]",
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

package_list <- c("tidyverse","ggpubr","reshape2")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}





#df
##         WaterMass Layer Depth richness Depth Temperature Salinity  Density
## C_sw_41         C    sw    41      776     3     21.3079  26.0646 1017.640
## C_mw_42         C    mw    42      297    10     21.7933  29.1307 1019.865
##              DO Turbidity  PO4  SiO3  NO2   NO3  NH4
## C_sw_41 7.61521     7.553 0.77 35.79 0.90 32.65 1.69
## C_mw_42 7.58181     1.817 0.59 25.80 1.09 20.95 1.14


#"R" (pearson coef), "rho" (spearman coef) and "tau" (kendall coef).
#alternative	
#a character string specifying the alternative hypothesis, must be one of "two.sided" (default), "greater" or "less". You can specify just the initial letter.


expset<-read.table(opt$expset,header=T,row.names = 1,check.names = F,stringsAsFactors = F,sep="\t",comment.char = "")
immu<-read.table(opt$immu,header=T,row.names = 1,check.names = F,stringsAsFactors = F,sep="\t",comment.char = "")

inter=intersect(colnames(expset),colnames(immu))
expset=t(expset[,inter])
immu=t(immu[,inter])





cor.coef.name	="R"


if(opt$method =="pearson"){
  cor.coef.name	="R"
}else if(opt$method =="spearman"){
  cor.coef.name	="rho"
}else if(opt$method =="kendall"){
  cor.coef.name	="tau"
}else{
  stop(sprintf("unknown method : %s",opt$method))
}


celltype=colnames(immu)

for(g in colnames(expset)){
  
  exp=expset[,g]
  if(opt$log2){
    exp=log2(exp+1)
  }
  
  df=data.frame(g=exp,immu,check.names = F)
  
  colnames(df)=c(g,celltype)
  
  df_all = melt(df, id=g)
  
  p <- ggscatter(df_all, x = "value", y = g,
                 color = "black",
                 shape = 19,
                 size = 1,
                  add = "reg.line",  # Add regressin line
                  add.params = list(color = "blue", fill = "lightgray"), # Customize reg. line
                  conf.int = TRUE )+  
  facet_wrap( ~ variable , scales="free_x", ncol=opt$ncol) +
  stat_cor(method =opt$method,p.accuracy = 0.001, 
           cor.coef.name	=cor.coef.name,
           r.accuracy = 0.01, 
           alternative=opt$alternative,
           label.x.npc=opt$label.x.npc, label.y.npc =opt$label.y.npc,
           label.sep=",",size=2.5,color="red")+theme_bw() 
  pdf(file=paste(opt$outdir,"/",g,".cor_plot.pdf",sep=""), height=opt$height, width=opt$width)
  print(p)
  dev.off()
  png(filename=paste(opt$outdir,"/",g,".cor_plot.png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
  print(p)
  dev.off()

}

