#!/usr/bin/Rscript
############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.07.30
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

parser <- ArgumentParser(description=' box plot  : ')

parser$add_argument( "-i", "--input", type="character",required=T,
		help="input gene expression set result file[required]",
		metavar="filepath")
parser$add_argument( "-G", "--geom", type="character",required=F,default="boxplot",
                     help="set type  of plot: boxplot, violin  [default=%(default)s]",
                     metavar="geom")
parser$add_argument( "-p", "--palette", type="character",nargs="+",required=F, default=c("#e41a1c","#377eb8","#4daf4a","#984ea3","#ff7f00","#ffff33","#a65628","#f781bf","#999999"),
                     help="fill color palette [default  %(default)s]",
                     metavar="palette")
parser$add_argument("-T", "--title", type="character", default="",
                    help="the label for main title [optional, default: %(default)s]",
                    metavar="title")
parser$add_argument( "-x", "--xlab", type="character",required=F, default="Sample",
                     help="input xlab [default %(default)s]",
                     metavar="xlab")
parser$add_argument( "-y", "--ylab", type="character",required=F, default="Gene expression",
                     help="input ylab [default %(default)s]",
                     metavar="ylab")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default %(default)s]",
                     metavar="path")
parser$add_argument("-n", "--name", type="character", default="demo",
                    help="out file name prefix [default %(default)s]",
                    metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=4,
                     help="the height of pic   inches  [default %(default)s]",
                     metavar="number")
parser$add_argument("-W", "--width", type="double", default=5,
                    help="the width of pic   inches [default %(default)s]",
                    metavar="number")

opt <- parser$parse_args()

if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}




#包的加载

package_list <- c("tidyverse","reshape2","RColorBrewer","ggpubr","rstatix")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}
#############################################3



#######################################################
exprSet<-read.table(opt$input,header=T,row.names=1,check.names = F,stringsAsFactors = F,sep="\t")

df=melt(exprSet)
cols=colorRampPalette(opt$palette)(ncol(exprSet))



if( opt$geom=="boxplot"){
  p <-ggplot(data=df ,aes(x=variable,y=value, fill=variable)) +
		  labs(title="", x=opt$xlab, y=opt$ylab)+
    #scale_fill_viridis_d( option = "D")+
    #geom_violin(alpha=0.5, position = position_dodge(width = .75),size=1,color=NA) +
    geom_boxplot(notch = FALSE,  outlier.size = -1, color="black",lwd=0.5, alpha = 0.7,show.legend = T)
    # geom_point( shape = 21,size=2, position = position_jitterdodge(), color="black",alpha=1)+
    #ggbeeswarm::geom_quasirandom(shape = 21,size=1, dodge.width = .75, color="black",alpha=.5,show.legend = F)
  
}

head(df)
if( opt$geom=="violin"){
  p <-ggplot(data=df ,aes(x=variable,y=value, fill=variable)) +
		  labs(title="", x=opt$xlab, y=opt$ylab)+
    #scale_fill_viridis_d( option = "D")+
    geom_violin(alpha=0.5, position = position_dodge(width = .75),size=0.5,color="black")
    #geom_boxplot(notch = FALSE,outlier.size = -1, color="black",lwd=0.5, alpha = 0.7,show.legend = F)
    # geom_point( shape = 21,size=2, position = position_jitterdodge(), color="black",alpha=1)
    #ggbeeswarm::geom_quasirandom(shape = 21,size=1, dodge.width = .75, color="black",alpha=.5,show.legend = F)
    
}



# #head(df)
p<-p+  scale_fill_manual(values =cols,guide=FALSE )+
  theme_bw()+ theme(
    panel.grid=element_blank(),
    axis.text.x=element_text(colour="black",angle=90, hjust=1),
    axis.text.y=element_text(colour="black"),
    panel.border=element_rect(colour = "black"),
    legend.key = element_blank(),
    plot.title = element_text(hjust = 0.5))

png(filename=paste0(opt$outdir,"/",opt$name,".",opt$geom,".png"), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(p)
dev.off()
pdf(file=paste0(opt$outdir,"/",opt$name,".",opt$geom,".pdf"), height=opt$height, width=opt$width)
print(p)
dev.off()

