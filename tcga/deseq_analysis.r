############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2020.04.09
#version 1.0
#学习R课程：
#R 语言入门与基础绘图：
# https://zzw.h5.xeknow.com/s/2G8tHr
#R 语言绘图ggplot等等：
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

parser <- ArgumentParser(description='DESeq2 analysis : https://www.omicsclass.com/article/1500')

parser$add_argument( "-i", "--input", type="character",required=T,
                     help="input  read count file [required]",
                     metavar="filepath")

parser$add_argument("-m", "--metadata", type="character",required=T,
                    help="metadata file , required",
                    metavar="filepath")
parser$add_argument("-t", "--treatname", type="character",required=T,
                    help="treat colname in group file, required",
                    metavar="treatname")

parser$add_argument(  "--control", type="character",required=T,
                     help="set control group name  required")
parser$add_argument( "--case", type="character",required=T,
                     help="set case group name  required")
parser$add_argument( "-f", "--fdr", type="double",required=F, default=0.05,
                     help="set fdr threshold [default 0.05]",
                     metavar="fdr")
parser$add_argument( "-c", "--fc", type="double",required=F, default=2,
                     help="set fold change threshold [default 2]",
                     metavar="fc")

parser$add_argument( "-s", "--size", type="integer",required=F,default=0.7,
                     help="point size [optional, default: %(default)s]",
                     metavar="size")
parser$add_argument("-a", "--alpha", type="double", default=1,
                    help="point transparency [0-1] [optional, default:  %(default)s]",
                    metavar="alpha")
parser$add_argument("-X", "--x.lab", type="character", default="log2FC",
                    help="the label for x axis [optional, default:  %(default)s]",
                    metavar="x.lab")
parser$add_argument("-Y", "--y.lab", type="character", default="-log10(FDR)",
                    help="the label for y axis [optional, default:  %(default)s]",
                    metavar="y.lab")
parser$add_argument("-T", "--title", type="character", default="Volcano",
                    help="the label for main title [optional, default:  %(default)s]",
                    metavar="title")

parser$add_argument( "-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default  %(default)s]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double", default=5,
                    help="the width of pic   inches [default  %(default)s]",
                    metavar="width")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default  %(default)s]",
                     metavar="path")
parser$add_argument("-p", "--prefix", type="character", default="Volcano",
                    help="out file name prefix [default  %(default)s]",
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

package_list <- c("tidyverse","RColorBrewer","getopt")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

package_list <- c("DESeq2","edgeR")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}


# abstract factor matrix
abstract_factors <- function(file) {
	# read factor
	f_mat <- read.table(file, row.names = 1,header=TRUE,check.names =F,sep="\t",stringsAsFactors = F)
	# check
	# return
	
	f_mat=filter(f_mat, get(opt$treatname) == opt$control | get(opt$treatname) == opt$case)
	
	f_mat=f_mat[,opt$treatname,drop=F]
	
	return(f_mat)
}

################################################################
f_mat <- abstract_factors(opt$metadata)
print("abstract_factors is over")


# read Count data
print("read count data ...")
ori_data <- read.delim(opt$input, row.names = 1, header=TRUE,check.names =F,stringsAsFactors=F,comment.char = "")
count_data <- ori_data[ , rownames(f_mat) ]
print("read count data is over")



	# create count data set
	colData=data.frame(condition=f_mat[,opt$treatname])
	rownames(colData)<-rownames(f_mat)
	#过滤低表达基因
	keep <- rowSums(cpm(count_data)>1) >= max(min( table(f_mat[,opt$treatname]) )-1,1)
	count_data <- count_data[keep,]
	
	dds <- DESeqDataSetFromMatrix(countData =count_data,
			colData = colData,
			design = ~ condition)
	
	dds$condition <- relevel(dds$condition, ref=opt$control)
	dds <- DESeq(dds)
	res <- results(dds,cooksCutoff =F)
	print ("------------------------------res-----------------------------------------\n")

	res<-as.data.frame(res)
	

	
	# calculate the FC cutoff
	fc_cutoff <- ifelse( as.numeric(opt$fc)<=1, 0, log2(as.numeric(opt$fc)) )
	print(fc_cutoff)
	
	# select DEG
	significant<-as.vector(res$padj)
	significant[is.na(significant)]<-"Normal"

	significant[(res$padj<as.numeric(opt$fdr)) & (res$log2FoldChange > fc_cutoff)]<-"Up"
	significant[(res$padj<as.numeric(opt$fdr)) & (res$log2FoldChange < -fc_cutoff)]<-"Down"
	significant[(res$padj>=as.numeric(opt$fdr))|((res$log2FoldChange <= fc_cutoff) & (res$log2FoldChange >= -fc_cutoff)) ]<-"Normal"
	significant<-as.factor(significant)

  table(significant)
	de<-data.frame(ID=rownames(res),PValue=res$pvalue,FDR=res$padj,log2FC=res$log2FoldChange,regulate=significant)

	write.table(subset(de,regulate=="Up"|regulate=="Down"), file=paste(opt$outdir,"/",opt$prefix,".DEG.final.tsv",sep=""),row.names = F,sep="\t",quote = F)
	            
	write.table(de, file=paste(opt$outdir,"/",opt$prefix,".all.tsv",sep=""), row.names = F,sep="\t",quote = F)
	
	
	############################
	
	mycol=brewer.pal(9,"Set1")
	yline=-log10(as.numeric(opt$fdr))
	xline=c(fc_cutoff,-fc_cutoff)

	de$regulate<-factor(de$regulate,levels=c("Up","Down","Normal"),ordered = T)
	p <- ggplot(data=de,aes(log2FC, -log10(FDR),color=regulate))+
	     geom_point(size=I(opt$size),alpha=opt$alpha)+  xlab(opt$x.lab) + ylab(opt$y.lab)+
	       labs(title=opt$title)+
	scale_color_manual(values = c("Up"=mycol[1],"Normal"="gray","Down"=mycol[3]))+
	geom_vline(xintercept=xline,lty=2,size=I(0.2),colour="grey11")+
	geom_hline(yintercept=yline,lty=2,size=I(0.2),colour="grey11")+
	theme_bw()+ theme(  
	  panel.grid=element_blank(), 
	  axis.text.x=element_text(colour="black"),
	  axis.text.y=element_text(colour="black"),
	  panel.border=element_rect(colour = "black"),
	  legend.key = element_blank(),
	  legend.title = element_blank(),plot.title = element_text(hjust = 0.5))

	pdf(file=paste(opt$outdir,"/",opt$prefix,".Volcano.pdf",sep=""), height=opt$height, width=opt$width)
	print(p)
	dev.off()
	png(filename=paste(opt$outdir,"/",opt$prefix,".Volcano.png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
	print(p)
	dev.off()
	
	
	


