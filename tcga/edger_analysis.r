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

parser <- ArgumentParser(description='edgeR analysis : https://www.omicsclass.com/article/1506')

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




	
	#过滤低表达基因
	keep <- rowSums(cpm(count_data)>1) >= max(min( table(f_mat[,opt$treatname]) )-1,1)
	count_data <- count_data[keep,]
	
	
	# 获得基因名称列表
	genes<-rownames(count_data)
	group <- relevel(as.factor(f_mat[,opt$treatname]), ref=opt$control)
	# 三个变量制作完成，可制作DEGlist 对象，准备用edgeR包分析差异基因
	#注意：rawdata 为基因在不同的样品中的count值，genes为基因列表，group为分组信息
	#
	y <- DGEList(counts=count_data, genes=genes, group=group)
	
	
	# TMM 标准化
	y <- calcNormFactors(y)
	
	# 分布估计
	y <- estimateCommonDisp(y, verbose=TRUE)
	y <- estimateTagwiseDisp(y)
	
	# 差异分析检验
	et <- exactTest(y)
	
	# 对基因的显著性表达进行‘多重检验’，获得FDR, fold change值 
	et$table$FDR <- p.adjust(et$table$PValue, method="BH")
	
	
	# 设置 FDR 和 fold change 阈值
	fdr = opt$fdr
	fold_change = opt$fc
	
	#筛选差异基因
	de <- decideTestsDGE(et, adjust.method="BH", p.value=fdr, lfc=log2(fold_change))
	#summary(de)
	
	# 标识基因的上下调信息
	et$table$regulate = as.factor(ifelse(et$table$FDR < fdr & abs(et$table$logFC) >log2(fold_change), ifelse(et$table$logFC>log2(fold_change),'Up','Down'),'Normal'))
	summary(et$table$regulate)
	
	
	colnames(et$table)<-c("log2FC",	"logCPM",	"PValue",	"FDR",	"regulate")
	# 筛选出差异表达的基因
	diff_genes <- et$table[et$table$regulate !='Normal',]
	#################
	# 输出结果       #
	#################
	

	write.table(data.frame(ID=rownames(diff_genes),diff_genes), file=paste(opt$outdir,"/",opt$prefix,".DEG.final.tsv",sep=""),row.names = F,sep="\t",quote = F)
	
	write.table(data.frame(ID=rownames(et$table),et$table), file=paste(opt$outdir,"/",opt$prefix,".all.tsv",sep=""), row.names = F,sep="\t",quote = F)
	
	
	
	
	##############绘制差异基因火山图#####################################
	et$table$regulate<-factor(et$table$regulate,levels=c("Up","Down","Normal"),order=T) #指定因子顺序，填色顺序
	library(RColorBrewer)
	
	
	mycol<-brewer.pal(9, "Set1")
	logFC<-log2(fold_change)
	
	
	p<-ggplot(et$table,aes(x=et$table$log2FC,y=-log10(et$table$FDR)))+
	  geom_point(aes(colour=et$table$regulate),size=I(opt$size))+
	  xlab(opt$x.lab) + ylab(opt$y.lab)+
	  labs(title=opt$title)+
	  scale_color_manual(values = c("Up"=mycol[1],"Normal"="gray","Down"=mycol[3]))+
	  geom_vline(xintercept=c(logFC,-logFC),lty=2,size=I(0.2),colour="grey11")+
	  geom_hline(yintercept=-log10(fdr),lty=2,size=I(0.2),colour="grey11")+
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


	


