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

parser <- ArgumentParser(description='limma analysis : ')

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
parser$add_argument( "-P", "--pvalue", type="double",required=F, default=0.05,
                     help="set pvalue threshold [default 0.05]",
                     metavar="pvalue")
parser$add_argument( "-c", "--fc", type="double",required=F, default=2,
                     help="set fold change threshold [default 2]",
                     metavar="fc")

parser$add_argument( "-s", "--size", type="integer",required=F,default=0.7,
                     help="point size [optional, default: %(default)s]",
                     metavar="size")
parser$add_argument("-a", "--alpha", type="double", default=1,
                    help="point transparency [0-1] [optional, default:  %(default)s]",
                    metavar="alpha")
parser$add_argument("-X", "--x.lab", type="character", default="-log10(PValue)",
                    help="the label for x axis [optional, default:  %(default)s]",
                    metavar="x.lab")
parser$add_argument("-Y", "--y.lab", type="character", default="log2FC",
                    help="the label for y axis [optional, default:  %(default)s]",
                    metavar="y.lab")
parser$add_argument("-T", "--title", type="character", default="Volcano",
                    help="the label for main title [optional, default:  %(default)s]",
                    metavar="title")

parser$add_argument( "-H", "--height", type="double", default=4,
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

package_list <- c("DESeq2","edgeR","limma")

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
#print("read count data ...")
ori_data <- read.delim(opt$input, row.names = 1, header=TRUE,check.names =F,stringsAsFactors=F,comment.char = "")
exp_data <- ori_data[ , rownames(f_mat) ]
#print("read count data is over")

##获取选定样品表达矩阵数据
eSet<-exp_data[,rownames(f_mat)]

#head(eSet)


###分组比较设计
design = model.matrix(as.formula(paste0("~",opt$treatname,"+0")) , f_mat)

###差异比较，并提取结果
cont.matrix = makeContrasts(contrasts=paste0(opt$treatname,opt$case,"-",opt$treatname,opt$control), levels=design)   #注意case control ，后面作为对照
#print("read count data is over")
#如果有多个分组，两两进行比较，可以参考
#colnames(design) <- c("group1", "group2", "group3")
#contrast.matrix <- makeContrasts(group2-group1, group3-group2, group3-group1, levels=design)
	
#########################################################
#差异分析比较
###########################################################
fit = lmFit(eSet, design)
fit2 = contrasts.fit(fit, cont.matrix)
fit2 = eBayes(fit2)
tT = topTable(fit2, sort.by="logFC", resort.by = "P" ,n=Inf,adjust.method="fdr")
tT = subset(tT, select=c("adj.P.Val","P.Value","logFC"))
colnames(tT)=c("FDR","PValue","log2FC")

###设定差异基因筛选阈值
pvalue = opt$pvalue 
log2FC = log2(opt$fc)     
tT$regulate<-NA       #增加一列，添加上下调信息

tT$regulate[tT$PValue <  pvalue & tT$log2FC > log2FC] = "Up"
tT$regulate[tT$PValue <  pvalue  & -log2FC > tT$log2FC] = "Down"
tT$regulate[tT$PValue >= pvalue | log2FC >= abs(tT$log2FC)] = "Normal"
table(tT$regulate)

diff_genes <- tT[tT$regulate !='Normal',]
write.table(data.frame(ID=rownames(diff_genes),diff_genes), file=paste(opt$outdir,"/",opt$prefix,".DEG.final.tsv",sep=""),row.names = F,sep="\t",quote = F)

write.table(data.frame(ID=rownames(tT),tT), file=paste(opt$outdir,"/",opt$prefix,".all.tsv",sep=""), row.names = F,sep="\t",quote = F)

##############绘制差异基因火山图#####################################
tT$regulate<-factor(tT$regulate,levels=c("Up","Down","Normal"),order=T) #指定因子顺序，填色顺序

mycol<-brewer.pal(9, "Set1")

p<-ggplot(tT,aes(y=log2FC,x=-log10(PValue)))+
  geom_point(aes(colour=regulate),size=I(opt$size))+
  xlab(opt$x.lab) + ylab(opt$y.lab)+
  labs(title=opt$title)+
  scale_color_manual(values = c("Up"=mycol[1],"Normal"="gray","Down"=mycol[3]))+
  geom_hline(yintercept=c(log2FC,-log2FC),lty=2,size=I(0.2),colour="grey11")+
  geom_vline(xintercept=-log10(pvalue),lty=2,size=I(0.2),colour="grey11")+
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





