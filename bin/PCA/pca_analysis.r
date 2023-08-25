#!/usr/bin/Rscript
#Rscript /share/work/renzx/script/PCA/pca_analysis.r -i /share/nas1/renzx/project2022.8/zx-20191016-539_PCA/report/3.gene_expression/All_gene_fpkm.xls -m meta.txt -g group -T 5000


############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.05.23
#version 1.0
#学习R课程：
#R 语言入门与基础绘图：
# https://study.163.com/course/introduction/1209073807.htm?share=1&shareId=1030291076
#R 语言绘图ggplot2等等：
# https://study.163.com/course/introduction/1006149012.htm?share=1&shareId=1030291076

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

parser <- ArgumentParser(description='PCA analysis and scatter plot')

parser$add_argument( "-i", "--input", type="character",required=T,
		help="input the dataset martix [required]",
		metavar="filepath")
parser$add_argument("-m", "--metadata", type="character",required=T,
		help="input metadata file path[required]",
		metavar="metadata")

parser$add_argument( "-T", "--top", type="integer",required=F, default=NULL,
		help="select top gene to analysis [default NULL]",
		metavar="top")

parser$add_argument( "-g", "--group", type="character",required=T,
		help="input group id in metadata file to fill color[required]",
		metavar="group")
parser$add_argument( "-s", "--size", type="integer",required=F,default=3,
		help="point size [optional, default: 3]",
		metavar="size")
parser$add_argument("-a", "--alpha", type="double", default=1,
		help="point transparency [0-1] [optional, default: 1]",
		metavar="alpha")
parser$add_argument("-e", "--ellipse", action='store_true',
		help="whether draw ellipse [optional, default: False]")
parser$add_argument("-l", "--log2", action='store_true',
		help="log2 transfer data [optional, default: False]")
parser$add_argument("-L", "--label", action='store_true',
		help="whether show pionts sample name [optional, default: False]")
parser$add_argument("-X", "--x.lab", type="character", default="PC1",
		help="the label for x axis [optional, default: PC1]",
		metavar="x.lab")
parser$add_argument("-Y", "--y.lab", type="character", default="PC2",
		help="the label for y axis [optional, default: PC2]",
		metavar="y.lab")
parser$add_argument("-t", "--title", type="character", default="PCA",
		help="the label for main title [optional, default: PCA]",
		metavar="title")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
		help="output file directory [default cwd]",
		metavar="outdir")
parser$add_argument("-n", "--name", type="character", default="demo",
		help="out file name prefix [default demo]",
		metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=5,
		help="the height of pic   inches  [default 5]",
		metavar="height")
parser$add_argument("-W", "--width", type="double", default=5,
		help="the width of pic   inches [default 5]",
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

package_list <- c("ggplot2","RColorBrewer","ggrepel")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
	if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
		install.packages(p,  warn.conflicts = FALSE)
		suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
	}
}

# package_list <- c("GSVA","limma","GSEABase","cmapR","ConsensusClusterPlus")
# 
# for(p in package_list){
#   if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install(p)
#     suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
#   }
# }



mycolorc=list(
		brewer.pal(5, "Blues"),
		brewer.pal(5, "BuGn"),
		brewer.pal(5, "BuPu"),
		brewer.pal(5, "Oranges"),
		brewer.pal(5, "Reds"),
		brewer.pal(5, "Greys"))
mycolor=c(
		brewer.pal(9, "Set1"),
		brewer.pal(8, "Set2"),
		brewer.pal(12, "Set3"),
		brewer.pal(12, "Paired"),
		brewer.pal(8, "Dark2"),
		brewer.pal(8, "Accent"))
#-----------------------------------------------------------------
# reading data
#-----------------------------------------------------------------
# reading data
#注意跳过第一行：skip=1
df<-read.table(opt$input,header=T,row.names=1,check.names = F,stringsAsFactors = F,sep="\t")

#df=df[!rownames(df)%in%c("P-value",	"Correlation",	"RMSE"),]


df <- df[rowSums(df)>0,]
if(opt$log2){
	df<-log2(df+1)
}

if(!is.null(opt$top)){
	probesetvar <- apply(df, 1, var) #表达变化大的基因
	df <- df[order(probesetvar, decreasing=TRUE)[1:opt$top],]
}

metadata<-read.table(opt$metadata,header=T,check.names = F,row.names=1,stringsAsFactors = F,sep="\t",comment.char = "")


#(nrow(data)-1)/3  perplexity

#df=t(df)
pca <- prcomp(t(df),scale = TRUE)
summary(pca)

pca.pc=pca$x[,1:2]
pca.sd=pca$sdev

xpc1=summary(pca)$importance[2,1]
ypc2=summary(pca)$importance[2,2]

p.data=as.data.frame(pca.pc)


cat("pca.sd:\n\n")
#names(pca.sd)<-row.names(p.data)
cat(pca.sd)
cat("\n\n")
#print("aa")

metadata<-metadata[rownames(pca.pc),,drop=F]
#head(metadata)
p.data<-cbind(p.data,metadata)

#head(p.data)
write.table(p.data,file = paste(opt$outdir,"/",opt$name,".pcs.tsv",sep="") ,quote = F,sep="\t",row.names = T)

#mycol<-colorRampPalette(c("red","yellow","springgreen","royalblue"))
#mycol <- mycol(30)
mycol=c(brewer.pal(9,"Set1"),brewer.pal(7,"Set2"),brewer.pal(12,"Set3"),brewer.pal(12,"Paired"),brewer.pal(8,"Dark2"),brewer.pal(7,"Accent"))
shape.value <- c(15:20,1:14,21:25)

#绘图
p <- ggplot(p.data, aes(x=PC1, y=PC2, group=get(opt$group)))+
		geom_point(data=p.data,aes(shape=get(opt$group),colour=get(opt$group),fill=get(opt$group)),size=opt$size,alpha=opt$alpha) + 
		#geom_point(data=p.data,aes(colour=get(opt$group),fill=get(opt$group)),size=opt$size,alpha=opt$alpha) +
		scale_shape_manual(name=opt$group,values=shape.value)+
		scale_color_manual(name=opt$group,values =mycol)+
		scale_fill_manual(name=opt$group,values =mycol)+
		xlab(paste(opt$x.lab,"(",round(as.double(xpc1),4)*100,"%)",sep="")) + ylab(paste(opt$y.lab,"(",round(as.double(ypc2),4)*100,"%)",sep=""))+
		labs(title=opt$title)+theme_bw()+ theme(  
				panel.grid=element_blank(), 
				axis.text.x=element_text(colour="black"),
				axis.text.y=element_text(colour="black"),
				panel.border=element_rect(colour = "black"),
				legend.key = element_blank(),plot.title = element_text(hjust = 0.5))


# 是否添加置信椭圆
if (opt$ellipse ){
	p = p + stat_ellipse(aes(colour=get(opt$group)),level=0.68)
	#p = p + ggforce::geom_mark_ellipse(aes(fill = get(opt$group), color = get(opt$group)))#数量太少强制添加椭圆
}
if (opt$label){
	p = p + geom_text_repel(label = paste(rownames(p.data)), colour="black", size=2)
}

pdf(file=paste(opt$outdir,"/",opt$name,".pdf",sep=""), height=opt$height, width=opt$width)
print(p)
dev.off()
png(filename=paste(opt$outdir,"/",opt$name,".png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(p)
dev.off()





