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

parser <- ArgumentParser(description='Hierarchical Clustering and  plot：https://www.omicsclass.com/article/1493')

parser$add_argument( "-i", "--input", type="character",required=T,
		help="input the dataset martix [required]",
		metavar="filepath")

parser$add_argument("-m", "--method", type="character",required=F,default="pearson",
		help="the cluster analysis method to be used. This should be one of: \"pearson\", \"spearman\", \"kendall\",  by default method=pearson",
		metavar="method")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
		help="output file directory [default cwd]",
		metavar="path")
# parser$add_argument("-n", "--name", type="character", default="demo",
#                     help="out file name prefix [default demo]",
#                     metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=15,
		help="the height of pic   inches  [default 15]",
		metavar="number")
parser$add_argument("-W", "--width", type="double", default=15,
		help="the width of pic   inches [default 15]",
		metavar="number")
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

package_list <- c("tidyverse","RColorBrewer","latticeExtra","lattice")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
	if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
		install.packages(p,  warn.conflicts = FALSE)
		suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
	}
}

df<-read.table(opt$input,header=T,row.names=1,check.names = F,stringsAsFactors = F,sep="\t")


sam_name=colnames(df)
keep_df=apply(df,1,mean)

df=df[keep_df>1,]
# init 
decor <- matrix(1,length(sam_name),length(sam_name))

colnames(decor) <- sam_name
rownames(decor) <- sam_name

decor<-round(cor(df,method=opt$method),4)


x <- decor
dd.row <- as.dendrogram(hclust(dist(x)))
row.ord <- order.dendrogram(dd.row)

dd.col <- as.dendrogram(hclust(dist(t(x))))
col.ord <- order.dendrogram(dd.col)

p <- levelplot(x[row.ord, col.ord],
	aspect = "fill",
	scales = list(x = list(rot = 90)),
	colorkey = list(space = "left"),
	col.regions=colorRampPalette(brewer.pal(5,"YlOrRd"))(256),
	main="All samples  correlation",
	legend =
	list(right =
		list(fun = dendrogramGrob,
		args =
		list(x = dd.col, ord = col.ord,
		side = "right",
		size = 10)),
		top =
		list(fun = dendrogramGrob,
		args =
		list(x = dd.row,
		side = "top",
		size = 10))), xlab="Sample",ylab="")

# output
file <- paste(opt$outdir, "/all_sample_cluster.png", sep="")
png(filename=file, height = opt$height*300, width = opt$width*300, res = 300, units = "px")
print(p)
dev.off()

file <- paste(opt$outdir, "/all_sample_cluster.pdf", sep="")
pdf(file=file, height = opt$height, width = opt$width)
print(p)
dev.off()

# output cor and cor number
#a<-paste('pearson',colnames(decor),sep=".")
#b<-paste('gene_num',colnames(cor_num),sep=".")
#df <- data.frame(decor=decor, cor_num=cor_num)
#df<-a
#colnames(df)<-c(a,b)
file <- paste(opt$outdir, "/all_sample_cor.tsv", sep="")
write.table(decor, file=file, sep="\t", quote=FALSE, col.names=TRUE, row.names=TRUE)


############################plot correlation ###########################################################
#colors =colorRampPalette(brewer.pal(9,"YlOrRd")[3:7])((max(decor)-min(decor))*10000+1)
#
##colors=rev(colors)
##colors
#pal=brewer.pal(9,"Set1")
#
#
#panel.cor <- function(x, y, digits = 4, prefix = "", cex.cor, ...) {
#	usr <- par("usr")
#	on.exit(par(usr))
#	par(usr = c(0, 1, 0, 1))
#	
#	x=10^x-1
#	
#	y=10^y-1
#	r <- round(cor(x, y),digits)
#	txt <- format(c(r, 0.123456789), digits = digits)[1]
#	#txt <- paste(prefix, r, sep = "")
#	if (missing(cex.cor)) {
#		cex.cor <- 0.8/strwidth(txt)
#	}
#	marg<-par("usr")
#	mcol=floor((r-min(decor))*10000)+1
#	#cat(paste(colors[mcol]),mcol,r,"\n")
#	rect(marg[1],marg[3],marg[2],marg[4],col=colors[mcol])
#	
#	#rect(x[1],x[3],x[2],x[4],col="lightgray ")
#	text(0.5, 0.5, txt, cex = cex.cor * (1 + r)/2,col="black")
#}
## To show histograms of each variable along the diagonal
#panel.hist <- function(x, ...) {
#	x=log10(10^x-1)
#	#x=x[!is.nan(x)]
#	usr <- par("usr")
#	on.exit(par(usr))
#	par(usr = c(usr[1:2], 0, 1.5))
#	#par(usr = c(usr[1:2], 0, 0.5))
##	lines(density(x),col="red",lwd=2)
#	h <- hist(x, breaks=30,plot = FALSE)
#	breaks <- h$breaks
#	nB <- length(breaks)
#	y <- h$counts
#	y <- y/max(y)
#	rect(breaks[-nB], 0, breaks[-1], y, col="white",border="black", ...)
#}
#
#panel.lm <- function(x, y, col =pal[1], bg = NA, pch = par("pch"), cex = 1, 
#		col.smooth = pal[2], ...) {
#	#x=log10(x+1)
#	#y=log10(y+1)
#	points(x, y, pch = pch, col = col, bg = bg, cex = cex)
#	rug(x,side=1,col=col,ticksize=0.02,lwd=0.2)
#	rug(y,side=2,col=col,ticksize=0.02,lwd=0.2)
#	#colormap(flipud(cool(256)))
#	abline(stats::lm(y ~ x), col = col.smooth, ...)
#}
#
#
#file <- paste(opt$outdir, "/all_sample_cor.png", sep="")
#png(filename=file, height = opt$height*300, width = opt$width*300, res = 300, units = "px")
#
#pairs(log10(df+1), pch = ".", upper.panel = panel.cor, diag.panel = panel.hist, 
#		lower.panel = panel.lm, main = "Correlation of all samples",gap=0)
#dev.off()
#
#
#file <- paste(opt$outdir, "/all_sample_cor.pdf", sep="")
#pdf(file=file, height = opt$height, width = opt$width)
#pairs(log10(df+1), pch = ".", upper.panel = panel.cor, diag.panel = panel.hist, 
#		lower.panel = panel.lm, main = "Pearson Correlation of all samples",gap=0)
#dev.off()
