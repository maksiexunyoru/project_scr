#!/usr/bin/Rscript

############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.07.20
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

parser <- ArgumentParser(description='download GEO data ; https://www.omicsclass.com/article/1492')


parser$add_argument("-g", "--gse", type="character",required=T,
                    help="GEO Series Accession  [required]",
                    metavar="gse")

parser$add_argument("-f", "--func", type="character",required=F,default="max",
                    help="dup gene name expression select func: mean max median  [default %(default)s]",
                    metavar="func")

parser$add_argument("-G", "--gpl", type="character",required=F,default=NULL,
                    help=" GPL file for annotation [default %(default)s]",
                    metavar="gpl")
parser$add_argument("-s", "--symbol", type="character",required=F,default="Gene Symbol",
                    help="Gene Symbol column name  [default %(default)s]",
                    metavar="Gene Symbol")
parser$add_argument("-p", "--palette", type="character",required=F,default="Accent",
					help="A palette name from RColorbrewer  [default %(default)s]",
					metavar="palette")
parser$add_argument( "-x", "--no.xaxis",  action='store_true',
                     help="not show x axis sample name  [default False]")
parser$add_argument( "-F", "--first",  action='store_true',
					 help="if One probe match multiple genes Names, take the first genes Names; otherwise delete it  [default False]")
parser$add_argument( "--log2", action='store_true',
                      help="whether do log2   normalize [optional, default: False]")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default %(default)s]",
                      metavar="outdir")
# parser$add_argument("-p", "--prefix", type="character", default="cox",
#                     help="out file name prefix [default cox]",
#                     metavar="prefix")
 parser$add_argument( "-H", "--height", type="double", default=8,
                      help="the height of pic   inches  [default %(default)s]",
                      metavar="height")
 parser$add_argument("-W", "--width", type="double", default=10,
                     help="the width of pic   inches [default %(default)s]",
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

package_list <- c("tidyverse","RColorBrewer","reshape2")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

package_list <- c("GEOquery","Biobase")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}



##################################################
###获取数据芯片平台注释信息，以及样品处理实验信息
##################################################
###通过阅读文献获得感兴趣的数据对应的登陆号，并准备下载
GSE <- toupper(opt$gse)

#如果无法下载参考：https://www.omicsclass.com/question/1963 ,   添加设置
#options( 'download.file.method.GEOquery' = 'libcurl' )  #如果下载失败可设置这个  auto libcurl 
GSET=NULL
gpl.table<-NULL

  
  #GPL 文件应去掉含有#号的行，第一列必须是探针ID，里面必须有 Gene symbol 列：
if(!is.null(opt$gpl)){
	gpl.table<-read.table(opt$gpl,header = T,row.names = 1,sep = "\t",check.names = F,quote = "",comment.char = "")
	colnames(gpl.table)[1]<-"Gene Symbol"
	
	GSET = getGEO(GSE, GSEMatrix =TRUE, getGPL = F,AnnotGPL=F,destdir=opt$outdir)  
	
}else{
	GSET = getGEO(GSE, GSEMatrix =TRUE, getGPL = T,AnnotGPL=T,destdir=opt$outdir)  
	
}




#head(gpl.table)

for(n in names(GSET)){
	message("name:",n)
  gset<-GSET[[n]]
  GSE=unlist(strsplit(n,split='_'))[1]
  GPL=gset$platform_id[1]
  
  
  
  
  
  #https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM51763  未标准化
  #https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1625995  标准化
  #利用pData()可以获得非常详细的样品处理信息
  pData = pData(gset) 
  
  print(head(pData))
  #所有样品实验处理信息
  write.table(data.frame(ID=rownames(pData),pData,check.names = F), file = paste(opt$outdir,"/",GSE,".sampleTreatmentdetail.tsv", sep = ""), sep="\t",row.names = F,quote = F)
  
  #利用fData()可以获得对应的芯片平台的设计和注释等信息
   if(is.null(opt$gpl)){
       fData = fData(gset)
     #GPL=gset@annotation
   }else{
     fData=gpl.table
   }
   
   if(is.na(GPL)){
	   stop("GPL ID not find:")
   }
  print(GPL)
  fData=read.table(paste0(GPL,".annot"),header = T,sep = "\t",row.names = 1,check.names = F)
  print(head(fData))
  #针对GSE数据，利用exprs()可以获得表达矩阵  ，数据是否标准化
  exprSet = exprs(gset)
  
  exprSet=as.data.frame(exprSet)
  if(opt$log2){
    exprSet=log2(exprSet+1)
  }
  
  
  #print(head(exprSet))
  
  inter=intersect(rownames(exprSet),rownames(fData))
  
  fData=fData[inter,,drop=F]
  exprSet=exprSet[inter,,drop=F]
  
  #print(head(fData[,1:10]))
  
  #print(head(exprSet[1:10,1:10]))
  
  colnames(fData)
  
  #exprSet$ID=fData$`Gene symbol`
  
  exprSet$ID=fData[,opt$symbol]
  
  #print(head(exprSet[1:10,]))
  exprSet=exprSet[exprSet$ID!="" & exprSet$ID!="---",]
  
 
  print(head(exprSet[1:10,1:10]))
  #一个探针多个ID 取一个name
if(opt$first){
	exprSet$ID=data.frame(sapply(exprSet$ID,function(x){unlist(strsplit(x,"\\s*///\\s*"))[1]}),stringsAsFactors = F)[,1]
}else{
	exprSet=exprSet[grep("///",exprSet$ID,invert=T),]
}
  
  
  #相同的基因处理
  exprSet<-exprSet %>% 
    arrange(ID) %>% 
    group_by(ID) %>% 
    summarise_all(get(opt$func))
  exprSet=as.data.frame(exprSet)
  
  #print(head(exprSet))
  #rownames(exprSet)<-exprSet$ID
  #exprSet=exprSet[,setdiff(colnames(exprSet),"ID")]
   
  
  #print(head(exprSet))
  write.table(exprSet, file = paste(opt$outdir,"/",GSE,".expressionMatrix.tsv", sep = ""),sep="\t", row.names = F,quote = F)
  

  #平台注释信息  把想要的信息写出去,由于平台信息，写出去老有重复行名报错，所以用RData写出
  #fData<-fData[,c("ID","Gene symbol","Gene ID","Gene title")]
  if(is.null(opt$gpl)){
    write.table(data.frame(ID=rownames(fData),fData), file = paste(opt$outdir,"/",GPL,".platformAnnotation.tsv", sep = ""),sep="\t", row.names = F,quote = F)
    
  }
  #cat("Download:",GSE,GPL,"\n")

	##########boxplot################
	#设置颜色
	plotdata=melt(exprSet)
	pal=brewer.pal(n =6,opt$palette)
	cols=colorRampPalette(pal)(ncol(exprSet))
	
	
	
	
	p0 <- ggplot(data=plotdata ,aes(x=variable, y = value,  fill=variable))+geom_boxplot(outlier.shape=NA ,fatten = 2,lwd=0.1)+
			labs(title="", x="sample", y="gene expression")+
			scale_fill_manual(values =cols,guide=FALSE )+
			theme_bw()+ theme(  
					panel.grid=element_blank(), 
					axis.text.x=element_text(colour="black",angle=45, hjust=1),
					axis.text.y=element_text(colour="black"),
					panel.border=element_rect(colour = "black"),
					legend.key = element_blank(),
					plot.title = element_text(hjust = 0.5))
	if(opt$no.xaxis){
		p0=p0+ theme(axis.text.x = element_blank()) + theme(axis.ticks.x = element_blank())
	}
	ylim1 = boxplot.stats(plotdata$value)$stats[c(1, 5)]
	p = p0 + coord_cartesian(ylim = ylim1*1.05)
	
	pdf(file=paste(opt$outdir,"/",GSE,".geneExp_boxplot.pdf",sep=""), height=opt$height, width=opt$width)
	#boxplot(exprSet,outline=F,las=1,xaxt="n",col=cols)
	#axis(side=1,at=1:10,las=2)
	print(p)
	dev.off()
	png(filename=paste(opt$outdir,"/",GSE,".geneExp_boxplot.png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
	#boxplot(exprSet,outline=F,las=1,xaxt="n",col=cols)
	#axis(side=1,at=1:10,las=2)
	print(p)
	dev.off()
	
	##############将上述信息进行保存##############
	#所有样品表达数据
	#print(paste(opt$outdir,"/",GSE,".expressionMatrix.tsv", sep = ""))



}


# ###################################################
# #从芯片的原始数据获得表达数据
# ###################################################
# 
# 
# files = list.files(setwd(paste0(workdir,"/",GSE,"_RAW")), pattern = "GSM")
# files
# AffyBatch=ReadAffy(filenames=files)    
# n.Sample = length(AffyBatch$sample)
# 
# SampleNames=sampleNames(AffyBatch)
# SampleNames
# #获得样品名字，去掉不必要的信息
# SampleNames<-substr(SampleNames,1,10)
# 
# SampleNames
# 
# ################第一个样本的灰度图##############
# pdf(file=paste(workdir,"/result/","image.1.pdf",sep=""),width = 9,height = 24)
# image(AffyBatch[,1])
# dev.off()
# 
# ##################原始数据荧光强度box分图##############
# ###基于affy包的boxplot,函数默认不显示异常值
# ###绘制箱线图
# #####################################
# #获取样品数量，并设置图片颜色
# cols = rainbow(n.Sample)
# 
# #绘图
# pdf(file=paste(workdir,"/result/","RawData_expressionDistribution.pdf",sep=""), width=24, height=18)
# par(cex = 0.7)
# if(n.Sample>40) par(cex = 0.5)
# boxplot(AffyBatch,col = cols,xaxt="n")
# axis(side=1,at=1:n.Sample,SampleNames,las=2)
# dev.off()
# 
# #################RNAdeg 完整性查看#########################
# RNAdeg=AffyRNAdeg(AffyBatch)
# #查看
# summaryAffyRNAdeg(RNAdeg)
# #绘图
# pdf(file=paste(workdir,"/result/RNAdeg.pdf",sep=""),width = 12,height = 9)
# plotAffyRNAdeg(RNAdeg,cols= cols)
# legend("topleft",legend=SampleNames,col= cols,lty=1,box.lty=0,bg=NA)
# box()
# dev.off()
# 
# ################芯片前处理RMA#######################
# ###背景处理（校正）
# ###标准化
# ###获取探针对应的表达矩阵(已经经过log2转化)
# ###基于rma一步完成 (PM)
# #################################################
# 
# eSet=rma(AffyBatch)   
# 
# #获得标准化之后的表达量值
# exprSet=exprs(eSet)
# 
# ###查看标准化后的数据分布
# ###基于基础graphics包的boxplot
# pdf(file=paste(workdir,"/result/","normalized_expressionDistribution.pdf",sep=""), width=24, height=18)
# par(cex = 0.7)
# if(n.Sample>40) par(cex = 0.5)
# boxplot(exprSet,col = cols, main = "expression", las = 2)
# dev.off()
# 
# ####################数据保存##################
# colnames(exprSet)<-SampleNames
# write.csv(exprSet, file = paste(workdir,"/result/normalized.expression_rma_from_rawData.csv", sep = ""),  row.names = T,quote = F)
# 
# 
# 
# ###################演示预处理MAS5####################
# #基于mas5一步获得未对数转化的结果(PM,MM)
# #前提：具备MM
# ########################################
# MM=mm(AffyBatch)
# 
# eSet_mas5=mas5(AffyBatch)
# #eSet_mas5@assayData$exprs
# exprSet_mas5=exprs(eSet_mas5)
# 
# par(cex = 0.7)
# if(n.Sample>40) par(cex = 0.5)
# boxplot(exprSet_mas5,col = cols, main = "expression", las = 2,outline=F)
# 
# ##############对数转换####################
# exprSet_mas5=log2(exprSet_mas5)
# 
# colnames(exprSet_mas5)<-SampleNames
# write.csv(exprSet_mas5, file = paste(workdir,"/result/normalized.expression_mas5_from_rawData.csv", sep = ""),  row.names = T,quote = F)
# 
# 
# par(cex = 0.7)
# if(n.Sample>40) par(cex = 0.5)
# boxplot(exprSet_mas5,col = cols, main = "expression", las = 2,outline=F)
# 
# 





# gpl	organism	bioc_package
# GPL32	Mus musculus	mgu74a
# GPL33	Mus musculus	mgu74b
# GPL34	Mus musculus	mgu74c
# GPL74	Homo sapiens	hcg110
# GPL75	Mus musculus	mu11ksuba
# GPL76	Mus musculus	mu11ksubb
# GPL77	Mus musculus	mu19ksuba
# GPL78	Mus musculus	mu19ksubb
# GPL79	Mus musculus	mu19ksubc
# GPL80	Homo sapiens	hu6800
# GPL81	Mus musculus	mgu74av2
# GPL82	Mus musculus	mgu74bv2
# GPL83	Mus musculus	mgu74cv2
# GPL85	Rattus norvegicus	rgu34a
# GPL86	Rattus norvegicus	rgu34b
# GPL87	Rattus norvegicus	rgu34c
# GPL88	Rattus norvegicus	rnu34
# GPL89	Rattus norvegicus	rtu34
# GPL91	Homo sapiens	hgu95av2
# GPL92	Homo sapiens	hgu95b
# GPL93	Homo sapiens	hgu95c
# GPL94	Homo sapiens	hgu95d
# GPL95	Homo sapiens	hgu95e
# GPL96	Homo sapiens	hgu133a
# GPL97	Homo sapiens	hgu133b
# GPL98	Homo sapiens	hu35ksuba
# GPL99	Homo sapiens	hu35ksubb
# GPL100	Homo sapiens	hu35ksubc
# GPL101	Homo sapiens	hu35ksubd
# GPL201	Homo sapiens	hgfocus
# GPL339	Mus musculus	moe430a
# GPL340	Mus musculus	mouse4302
# GPL341	Rattus norvegicus	rae230a
# GPL342	Rattus norvegicus	rae230b
# GPL570	Homo sapiens	hgu133plus2
# GPL571	Homo sapiens	hgu133a2
# GPL886	Homo sapiens	hgug4111a
# GPL887	Homo sapiens	hgug4110b
# GPL1261	Mus musculus	mouse430a2
# GPL1352	Homo sapiens	u133x3p
# GPL1355	Rattus norvegicus	rat2302
# GPL1708	Homo sapiens	hgug4112a
# GPL2891	Homo sapiens	h20kcod
# GPL2898	Rattus norvegicus	adme16cod
# GPL3921	Homo sapiens	hthgu133a
# GPL4191	Homo sapiens	h10kcod
# GPL5689	Homo sapiens	hgug4100a
# GPL6097	Homo sapiens	illuminaHumanv1
# GPL6102	Homo sapiens	illuminaHumanv2
# GPL6244	Homo sapiens	hugene10sttranscriptcluster
# GPL6947	Homo sapiens	illuminaHumanv3
# GPL8300	Homo sapiens	hgu95av2
# GPL8490	Homo sapiens	IlluminaHumanMethylation27k
# GPL10558	Homo sapiens	illuminaHumanv4
# GPL11532	Homo sapiens	hugene11sttranscriptcluster
# GPL13497	Homo sapiens	HsAgilentDesign026652
# GPL13534	Homo sapiens	IlluminaHumanMethylation450k
# GPL13667	Homo sapiens	hgu219
# GPL15380	Homo sapiens	GGHumanMethCancerPanelv1
# GPL15396	Homo sapiens	hthgu133b
# GPL17897	Homo sapiens	hthgu133a
