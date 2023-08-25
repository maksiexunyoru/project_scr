#!/usr/bin/Rscript
############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2020.07.29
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

parser <- ArgumentParser(description=' t.test  annova  and  wilcox.test: https://www.omicsclass.com/article/1496 ')

parser$add_argument( "-i", "--input", type="character",required=T,
		help="input alpha diversity celltype  file[required]",
		metavar="filepath")
parser$add_argument( "-v", "--celltype", type="character",nargs='+',required=T,
		help="which celltype  to compare :  \"B cell\" ...[required]",
		metavar="celltype")
parser$add_argument("-m", "--metadata", type="character",required=T,
		help="input metadata file path[required]",
		metavar="filepath")
parser$add_argument( "-g", "--group", type="character",required=T,
		help="group name from metadata to test[required]",
		metavar="group")
parser$add_argument( "-b", "--groupby", type="character",required=F, default=NULL,
		help="main group name from metadata to test [default NULL]",
		metavar="groupby")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
		help="output file directory [default cwd]",
		metavar="path")
parser$add_argument("-n", "--name", type="character", default="demo",
                    help="out file name prefix [default demo]",
                    metavar="prefix")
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

immune.mat<-read.table(opt$input,header=T,row.names=1,check.names = F,stringsAsFactors = F,sep="\t")
#immune.mat=immune.mat[!rownames(immune.mat)%in%c("P-value",	"Correlation",	"RMSE"),]
cell_type=rownames(immune.mat)

cell_type=gsub("\\s+","_",cell_type)
cell_type=gsub("\\+","",cell_type)
rownames(immune.mat)=cell_type

celltype=gsub("\\s+","_",opt$celltype)
celltype=gsub("\\+","",celltype)
immune.mat<-t(immune.mat)


metadata<-read.table(opt$metadata,header=T,row.names=1,check.names = F,stringsAsFactors = F,sep="\t",comment.char = "")
metadata<-metadata[rownames(immune.mat),]
mydata<-cbind(immune.mat,metadata)

################t 检验##################################
#print(celltype)
#head(mydata)

for (i in c(celltype)){
		f<-as.formula(paste(i,"~",opt$group))
		if(is.null(opt$groupby)){
			
			t.result<-compare_means( f, data = mydata, method = "t.test") 
			w.result<-compare_means( f, data = mydata, method = "wilcox.test") 
			write.csv(rbind(t.result,w.result),file =  paste0(opt$outdir,"/",opt$name,"_",i,"_",opt$group,"_t.test_and_wilcox.csv"),quote =F )
		}else{
			t.result<-compare_means( f, data = mydata, method = "t.test", group.by=opt$groupby) 
			w.result<-compare_means( f, data = mydata, method = "wilcox.test", group.by=opt$groupby) 
			write.csv(rbind(t.result,w.result),file = paste0(opt$outdir,"/",opt$name,"_",i,"_",opt$groupby,"_",opt$group,"_t.test_and_wilcox.csv"),quote =F )
		}
	
}




############################方差检验######################################
mygroup<-mydata[,opt$group]
#mygroup

if(nlevels(as.factor(mygroup))>2){
	for (i in c(celltype)){
		f<-as.formula(paste(i,"~",opt$group))
		if(is.null(opt$groupby)){
		
			anova.result<-compare_means( f, data = mydata, method = "anova")
			stat.test <- aov(f, data = mydata) %>%tukey_hsd()
			write.csv(anova.result,file = paste0(opt$outdir,"/",opt$name,"_",i,"_",opt$group,"_anova.global.csv"),quote =F )
			write.csv(stat.test,file = paste0(opt$outdir,"/",opt$name,"_",i,"_",opt$group,"_anova.tukey_hsd.csv"),quote =F,append=T )
		}else{
			#t.result<-compare_means( f, data = mydata, method = "anova", group.by=opt$groupby) 
			#w.result<-compare_means( f, data = mydata, method = "kruskal.test", group.by=opt$groupby) 
			#write.csv(rbind(t.result,w.result),file = paste(i,group.by=opt$groupby,opt$group,"anova_and_kruskal",".csv",sep="_"),quote =F )
		}
		
	}
}

