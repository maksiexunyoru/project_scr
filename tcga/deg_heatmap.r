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

parser <- ArgumentParser(description='plot  heatmap: https://www.omicsclass.com/article/1501')

parser$add_argument( "-i", "--input", type="character",required=T,
                     help="input the immune res data,[required]",
                     metavar="filepath")
parser$add_argument("-m", "--metadata", type="character",required=T,
                    help="input metadata file path[required]",
                    metavar="filepath")

parser$add_argument("-t", "--treatname", type="character",required=T,
                    help="treat colname in group file, required",
                    metavar="treatname")

parser$add_argument(  "--control", type="character",required=T,
                      help="set control group name  required")
parser$add_argument( "--case", type="character",required=T,
                     help="set case group name  required")

parser$add_argument( "-l", "--genelist", type="character",required=F,default=NULL,
                     help="gene list file to keep [default NULL]",
                     metavar="filepath")
parser$add_argument("-T", "--top", type="integer", default=NULL,
                    help="The most abundant species number to plot [default NULL]",
                    metavar="topnumber")
parser$add_argument( "--scale", type="character",required=F,default="row",
                     help="character indicating if the values should be centered and scaled in either the row direction or the column direction, or none. Corresponding values are \"row\", \"column\" and \"none\"  default=\"row\" ")
parser$add_argument( "--cluster_rows", action='store_true',
                    help="whether  cluster_rows [optional, default: False]")
parser$add_argument( "--cluster_cols", action='store_true',
                     help="whether cluster_cols [optional, default: False]")
parser$add_argument( "--show_rownames", action='store_true',
                     help="whether show_rownames [optional, default: False]")
parser$add_argument( "--show_colnames", action='store_true',
                     help="whether show_colnames [optional, default: False]")
parser$add_argument( "--log2", action='store_true',
                     help="whether do log2 transfrom  [optional, default: False]")

parser$add_argument( "-c", "--color", type="character",nargs='+',required=F,default=c("blue", "white", "red"),
                     help="color map of heatmap, give three color [default=c('blue', 'white', 'red')",
                     metavar="color")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument("-p", "--prefix", type="character", default="demo",
                    help="out file name prefix [default demo]",
                    metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=9,
                     help="the height of pic   inches  [default 9]",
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





package_list <- c("tidyverse","reshape2","RColorBrewer","pheatmap")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

# package_list <- c("GSVA","limma","GSEABase","cmapR")
# 
# for(p in package_list){
#   if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install(p)
#     suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
#   }
# }








mycol=c("grey",brewer.pal(6,"Set2"),rev(brewer.pal(9,"Set1")),brewer.pal(12,"Set3"),brewer.pal(12,"Paired"),brewer.pal(8,"Dark2"),brewer.pal(7,"Accent"))

metadata<-read.table(opt$metadata,header=T,check.names = F,row.names=1,stringsAsFactors = F,sep="\t",comment.char = "")

#-----------------------------------------------------------------
# reading data
#-----------------------------------------------------------------

df<-read.table(opt$input,sep="\t",row.names = 1,header = TRUE,check.names=FALSE,comment.char="")




#df[1:6,1:5]
#样本分组
metadata=filter(metadata, get(opt$treatname) == opt$control | get(opt$treatname) == opt$case)

metadata=metadata[,opt$treatname,drop=F]


my_sample_col <- metadata[,opt$treatname,drop=F]
sample.num=nrow(my_sample_col)


if(! opt$cluster_cols){

  sample.names=row.names(my_sample_col)
  sample.names=sample.names[order(my_sample_col[,opt$treatname])]
  df=df[,sample.names]
}else{
  df=df[,row.names(my_sample_col)]
}



if(!is.null(opt$genelist)){
  
  gl<-read.table(opt$genelist,header=T,check.names = F,row.names=1,stringsAsFactors = F,sep="\t",comment.char = "")
  df=df[rownames(gl),]
}


if(!is.null(opt$top)){
  probesetvar <- apply(df, 1, var) #表达变化大的基因
  df <- df[order(probesetvar, decreasing=TRUE)[1:opt$top],]
}






mycolor=c(
  brewer.pal(9, "Set1"),
  brewer.pal(8, "Set2"),
  brewer.pal(12, "Set3"),
  brewer.pal(12, "Paired"),
  brewer.pal(8, "Dark2"),
  brewer.pal(8, "Accent"))


mycolorc=list(
  brewer.pal(3, "Blues"),
  brewer.pal(3, "BuGn"),
  brewer.pal(3, "BuPu"),
  brewer.pal(3, "Oranges"),
  brewer.pal(3, "Reds"),
  brewer.pal(3, "Greys"))

ann_colors = list()

start=1
end=1
contunious.g=NULL
for(i in 1:length(opt$treatname)){
  
  if (class(metadata[,opt$treatname[i]]) == "character"){
    
    
    mygroup=as.factor(metadata[,opt$treatname[i]])
    
    if (i ==1 ){
      start=1
      end=nlevels(as.factor(metadata[,opt$treatname[i]]))
      ann_colors[[opt$treatname[i]]]=mycolor[start:end]
      names(ann_colors[[opt$treatname[i]]])=unique(mygroup)
      start=end+1
    }else{
      end=start+nlevels(as.factor(metadata[,opt$treatname[i]]))-1
      ann_colors[[opt$treatname[i]]]=mycolor[start:end]
      names(ann_colors[[opt$treatname[i]]])=unique(mygroup)
      start=end+1
    }
  }else if(class(metadata[,opt$treatname[i]]) == "integer" | class(metadata[,opt$treatname[i]]) == "double"){
    
    contunious.g=c(contunious.g,opt$treatname[i])
  }
}

if(!is.null(contunious.g)){
  for(i in 1:length(contunious.g)){
    
    ann_colors[[contunious.g[i]]]=mycolorc[[i]]
    
  }
  
}


#df=power(df)

#ann_colors
#my_sample_col
#color_map<-colorRampPalette(c("blue", "white", "red"))(100)
color_map<-colorRampPalette(opt$color)(100)
#更多热图参数调整见：https://www.omicsclass.com/article/1162

#write.csv(df,file = "aa.csv")
if(opt$log2){
  df=log2(df+1)
}
#my_sample_col
pdf(file=paste(opt$outdir,"/",opt$prefix,".pdf",sep=""), height=opt$height, width=opt$width)
pheatmap(df,color=color_map,border=FALSE, 
         scale=opt$scale,
         annotation_col = my_sample_col,
         annotation_colors=ann_colors,
         show_colnames=opt$show_colnames,
         show_rownames=opt$show_rownames,
         cluster_rows=opt$cluster_rows,
         cluster_cols=opt$cluster_cols
)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
pheatmap(df,color=color_map,border=FALSE, 
         scale=opt$scale,
         annotation_col = my_sample_col,
         annotation_colors=ann_colors,
         show_colnames=opt$show_colnames,
         show_rownames=opt$show_rownames,
         cluster_rows=opt$cluster_rows,
         cluster_cols=opt$cluster_cols
)
dev.off()




