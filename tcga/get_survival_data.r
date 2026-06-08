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

parser <- ArgumentParser(description='get clinical for survival analysis')

parser$add_argument( "-c", "--clinical", type="character",required=T,
                     help="input the clinical martix file  [required]",
                     metavar="clinical")
parser$add_argument("-m", "--metadata", type="character",required=F,
                    help="input metadata file path[required]",
                    metavar="metadata")

# parser$add_argument( "-g", "--geneinfo", type="character",required=F, default=NULL,
#                      help="input gene info to add gene Name to result [default NULL]",
#                      metavar="geneinfo")
parser$add_argument( "-f", "--follow", type="character",required=F, default=30,
                     help="follow-up ≤ the days were excluded from the survival analysis [default 30]",
                     metavar="follow-up")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument("-p", "--prefix", type="character", default="cox",
                    help="out file name prefix [default cox]",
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

package_list <- c("tidyverse","survival")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

# package_list <- c("RegParallel")
# 
# for(p in package_list){
#   if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install(p)
#     suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
#   }
# }



# mycolorc=list(
#   brewer.pal(5, "Blues"),
#   brewer.pal(5, "BuGn"),
#   brewer.pal(5, "BuPu"),
#   brewer.pal(5, "Oranges"),
#   brewer.pal(5, "Reds"),
#   brewer.pal(5, "Greys"))
# mycolor=c(
#   brewer.pal(9, "Set1"),
#   brewer.pal(8, "Set2"),
#   brewer.pal(12, "Set3"),
#   brewer.pal(12, "Paired"),
#   brewer.pal(8, "Dark2"),
#   brewer.pal(8, "Accent"))
#-----------------------------------------------------------------
# reading data
#-----------------------------------------------------------------

datClin = read.table(opt$clinical,header=T,check.names = F,stringsAsFactors = F,sep="\t",comment.char = "")

# 提取相关信息（病人编号，死亡时间，随访状态）
clin_info <-datClin[,c('bcr_patient_barcode','days_to_death','vital_status','days_to_last_follow_up')]
clin_info <- as.data.frame(clin_info)

clin_info<-subset(clin_info,vital_status=="Alive"|vital_status=="Dead")

# 基于vital_status， 如果是alive 那就选择最后随访时间(days_to_last_follow_up)， 否则选择死亡时间(days_to_death)
clin_info$TIME <- ifelse(clin_info$vital_status == 'Alive', clin_info$days_to_last_follow_up,clin_info$days_to_death)
clin_info<-subset(clin_info,!is.na(TIME))
# 基于vital_status 转换成0，1
clin_info$EVENT <- ifelse(clin_info$vital_status == 'Alive', 0,1)

# 选取需要的数据
clin <- clin_info[,c('bcr_patient_barcode','TIME','EVENT')]
colnames(clin)<-c('patient','TIME','EVENT')

clin<-subset(clin,TIME>opt$follow)


#metadata 信息中去掉正常组织样本，便于合并临床信息


if(!is.null(opt$metadata)){
  metadata<-read.table(opt$metadata,header=T,check.names = F,stringsAsFactors = F,sep="\t",comment.char = "")
  if ("shortLetterCode" %in% colnames(metadata)){
    cat("keep Primary solid Tumor sample:\n")
    metadata=subset(metadata,shortLetterCode=="TP")
  }else if ("definition" %in% colnames(metadata)){
    cat("keep Primary solid Tumor sample:\n")
    metadata=subset(metadata,definition=="Primary solid Tumor")
  }else{
    stop("there is no shortLetterCode or definition column in metadata, please check ")
  }
  

#合并临床数据与metadata数据  

cat("inner_join metadata and clin by patient  \n") 

meta_clindata=inner_join(metadata, clin, by = "patient")

write.table(meta_clindata,file = paste0(opt$outdir,"/",opt$prefix,".tsv"),sep="\t",quote = F,row.names = F)
}else{
  
  write.table(clin,file = paste0(opt$outdir,"/",opt$prefix,".tsv"),sep="\t",quote = F,row.names = F)
  
}
