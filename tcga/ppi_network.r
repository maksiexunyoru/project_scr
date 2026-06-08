############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.06.02
#version 1.1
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




#######命令行参数设置################################################################################
parser <- ArgumentParser(description='GO enrich analysis : https://www.omicsclass.com/article/1505')

parser$add_argument( "-g", "--gene.list", type="character",required=T,
                     help="diff expressed gene list file, required",
                     metavar="gene.list")

parser$add_argument( "-s", "--species", type="integer",required=F,default=9606,
                     help="NCBI taxonomy identifiers of the organism  (e.g. 9606 for Human, 10090 for mouse). default 9606 ",
                     metavar="ann.db")

parser$add_argument( "-t", "--score_threshold", type="integer",required=F,default=700,
                     help="a threshold for the combined scores of the interactions, such that any interaction below that threshold is not loaded in the network (by default the score threshold is set to 700)",
                     metavar="score_threshold")

parser$add_argument( "-v", "--version", type="character",required=F,default="11.5",
                     help="define the STRING version to be used [optional, default: 11.5 ]",
                     metavar="version")

parser$add_argument( "-p", "--prefix", type="character",required=F,
                     help="the output file prefix  [optional, default: PPI ]",
                     metavar="prefix")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument( "-H", "--height", type="double", default=10,
                     help="the height of pic   inches  [default 10]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double", default=10,
                    help="the width of pic   inches [default 10]",
                    metavar="width")
opt <- parser$parse_args()

if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}

#######加载必要的包#####################################################
# library(clusterProfiler)
# library(enrichplot)
# library(DOSE)
# library(topGO)
# library(GO.db)
# library(ggplot2)

#包的加载

# package_list <- c("tidyverse","getopt")
# # 判断R包加载是否成功如果加载不成功自动安装
# for(p in package_list){
#   if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
#     install.packages(p,  warn.conflicts = FALSE)
#     suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
#   }
# }

package_list <- c("STRINGdb","rlist")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}




#####################################################################################
#PPI 蛋白互作网络分析
####################################################################################




# 读取差异表达的文件，获得差异表达基因列表
degs = read.table(opt$gene.list,header=T,comment.char = "",check.names=F,row.names = 1)
degs$gene <- rownames(degs)
#head(degs)

# 查看有多少差异表达的基因需要分析 
cat("Total input genes:", dim(degs)[1],"\n")


# 获取物种的分类编号
# get_STRING_species(version="10", species_name=NULL) 
# 9606 代表人类
string_db <- STRINGdb$new(version=opt$version, species=opt$species,
                          score_threshold=opt$score_threshold, input_directory= opt$outdir)

head(degs$gene)


# 将基因的ID map 到string 数据库中， 不一定每个基因都能map上,注意列名
deg_mapped <- string_db$map( degs, "gene", removeUnmappedRows = TRUE )

head(degs)


# 查看有多少ID map 上了 
cat("Total String id mapped :", dim(deg_mapped)[1],"\n")

# 将所有的结果输出到文件，后面采用cytoscape 进行网络分析
hits <- deg_mapped$STRING_id
IDmap=data.frame(ID=deg_mapped$gene,STRINGID=hits)

info <- string_db$get_interactions(hits)



anno=string_db$get_annotations(hits)

#基因名字对应
info$fromGeneName<-deg_mapped$gene[match(info$from,deg_mapped$STRING_id)]
info$toGeneName<-deg_mapped$gene[match(info$to,deg_mapped$STRING_id)]

info=info[!duplicated(info),]
write.table(info,  file = paste0(opt$outdir,"/",opt$prefix, ".gene_network.tsv"), row.names = F,quote = F,sep="\t")
write.table(anno,  file =  paste0(opt$outdir,"/",opt$prefix,".gene_anno.tsv"), row.names = F,quote = F,sep="\t")
write.table(deg_mapped,  file =  paste0(opt$outdir,"/",opt$prefix,".ID_info_table.tsv"), row.names = F,quote = F,sep="\t")


pdf(file = paste0(opt$outdir,"/",opt$prefix,".network.pdf"),width=opt$width, height=opt$height)
string_db$plot_network(  hits)
dev.off()
png(paste0(opt$outdir,"/",opt$prefix,".network.png"),width=opt$width*300, height=opt$height*300,res=300, units="px")
string_db$plot_network(  hits)
dev.off()

