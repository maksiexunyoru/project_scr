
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
parser <- ArgumentParser(description='GSEA enrich analysis :https://www.omicsclass.com/article/1504 ')

parser$add_argument( "-a", "--all.deg.file", type="character",required=T,
                     help="all diff express gene list file,must include log2FC column, required",
                     metavar="all.deg.file")
parser$add_argument( "-g", "--gmtfile", type="character",required=T,
                     help="GSEA gmtfile function class file, required",
                     metavar="gmtfile")

parser$add_argument( "-p", "--pvalueCutoff", type="double",required=F,default=0.1,
                     help="pvalue cutoff on enrichment tests to report, [optional, default: %(default)s ]",
                     metavar="pvalueCutoff")
parser$add_argument( "-t", "--top", type="integer",required=F,default=10,
                     help="top NES for barplot [optional, default:%(default)s ]",
                     metavar="top")
# parser$add_argument( "-q", "--qvalueCutoff", type="double",required=F,default=0.2,
#                      help="qvalue cutoff on enrichment tests to report as significant. Tests must pass i) pvalueCutoff on unadjusted pvalues, ii) pvalueCutoff on adjusted pvalues and iii) qvalueCutoff on qvalues to be reported., [optional, default: 0.2 ]",
#                      metavar="qvalueCutoff")
# parser$add_argument( "-c", "--showCategory", type="double",required=F,default=10,
#                      help="how many GO Category to show, [optional, default: 10 ]",
#                      metavar="showCategory")

parser$add_argument( "-n", "--prefix", type="character",required=F,default="GSEA",
                     help="the output file prefix  [optional, default: %(default)s ]",
                     metavar="prefix")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument( "-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default %(default)s]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double", default=5,
                    help="the width of pic   inches [default %(default)s]",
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

package_list <- c("tidyverse","getopt")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

package_list <- c("clusterProfiler","enrichplot","DOSE",opt$ann.db)

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}


############################################################
#cat("please set right --idtype you input to analysis, The example ID types below are supported: \n")
#columns(get(opt$ann.db))
#my_key <- head(keys(get(opt$ann.db), keytype=opt$show.type))
#id.type<-c("ENZYME","GENENAME", "EVIDENCE", "EVIDENCEALL", "GO","GOALL", "ONTOLOGY", "ONTOLOGYALL", "PATH", "PMID", "REFSEQ") 
#id.type<-setdiff(columns(get(opt$ann.db)),id.type)
#select(get(opt$ann.db), keys=my_key, columns=id.type, keytype=opt$show.type)

###########################################GSEA富集分析#############################################################################3
#读取基因功能分类数据集：
#更多功能富集集下载：https://software.broadinstitute.org/gsea/downloads.jsp#msigdb
#http://www.gsea-msigdb.org/gsea/msigdb/collections.jsp

genelist = read.table(opt$all.deg.file,row.names = 1,header = T,check.names = F)


#对基因按照差异倍数从大到小排序

genelist<-genelist[order(genelist$log2FC,decreasing = T),]  

#读入基因分类数据库
gmtfile <- opt$gmtfile  
c2 <- read.gmt(gmtfile)
head(c2)

#普通的超几何富集分析(可选分析)
#enrich <- enricher(genelist$Entrez.ID, TERM2GENE=c2)

#GSEA富集分析
glist<-genelist$log2FC
#names(glist)<-genelist$Entrez.ID
names(glist)<-row.names(genelist)
glist <- sort(glist,decreasing = T)
#glist

#head(glist)
gsea <- GSEA(glist, TERM2GENE=c2, verbose=FALSE,pvalueCutoff = opt$pvalueCutoff)

#head(gsea)

p=ggplot(gsea %>% arrange(desc(NES) ) %>% head(n= opt$top), aes(reorder(Description, NES), NES)) +
  geom_col(fill="red" ) +
  coord_flip() +
  labs(x="Gene Set", y="Normalized Enrichment Score",
       title="NES from GSEA") +
  theme_minimal()

pdf(file = paste0(opt$outdir,"/",opt$prefix,"_","topNES_barplot.pdf"),width=opt$width, height=opt$height)
print(p)
dev.off()
png( paste0(opt$outdir,"/",opt$prefix,"_","topNES_barplot.png"),width=opt$width*300, height=opt$height*300,res=300, units="px")
print(p)
dev.off()

# p=ggplot(gsea %>% arrange(NES ) %>% head(n= 10), aes(reorder(Description, NES), NES)) +
#   geom_col(fill="red" ) +
#   coord_flip() +
#   labs(x="Gene Set", y="Normalized Enrichment Score",
#        title="NES from GSEA") +
#   theme_minimal()
# 
# pdf(file = paste0(opt$outdir,"/",opt$prefix,"_","bottomNES_barplot.pdf"),width=opt$width, height=opt$height)
# print(p)
# dev.off()
# png( paste0(opt$outdir,"/",opt$prefix,"_","bottomNES_barplot.png"),width=opt$width*300, height=opt$height*300,res=300, units="px")
# print(p)
# dev.off()



#富集结果输出
write.table(gsea, file = paste0(opt$outdir,"/",opt$prefix,"_gsea_enrichment_stat.tsv"), row.names =F,quote = F,sep="\t")

for(id in gsea$ID){
	#p<-gseaplot(gsea, geneSetID = id,title = id,color="#DAB546", color.line='firebrick',color.vline="steelblue")
	p<-gseaplot2(gsea, geneSetID = id,title = id,color="#DAB546")
	pdf(file=paste(opt$outdir,"/",opt$prefix,"_",id,".pdf",sep=""), height=opt$height, width=opt$width)
	print(p)
	dev.off()
	png(filename =paste(opt$outdir,"/",opt$prefix,"_",id,".png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
	print(p)
	dev.off()
}


