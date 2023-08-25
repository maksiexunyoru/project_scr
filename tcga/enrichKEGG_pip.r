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
parser <- ArgumentParser(description='KEGG enrich analysis : https://www.omicsclass.com/article/1503')

parser$add_argument( "-g", "--gene.list", type="character",required=T,
                     help="diff expressed gene list file, required",
                     metavar="gene.list")

parser$add_argument( "-d", "--ann.db", type="character",required=F,default="org.Hs.eg.db",
                     help="org.Hs.eg.db or org.Mm.eg.db ,for more info visit: https://www.omicsclass.com/article/1244 [optional, default:  %(default)s ]",
                     metavar="ann.db")

parser$add_argument( "-t", "--idtype", type="character",required=F,default="SYMBOL",
                     help="deg gene id type: ENSEMBL SYMBOL ENTREZID GENENAME   [optional, default: SYMBOL ]",
                     metavar="idtype")
# parser$add_argument( "-T", "--totype", type="character",required=F,default="ENTREZID",
#                      help="convert  id to [optional, default: ENTREZID ]  [optional, default:  %(default)s ]",
#                      metavar="totype")
parser$add_argument( "-s", "--show.type", type="character",required=F,default="ENTREZID",
                     help="set example ID type name [optional, default:  %(default)s ]",
                     metavar="show.type")
parser$add_argument( "-O", "--organism", type="character",required=F,default="hsa",
                     help="organism ,for more info visit: https://www.omicsclass.com/article/787 [optional, default:  %(default)s ]",
                     metavar="organism")

parser$add_argument( "-p", "--pvalueCutoff", type="double",required=F,default=0.05,
                     help="pvalue cutoff on enrichment tests to report, [optional, default: %(default)s ]",
                     metavar="pvalueCutoff")

parser$add_argument( "-q", "--qvalueCutoff", type="double",required=F,default=0.2,
                     help="qvalue cutoff on enrichment tests to report as significant. Tests must pass i) pvalueCutoff on unadjusted pvalues, ii) pvalueCutoff on adjusted pvalues and iii) qvalueCutoff on qvalues to be reported., [optional, default:  %(default)s ]",
                     metavar="qvalueCutoff")
parser$add_argument( "-c", "--showCategory", type="double",required=F,default=10,
                     help="how many KEGG Category to show, [optional, default:  %(default)s ]",
                     metavar="showCategory")

parser$add_argument( "-n", "--prefix", type="character",required=F,default="KEGG",
                     help="the output file prefix  [optional, default:  %(default)s ]",
                     metavar="prefix")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument( "-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default  %(default)s]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double", default=7,
                    help="the width of pic   inches [default  %(default)s]",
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

package_list <- c("clusterProfiler","enrichplot","DOSE","topGO","GO.db",opt$ann.db,"pathview")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}




############################################################

cat("please set right --idtype you input to analysis, The example ID types below are supported: \n")
columns(get(opt$ann.db))
my_key <- head(keys(get(opt$ann.db), keytype=opt$show.type))
id.type<-c("ENZYME","GENENAME", "EVIDENCE", "EVIDENCEALL", "GO","GOALL", "ONTOLOGY", "ONTOLOGYALL", "PATH", "PMID", "REFSEQ") 
id.type<-setdiff(columns(get(opt$ann.db)),id.type)
#select(get(opt$ann.db), keys=my_key, columns=id.type, keytype=opt$show.type)



#######################################GO富集分析##############################################################################
#读取文件中的GeneID (ENSEMBL ID) 
degs = read.table(opt$gene.list,row.names = 1,header = T,check.names = F)
GENE_list = rownames(degs)  

#工作路径,并创建两个文件夹方便切换保存文件
workdir = opt$outdir
#setwd(workdir)

keyType="ENTREZID"
if(opt$idtype !="ENTREZID"){
  GENE_list.table = bitr(GENE_list, #数据集
                        fromType=opt$idtype, #
                        toType="ENTREZID",  # 
                        OrgDb=opt$ann.db) #
  keyType="ENTREZID"
  GENE_list=GENE_list.table[,"ENTREZID"]
  degs<-degs[GENE_list.table[,opt$idtype],]
  write.table(GENE_list.table, file = paste0(opt$outdir,"/",opt$prefix,"_degene.id.map.tsv"),sep = "\t", row.names =F,quote = F)
  
}

####################################KEGG富集分析#########################################################################################
# KEGG pathway 富集分析

#data(geneList, package="DOSE")
#GENE_list <- names(geneList)[abs(geneList) > 2]

#GENE_list
kegg = enrichKEGG(gene = GENE_list,
		organism     = opt$organism ,
		keyType = "kegg",   #	one of "kegg", 'ncbi-geneid', 'ncib-proteinid' and 'uniprot'
		pAdjustMethod = "BH",
		pvalueCutoff = opt$pvalueCutoff,
		qvalueCutoff = opt$qvalueCutoff)
head(kegg)


write.table(kegg, file = paste0(opt$outdir,"/",opt$prefix,"_KEGG_enrichment_stat.tsv"), row.names =F,quote = F,sep = "\t")
#KEGG富集结果气泡图

p<-dotplot(kegg,x = "GeneRatio",
	showCategory = opt$showCategory,
	color = "p.adjust",        #one of pvalue or p.adjust
	font.size = 12)+ ggtitle("KEGG Enrichment")+xlab("geneRatio") +ylab("Pathway")

pdf(file=paste(opt$outdir,"/",opt$prefix,"_kegg_dotplot.pdf",sep=""), height=opt$height, width=opt$width)
print(p)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,"_kegg_dotplot.png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(p)
dev.off()

p=barplot(kegg, showCategory=opt$showCategory, x = "GeneRatio")+
  ggtitle("KEGG Enrichment")+xlab("geneRatio") +ylab("Pathway")

pdf(file = paste0(opt$outdir,"/",opt$prefix,"_kegg_barplot.pdf"),width=opt$width, height=opt$height)
print(p)
dev.off()
png( paste0(opt$outdir,"/",opt$prefix,"_kegg_barplot.png"),width=opt$width*300, height=opt$height*300,res=300, units="px")
print(p)
dev.off()



setwd(opt$outdir)
if("log2FC" %in% colnames(degs)){
  #提取FC的值，在map上进行颜色标注
  map_ids=NULL
  if("log2FC" %in% colnames(degs)){
    map_ids = as.matrix(degs['log2FC'])
  }else{
    map_ids=rep(1,ncol(degs))
  }

  row.names(map_ids)<-GENE_list  
  
  # 绘制富集的pathway,针对结果中的所有pathway
  for (pathway_id in kegg$ID){
    pathway_id=gsub(opt$organism,"",pathway_id)
    print(pathway_id)
    map = pathview(gene.data  = map_ids,
                   pathway.id = pathway_id,
                   gene.idtype=keyType,  #kegg
                   limit      = list(gene=max(abs(map_ids)), cpd=1),
                   species    = opt$organism, 
                   kegg.native = TRUE)
  }
  
}else{
  #提取FC的值，在map上进行颜色标注
  #map_ids = as.matrix(degs['log2FC'])
  
  #row.names(map_ids)<-GENE_list  
  
  # 绘制富集的pathway,针对结果中的所有pathway
  for (pathway_id in kegg$ID){
    pathway_id=gsub(opt$organism,"",pathway_id)
    print(pathway_id)
    map = pathview(gene.data  = GENE_list,
                   pathway.id = pathway_id,
                   gene.idtype=keyType,  #kegg
                   #limit      = list(gene=max(abs(GENE_list)), cpd=1),
                   species    = opt$organism, 
                   kegg.native = TRUE)
  }
  
}




