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
parser <- ArgumentParser(description='GO enrich analysis: https://www.omicsclass.com/article/1502 ')

parser$add_argument( "-g", "--gene.list", type="character",required=T,
                     help="diff expressed gene list file, required",
                     metavar="gene.list")

parser$add_argument( "-d", "--ann.db", type="character",required=F,default="org.Hs.eg.db",
                     help="org.Hs.eg.db or org.Mm.eg.db ,for more info visit: https://www.omicsclass.com/article/1244 [optional, default: %(default)s ]",
                     metavar="ann.db")

parser$add_argument( "-t", "--idtype", type="character",required=F,default="SYMBOL",
                     help="deg gene id type: ENSEMBL SYMBOL ENTREZID GENENAME   [optional, default:  %(default)s ]",
                     metavar="idtype")
# parser$add_argument( "-T", "--totype", type="character",required=F,default="ENTREZID",
#                      help="convert  id to [optional, default: ENTREZID ]  [optional, default: ENTREZID ]",
#                      metavar="totype")
parser$add_argument( "-s", "--show.type", type="character",required=F,default="ENTREZID",
                     help="set example ID type name [optional, default: ENTREZID ]",
                     metavar="show.type")

parser$add_argument( "-p", "--pvalueCutoff", type="double",required=F,default=0.05,
                     help="pvalue cutoff on enrichment tests to report, [optional, default:  %(default)s ]",
                     metavar="pvalueCutoff")

parser$add_argument( "-q", "--qvalueCutoff", type="double",required=F,default=0.2,
                     help="qvalue cutoff on enrichment tests to report as significant. Tests must pass i) pvalueCutoff on unadjusted pvalues, ii) pvalueCutoff on adjusted pvalues and iii) qvalueCutoff on qvalues to be reported., [optional, default: 0.2 ]",
                     metavar="qvalueCutoff")
parser$add_argument( "-c", "--showCategory", type="double",required=F,default=10,
                     help="how many GO Category to show, [optional, default:  %(default)s ]",
                     metavar="showCategory")

parser$add_argument( "-n", "--prefix", type="character",required=F,default="enrichGO",
                     help="the output file prefix  [optional, default: %(default)s ]",
                     metavar="prefix")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument( "-H", "--height", type="double", default=6,
                     help="the height of pic   inches  [default %(default)s]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double", default=7,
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

package_list <- c("clusterProfiler","enrichplot","DOSE","topGO","GO.db",opt$ann.db,"Rgraphviz")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}



############################################################
#supported example ID 
cat("please set right --idtype you input to analysis, The example ID types below are supported: \n")
columns(get(opt$ann.db))
my_key <- head(keys(get(opt$ann.db), keytype=opt$show.type))
id.type<-c("ENZYME","GENENAME", "EVIDENCE", "EVIDENCEALL", "GO","GOALL", "ONTOLOGY", "ONTOLOGYALL", "PATH", "PMID", "REFSEQ") 
id.type<-setdiff(columns(get(opt$ann.db)),id.type)
#select(get(opt$ann.db), keys=my_key, columns=id.type, keytype=opt$show.type)


#######################################GO富集分析##############################################################################
#读取文件中的GeneID (ENSEMBL ID) 
degs = read.table(opt$gene.list,row.names = 1,header = T,check.names = F)
GENE_list = rownames(degs)  #基因ID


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

# GO富集分析,分"BP","CC","MF"三类进行,针对'ENSEMBL'，classify = "BP"，classify = "CC" ，classify = "MF"  运行三次
# 切换工作目录
res=NULL
for (classify in c("BP","MF","CC")){
  #classify="BP"
  #GENE_list
	print(paste("analysis classify:",classify))
	ego <- enrichGO(gene          = GENE_list,
			keyType       = keyType,  
			OrgDb         = opt$ann.db,   
			ont           = classify,
			pAdjustMethod = "BH",
			pvalueCutoff  = opt$pvalueCutoff,
			qvalueCutoff  = opt$qvalueCutoff,
			readable      = T)
	

	#查看富集结果
	#ego_results <- summary(ego)
	#ego_results
	print(dim(ego))
	if (nrow(ego)==0){next}
	res=rbind(res,data.frame(class=classify,ego,check.names = F))
	
	#富集结果柱状图 
	
	p=barplot(ego, showCategory=opt$showCategory, x = "GeneRatio")+ ggtitle(sprintf("GO Enrichment (%s)",classify))+xlab("geneRatio") +ylab("Category")
	p=p+scale_y_discrete(labels=function(x) str_wrap(x, width=45))
	pdf(file = paste0(opt$outdir,"/",opt$prefix,"_",classify,"_ego_barplot.pdf"),width=opt$width, height=opt$height)
	print(p)
	dev.off()
	png( paste0(opt$outdir,"/",opt$prefix,"_",classify,"_ego_barplot.png"),width=opt$width*300, height=opt$height*300,res=300, units="px")
	print(p)
	dev.off()
	
	
	p=dotplot(ego, showCategory=opt$showCategory, x = "GeneRatio")+ggtitle(sprintf("GO Enrichment (%s)",classify))+xlab("geneRatio") +ylab("Category")
	p=p + scale_y_discrete(labels=function(x) str_wrap(x, width=45))
	#富集结果气泡图
	pdf(file = paste0(opt$outdir,"/",opt$prefix,"_",classify,"_ego_dotplot.pdf"),width=opt$width, height=opt$height)
  print(p)
  dev.off()
	
  png( paste0(opt$outdir,"/",opt$prefix,"_",classify,"_ego_dotplot.png"),width=opt$width*300, height=opt$height*300,res=300, units="px")
  print(p)
  dev.off()
	
	
	
	#富集topGO图
  
	# pdf(file = paste0(opt$outdir,"/",opt$prefix,"_",classify,"_topGO.pdf"),width=24, height=18)
	# plotGOgraph(ego)
	# dev.off()
	# png(paste0(opt$outdir,"/",opt$prefix,"_",classify,"_topGO.png"),width=24*300, height=18*300,res=300, units="px")
	# plotGOgraph(ego)
	# dev.off()
	
	#pdf(file =paste0(opt$prefix,"_",classify,"_enrich_map.pdf") )
	#enrichMap(ego)
	#dev.off()
}	

write.table(res, file = paste0(opt$outdir,"/",opt$prefix,"_GO_enrichment_stat.tsv"), row.names =F,quote = F,sep = "\t")






#
#df_classed<-dplyr::select(res,Class,p.adjust,Description)%>%group_by(Class) %>% slice_min(order_by = p.adjust, n = 5)
#
#
#df_classed$Class <- factor(df_classed$Class, ordered=T,levels = c("Cellular Component","Biological Process","Molecular Function")) 
#df_classed=df_classed[order(df_classed$Class,df_classed$p.adjust,decreasing =c( T,T)),]
#df_classed$Description <- ordered(df_classed$Description, levels=df_classed$Description) 
#
#p<-ggplot(data=df_classed, aes(x=Description, y=-log10(p.adjust),fill=Class))+
#		geom_bar(stat="identity")+coord_flip()+
#		xlab("GO Term") + ylab("-log10(p.adjust)") + 
#		labs(title="GO enrichment")+
#		guides(col = guide_legend(reverse = TRUE))+
#		scale_fill_brewer(palette="Set2",guide = guide_legend(title = NULL))+
#		scale_x_discrete(labels=function(x) str_wrap(x, width=45))+ 
#		#geom_text(aes(label=items_num),color='black',size=items_num_size,hjust=1)
#		theme_bw()+ theme(  
#				panel.grid=element_blank(), 
#				axis.text.x=element_text(colour="black"),
#				axis.text.y=element_text(colour="black"),
#				panel.border=element_rect(colour = "black"))+
#		theme(legend.key = element_blank(),legend.title = element_blank())
## #富集结果气泡图
#pdf(file = paste0(opt$outdir,"/",opt$prefix,"_","barplot.pdf"),width=opt$width, height=opt$height)
#print(p)
#dev.off()
#
#png( paste0(opt$outdir,"/",opt$prefix,"_","barplot.png"),width=opt$width*300, height=opt$height*300,res=300, units="px")
#print(p)
#dev.off()
#
#
