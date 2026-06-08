############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2020.04.13
#version 1.0
#学习R课程：
#R 语言入门与基础绘图：
# https://zzw.h5.xeknow.com/s/2G8tHr
#R 语言绘图ggplot2等等：
# https://zzw.h5.xeknow.com/s/26edpc

###############################################################################################

#安装富集分析需要的包
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("enrichplot")
BiocManager::install("GSEABase")
BiocManager::install("pathview")
BiocManager::install("clusterProfiler")
BiocManager::install("topGO")
#20个模式物种注释文件：https://www.omicsclass.com/article/1244
BiocManager::install("org.Hs.eg.db")

#非模式物种需要的包
BiocManager::install("AnnotationHub")
BiocManager::install("biomaRt")

install.packages("getopt")

#######加载必要的包#####################################################
library(clusterProfiler)
library(pathview)
library(GSEABase)
library(enrichplot)
#模式物种
library(AnnotationHub)
library(biomaRt)
############################################################

workdir = "D:/rnaseq/rnaseq_demo/7.enrich"
#如果workdir文件夹不存在则创建
if( !file.exists(workdir) ){
	if( !dir.create(workdir, showWarnings = FALSE, recursive = TRUE) ){
		stop(paste("dir.create failed: workdir=",workdir,sep=""))
	}
}

#工作路径,并创建两个文件夹方便切换保存文件
setwd(workdir)
dir.create("GO")
dir.create("KEGG")
dir.create("GSEA")

db="org.Hs.eg.db"
requireNamespace(db, quietly = TRUE)
#######################################GO富集分析##############################################################################
#读取文件中的GeneID (ENSEMBL ID) 
deg_file="../5.deg/HBR_vs_UHR.DEG.final.tsv"
degs = read.table(deg_file,row.names = 1,header = T,check.names = F)
DEG_list = rownames(degs)  #基因ENSEMBL ID


#ENSEMBL ID 转换成ENTERZID
DEG_list.table1 = bitr(DEG_list, #数据集
            fromType="ENSEMBL", #输入为ENSEMBL格式
            toType="ENTREZID",  # 转为ENTERZID格式
            OrgDb="org.Hs.eg.db") #人类 数据库

DEG_list.table2 = bitr(DEG_list, #数据集
                fromType="ENSEMBL", #输入为ENSEMBL格式
                toType="SYMBOL",  # 转为ENTERZID格式
                OrgDb="org.Hs.eg.db") #人类数据库
DEG_list.table<-merge(DEG_list.table1,DEG_list.table2,by="ENSEMBL")
write.table(DEG_list.table, file = "deg.id.map.tsv",sep = "\t", row.names =F,quote = F)




# GO富集分析,分"BP","CC","MF"三类进行,针对'ENSEMBL'，classify = "BP"，classify = "CC" ，classify = "MF"  运行三次
# 切换工作目录
setwd(paste(workdir,"GO",sep="/"))	


classify="CC"
ego = enrichGO(gene          = DEG_list.table$ENTREZID,
		keyType       = 'ENTREZID',  
		OrgDb         = db,   
		ont           = classify,
		pAdjustMethod = "BH",
		pvalueCutoff  = 0.05,
		qvalueCutoff  = 0.05,
		readable      = T)
write.csv(ego, file = paste(classify,"_GO_enrichment_stat.csv",sep = ""), row.names =T,quote = F)

#查看富集结果
ego_results = summary(ego)
ego_results


#富集结果柱状图 
pdf(file = paste(classify,"_ego_barplot.pdf",sep = ""),width=12, height=12)
barplot(ego, showCategory=20, x = "GeneRatio")
dev.off()

#富集结果气泡图
pdf(file = paste(classify,"_ego_dotplot.pdf", sep = ""),width=12, height=12)
dotplot(ego, showCategory=20, x = "GeneRatio")
dev.off()

#富集topGO图
pdf(file = paste(classify,"_topgo.pdf",sep = ""),width=24, height=18)
plotGOgraph(ego)
dev.off()

pdf(file =paste(classify,"enrich_map.pdf",sep = "") )
enrichMap(ego)
dev.off()


####################################KEGG富集分析#########################################################################################
# KEGG pathway 富集分析,针对ENTREZID
kegg = enrichKEGG(gene         = DEG_list.table$ENTREZID,
		organism     = 'hsa',
		pvalueCutoff = 0.05)
head(kegg)

#切换工作目录
setwd(paste(workdir,"KEGG",sep="/"))
write.csv(kegg, file = "KEGG_enrichment_stat.csv", row.names =T,quote = F)
#KEGG富集结果气泡图
pdf(file = "kegg_dotplot.pdf",width=24, height=18)
dotplot(kegg,title="Enrichment KEGG_dot",x = "GeneRatio")
dev.off()

#提取FC的值，在map上进行颜色标注
map_ids = as.matrix(degs['logFC'])

row.names(map_ids)<-degs$`Gene ID`  #行名ENTREZID

# 绘制富集的pathway,针对结果中的所有pathway
for (pathway_id in kegg$ID){
	map = pathview(gene.data  = map_ids,
			pathway.id = pathway_id,
			species    = "hsa", kegg.native = TRUE)
}

###########################################GSEA富集分析#############################################################################3
#读取基因功能分类数据集：
#更多功能富集集下载：https://software.broadinstitute.org/gsea/downloads.jsp#msigdb

#读取文件中的GeneID (ENTREZID) 
all_deg_file="../../2.deg/alldegResult.csv2"
degs = read.csv2(all_deg_file,row.names = 1,header = T,check.names = F)

#对基因按照差异倍数从大到小排序
genelist<-data.frame(Entrez.ID=degs$`Gene ID`,logFC=degs$logFC)
genelist<-genelist[order(genelist$logFC,decreasing = T),]  
genelist
setwd(paste(workdir,"GSEA",sep="/"))	

#读入基因分类数据库
gmtfile <- "c2.cp.kegg.v7.0.entrez.gmt"  #下载文件放在工作目录workdir
c2 <- read.gmt(gmtfile)
head(c2)

#普通的超几何富集分析(可选分析)
enrich <- enricher(genelist$Entrez.ID, TERM2GENE=c2)

#GSEA富集分析
glist<-genelist$logFC
names(glist)<-genelist$Entrez.ID
glist <- sort(glist,decreasing = T)
glist

gsea <- GSEA(glist, TERM2GENE=c2, verbose=FALSE,pvalueCutoff = 0.05)

head(gsea)



#富集结果输出
write.csv(gsea, file = "gsea_enrichment_stat.csv", row.names =T,quote = F)

for(id in gsea$ID){
	#p<-gseaplot(gsea, geneSetID = id,title = id,color="#DAB546", color.line='firebrick',color.vline="steelblue")
	p<-gseaplot2(gsea, geneSetID = id,title = id,color="#DAB546")
	pdf(file=paste(id,".pdf",sep=""),width = 10,height = 10)
	print(p)
	dev.off()
	png(filename =paste(id,".png",sep=""),width = 2000,height = 2000,res=300)
	print(p)
	dev.off()
}


