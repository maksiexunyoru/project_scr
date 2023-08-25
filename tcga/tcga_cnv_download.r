#!/usr/bin/Rscript
############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2022.08.22
#version 1.0  
#学习R课程：
#R 语言入门与基础绘图：
# https://zzw.h5.xeknow.com/s/2G8tHr
#R 语言绘图ggplot2等等：
# https://zzw.h5.xeknow.com/s/26edpc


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
parser <- ArgumentParser(description='TCGA 基因表达数据下载及临床数据下载与整理，详细帮助见:')

parser$add_argument( "-p", "--project", type="character",required=T,
                     help="input  project ID of TCGA,  for  example TCGA-STAD,more project ID:https://www.omicsclass.com/article/1061 [required]",
                     metavar="project")

parser$add_argument( "-t", "--data.type", type="character",required=F,default="Gene Level Copy Number",
                     help="input  data.type : \"Gene Level Copy Number\" ,\"Gene Level Copy Number Scores\", \"Masked Copy Number Segment\",\"Allele-specific Copy Number Segment\"  or \"Copy Number Segment\"    [optional, default:  %(default)s]",
                     metavar="data.type")
parser$add_argument( "-f", "--files.per.chunk", type="integer",required=F,default=10,
                     help="This will make the API method only download n (files.per.chunk) files at a time. This may reduce the download problems when the data size is too large [default 10]",
                     metavar="files.per.chunk")
parser$add_argument("-m", "--more.sample.info", action='store_true',
                    help="keep more sample info  [optional, default:  %(default)s]")
parser$add_argument( "--clinical", action='store_true',
                    help="if set download clinical  data [optional, default:  %(default)s]")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default  %(default)s]",
                     metavar="outdir")

opt <- parser$parse_args()

if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}







###############################################################################################
##########加载需要的包 ，包不存在就安装
#############################################################
package_list <- c("SummarizedExperiment","TCGAbiolinks")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}



######################################################
ensemblToName<-function(expr,gene.info){
  expr=as.data.frame(expr)
  #顺序保持一致
  gene.info<-as.data.frame(gene.info)
  row.names(gene.info)<-gene.info$gene_id
  gene.info<-gene.info[rownames(expr),]
  
  sample.id=colnames(expr)
  #添加gene name列  相同基因随机选取
  gene_name_rmdup=!duplicated(gene.info$gene_name)
  
  #用dplyr包，相同的 gene_name 求平均  
  
  #expr %>% group_by(gene_name) %>% summarise(across(everything(), list(sum)))->expr.res
  
  #expr.res<-as.data.frame(expr.res)
  
  expr.res=expr[gene_name_rmdup,]
  gene.info=gene.info[gene_name_rmdup,]
  rownames(expr.res)<-gene.info$gene_name
  
  expr.res
  
}

#######################################################################
#clinical  临床数据下载 及注意事项笔记： https://www.omicsclass.com/article/1125
#######################################################################
if(opt$clinical){
  # 查询可以下载的数据,详情可参考：
  clinical <- GDCquery_clinic(project = opt$project, type = "clinical")
  dim(clinical)
  ###########################################
  #根据临床信息，筛选一下样品
  ##########################################
  
  # 临床数据输出表格
  write.table(clinical, file = paste0(opt$outdir,"/",opt$project,'_clinical_index.tsv'), sep="\t",row.names =F,quote = F)
  
  ################################原始XML文件 最全的临床数据########################
  query <- GDCquery(project = opt$project,
                    data.category = "Clinical",
                    file.type = "xml")
  GDCdownload(query,directory = opt$project,files.per.chunk=opt$files.per.chunk, method='api')
  
  ##整理所有的数据并保存
  clinical.info<-c("drug","follow_up","radiation","patient","stage_event","new_tumor_event","admin")
  for(i in clinical.info){
    clinical <- GDCprepare_clinic(query, clinical.info = i,directory = opt$project)
    write.table(clinical, file = paste0(opt$outdir,"/",opt$project,'_clinical_xml_',i,'.tsv'), sep="\t", row.names =F,quote = F)
  }

}
## 2.3 下载CNV数据

##############################下载HTSeq - Counts标准化表达数据#######################
# 查询可以下载的数据,详情可参考：https://www.omicsclass.com/article/1060

# opt=list()
# opt$project="TCGA-LUAD"  #TCGA-LUSC
# opt$files.per.chunk=10
# opt$outdir="./"


#Masked Copy Number Segment, 此表是在上面数据上过滤掉了一些与生殖和性染色体相关的数据。
#Copy Number Segmentation， 得到一个基因区间和此区间的拷贝数的表，共6列。最后一列Segment_Mean值就是 log2(copy_number/ 2), 正常来说人是二倍体生物则此value值为0，如果拷贝数小于2（删除）则小于0，拷贝数大于2（扩增）则大于0.



query <- GDCquery(project = opt$project,
                  data.category = "Copy Number Variation",  
                  data.type = opt$data.type,   #  Gene Level Copy Number , Masked Copy Number Segment,Copy Number Segment	
                  #workflow.type = "STAR - Counts",  # 数据已经合并 可以直接提取
                  #sample.type = sample_type,
                  legacy = FALSE)
#query是一个list对象，可查看里面的数据，例如查看该癌症总样品数量：query$results[[1]]$cases
#也可以通过getResults函数获得
files <- getResults(query,cols=c("cases"))
cat("Total files to download:", length(files),"\n")

# TP 样本数量   肿瘤样本
dataSmTP <- TCGAquery_SampleTypes(barcode = files, typesample = "TP")
cat("Total TP samples to down:", length(dataSmTP),"\n")

# NT 样本数量   正常组织样本
dataSmNT <- TCGAquery_SampleTypes(barcode = files,typesample = "NT")
cat("Total NT samples to down:", length(dataSmNT),"\n")

# 下载数据, 数据比较大，耐心等待
GDCdownload(query = query,directory = opt$project,files.per.chunk=opt$files.per.chunk, method='api')
# 保存整理下载数据结果
cnv.data <- GDCprepare(query = query, 
                        save = TRUE, 
                        directory =  opt$project,
                        save.filename = paste0(opt$outdir,"/",opt$project,"_cnv.rda"))




if(opt$data.type=="Gene Level Copy Number"){
  # 样本信息 提取  
  sample.info.list=colData(cnv.data)@listData
  sample.info=NULL
  if(opt$more.sample.info){
    rmcol<-c("treatments","primary_site","disease_type")
    sample.info<-as.data.frame(sample.info.list[!names(sample.info.list)%in%rmcol])
  }else{
    sample.info=as.data.frame(sample.info.list[1:10])
  }
  
  write.table(sample.info, file = paste0(opt$outdir,"/",opt$project,'_sample_info.tsv'),sep="\t", row.names =F, quote = F)
  
  
  
  
  # 基因信息提取  基因在基因组位置，name信息等
  cnv.info=as.data.frame(rowRanges(cnv.data))
  
  write.table(cnv.info, file = paste0(opt$outdir,"/",opt$project,'_gene_info.tsv'), sep="\t", row.names =F, quote = F)
  
  # 表达量提取
  #copy_number min_copy_number max_copy_number
  data_cnv <- assay(cnv.data,i = "copy_number")
  
  data_cnv<-ensemblToName(data_cnv,cnv.info)
  write.table(data.frame(ID=rownames(data_cnv),data_cnv,check.names = F), file = paste0(opt$outdir,"/",opt$project,'.gene_copy_number.tsv'), sep="\t",row.names =F, quote = F)
  
  # 表达量提取
#  data_cnv_min_copy_number <- assay(cnv.data,i = "min_copy_number")
#  data_cnv_min_copy_number<-ensemblToName(data_cnv_min_copy_number,cnv.info)
#  write.table(data.frame(ID=rownames(data_cnv_min_copy_number),data_cnv_min_copy_number,check.names = F), file = paste0(opt$outdir,"/",opt$project,'.gene_min_copy_number.tsv'), sep="\t",row.names =F, quote = F)	
  # 表达量提取
#  data_cnv_max_copy_number <- assay(cnv.data,i = "max_copy_number")
#  data_cnv_max_copy_number<-ensemblToName(data_cnv_max_copy_number,cnv.info)
#  write.table(data.frame(ID=rownames(data_cnv_max_copy_number),data_cnv_max_copy_number,check.names = F), file = paste0(opt$outdir,"/",opt$project,'.gene_max_copy_number.tsv'), sep="\t",row.names =F, quote = F)
  
#in some occasions, one gene may overlap with more than one segment. In this case, min_copy_number is the minimum value of all segments it overlaps, max_copy_number is the maximum value of all segments it overlaps, and copy_number is calculated as the weighted (on length of overlapped regions) median of copy number values from all overlapped segments. When there is a tie (very rare), the smaller number is used. If a gene overlaps with only one segment, copy_number = min_copy_number = max_copy_number. If a gene overlaps with no segments, the gene gets empty value "" in copy_number, min_copy_number and max_copy_number.  


}else{
  cnv.data=cnv.data[,c("Sample","Chromosome"     , "Start"   ,"End"     ,"Num_Probes"     , "Segment_Mean")]
  write.table(data.frame(cnv.data,check.names = F), file = paste0(opt$outdir,"/",opt$project,'_cnv.seg'), sep="\t",row.names =F, quote = F)
}

