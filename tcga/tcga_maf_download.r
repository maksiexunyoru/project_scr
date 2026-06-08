#!/usr/bin/Rscript
############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2022.08.22
#version 1.1  #更新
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
parser <- ArgumentParser(description='TCGA 基因表达数据下载及临床数据下载与整理，详细帮助见:https://www.omicsclass.com/article/1485')

parser$add_argument( "-p", "--project", type="character",required=T,
                     help="input  project ID of TCGA,  for  example TCGA-STAD,more project ID:https://www.omicsclass.com/article/1061 [required]",
                     metavar="project")
# parser$add_argument( "-P", "--pipelines", type="character",required=F,default="mutect2",
#                      help="Four separate variant calling pipelines are implemented for GDC data harmonization. Options: muse, varscan2, somaticsniper, mutect2. For more information: https://gdc-docs.nci.nih.gov/Data/Bioinformatics_Pipelines/DNA_Seq_Variant_Calling_Pipeline/ [default %(default)s]",
#                      metavar="pipelines")
parser$add_argument( "--clinical", action='store_true',
                     help="if set download clinical  data [optional, default:  %(default)s]")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument( "-H", "--height", type="double", default=7,
                     help="the height of pic   inches  [default  %(default)s]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double", default=10,
                    help="the width of pic   inches [default  %(default)s]",
                    metavar="width")
opt <- parser$parse_args()

if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}



###############################################################################################
##########加载需要的包 ，包不存在就安装
#############################################################
package_list <- c("TCGAbiolinks","tidyverse","maftools")

for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    BiocManager::install(p)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

########################################################################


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



############################################################################

#project<-gsub("TCGA-","",opt$project)
#muse, varscan2, somaticsniper, mutect
query <- GDCquery(
  project = opt$project, 
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  access = "open"
)
GDCdownload(query = query,directory = opt$project,files.per.chunk=opt$files.per.chunk, method='api')
# 保存整理下载数据结果
maf.data <- GDCprepare(query = query, 
                       save = TRUE, 
                       directory =  opt$project,
                       save.filename = paste0(opt$outdir,"/",opt$project,"_maf.rda"))

#save(maf,file=paste0(opt$outdir,"/",opt$project,".maf.rda"))
write.table(data.frame(maf.data,check.names = F), file = paste0(opt$outdir,"/",opt$project,'_maf.tsv'), sep="\t",row.names =F, quote = F)




######################################################################
# maftools plot
#######################################################################
#Hugo_Symbol, Chromosome, Start_Position, End_Position, Reference_Allele, Tumor_Seq_Allele2, Variant_Classification, Variant_Type and Tumor_Sample_Barcode

selcol=c("Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Reference_Allele", "Tumor_Seq_Allele2", "Variant_Classification", "Variant_Type" , "Tumor_Sample_Barcode")
maftools_df=maf.data[,selcol]


#Toreducethefalse-positiverates,weonlyretainednon-silentmuta-tionssuchasMissense_Mutation,Nonsense_Mutation,Nonstop_Mutation,Frame_Shift_Del,Frame_Shift_Ins,In_Frame_DelandIn_Frame_Ins  https://doi.org/10.1093/bib/bbac291


write.table(data.frame(maftools_df,check.names = F), file = paste0(opt$outdir,"/",opt$project,'_maftools_df.maf'), sep="\t",row.names =F, quote = F)


maf = read.maf(maf =paste0(opt$outdir,"/",opt$project,'_maftools_df.maf') )




#Shows sample summry.
#getSampleSummary(maf)
#Shows gene summary.
#getGeneSummary(maf)
#shows clinical data associated with samples
#getClinicalData(maf)
#Shows all fields in MAF
#getFields(maf)
#Writes maf summary to an output file with basename laml.
#write.mafSummary(maf = maf, basename = paste0(opt$outdir,"/",opt$project,".maf"))


pdf(paste0(opt$outdir,"/",opt$project,".maf_tmb.pdf"),w=8,h=8)

maf.tmd = tmb(maf = maf,
            captureSize = 50,
            logScale = TRUE)

maf.tmd<-as.data.frame(maf.tmd)
head(maf.tmd)
dev.off()

a<-t(as.data.frame(strsplit(as.character(maf.tmd$Tumor_Sample_Barcode),"-")))
patientID<-paste0(a[,1],"-",a[,2],"-",a[,3])



write.table(data.frame(maf.tmd,patient=patientID),file=paste0(opt$outdir,"/",opt$project,".tmb.tsv"),sep="\t",quote = F,row.names = F)

pdf(paste0(opt$outdir,"/",opt$project,".maf_plot.pdf"),w=opt$width,h=opt$height)

plotmafSummary(maf = maf, rmOutlier = TRUE, addStat = 'median', dashboard = TRUE,titvRaw = FALSE)
oncoplot(maf = maf, top = 10)
titv = titv(maf = maf, plot = FALSE, useSyn = TRUE)
#plot titv summary
plotTiTv(res = titv)
dev.off()


