#!/share/work/biosoft/R/R-v4.2.2/bin/Rscript

library("argparse")

############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2023.06.15
#version 1.2 #增加 保留指定的pathway
#学习R课程：
#R 语言入门与基础绘图：
# https://zzw.h5.xeknow.com/s/2G8tHr
#R 语言绘图ggplot等等：
# https://zzw.h5.xeknow.com/s/26edpc
###############################################################################################


parser <- ArgumentParser(description='stat emapper result and make OrgDB from emapper ')

parser$add_argument( "-i", "--emapper_anno", type="character",required=T, default=NULL,
                     help="input emapper_anno file [required]",
                     metavar="filepath")
parser$add_argument( "-f", "--proteins", type="character",required=T, default=NULL,
                     help="input proteins  [required]",
                     metavar="filepath")
parser$add_argument( "-e", "--exclude.Pathway_Class", type="character",required=F, default=NULL,nargs="+",
                     help="exclude kegg level1 class :https://www.genome.jp/kegg/pathway.html  [default  %(default)s]",
                     metavar="exclude.Pathway_Class")
parser$add_argument( "-E", "--exclude.Pathway_Subclass", type="character",required=F, default=NULL,nargs="+",
                     help="exclude kegg level2 class  :https://www.genome.jp/kegg/pathway.html  [default  %(default)s]",
                     metavar="exclude.Pathway_Subclass")
parser$add_argument( "-k", "--keep.Pathway", type="character",required=F, default=NULL,
                     help="keep kegg pathway ID  level3  file :https://www.genome.jp/kegg/pathway.html  [default  %(default)s]",
                     metavar="keep.Pathway_Subclass")
parser$add_argument( "-l", "--go.level", type="integer",required=F, default=3,
                     help="set go level for summary plot [default  %(default)s]",
                     metavar="go.level")
# parser$add_argument( "--pt.size ", type="double",required=F, default=0.7,
#                      help="Adjust point size for plotting [default  %(default)s]",
#                      metavar="pt.size")

parser$add_argument( "-H", "--height", type="double",required=F, default=5,
                     help="the height of pic,   inches  [default  %(default)s]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double",required=F, default=9,
                    help="the width of pic,   inches [default  %(default)s]",
                    metavar="width")

parser$add_argument( "-o", "--outdir", type="character",required=F, default=getwd(),
                     help="output file directory [default  %(default)s]",
                     metavar="path")
# parser$add_argument("-p", "--prefix", type="character",required=F, default="demo",
#                     help="out file name prefix [default  %(default)s]",
#                     metavar="prefix")

opt <- parser$parse_args()
#####################################################
# opt$emapper_anno="/share/nas1/wanghj/project/zx-20250117-120_metagenomics_15cattle/ann/3.annotation/eggnog/eggnog.emapper.annotations"   
# opt$proteins = "/share/nas1/wanghj/project/zx-20250117-120_metagenomics_15cattle/ann/2.assembly/de_redund/unigene_cds.fa"
# opt$outdir = "/share/nas3/wanghj/project/test/egg"

if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}
#######################################################
# set script dir
script_dir <- dirname(strsplit(commandArgs(trailingOnly = FALSE)[4],"=")[[1]][2])
# script_dir = "/share/work/wanghj/piplines/metagenomicsv1.0/scripts"

###############################################
# test input 
###############################################
# opt <- list()
# opt$emapper_anno <- 'example_data/emapper.annotations'
# opt$proteins <- 'example_data/pep.fasta'

library(tidyverse, quietly = TRUE)
library(formattable, quietly = TRUE)
library(AnnotationForge, quietly = TRUE)
library(seqinr, quietly = TRUE)
library(clusterProfiler, quietly = TRUE)

# Sys.setenv(TAR = "/bin/tar")  # 使用系统 tar
# Sys.setenv(R_COMPRESSION = "xz")  # 使用 xz 压缩

###############################################
# parse parameter 
###############################################


#emapper-2.1.9
emapper <- read_delim(opt$emapper_anno, 
                      "\t", escape_double = FALSE, col_names = T, 
                      comment = "##", trim_ws = TRUE) %>%
  dplyr::select(GID = `#query`, 
                COG = COG_category,
                Gene_Name = Description,
                Gene_Symbol = Preferred_name,
                GO = GOs,
                KO = KEGG_ko,
                Pathway = KEGG_Pathway
  )

#head(emapper)



#emapper-2.1.0-1
# emapper <- read_delim(argv$emapper_anno,
#                       "\t", escape_double = FALSE, col_names = FALSE,
#                       comment = "#", trim_ws = TRUE) %>%
#   dplyr::select(GID = X1,
#                 COG = X10,
#                 Gene_Name = X11,
#                 Gene_Symbol = X12,
#                 GO = X13,
#                 KO = X15,
#                 Pathway = X16
#   )

all_gene <- getName.list(read.fasta(file = opt$proteins, 
                                    seqtype = 'AA'))
###############################################
# Pathway statistics and plot 
###############################################
gene2pathway <- dplyr::select(emapper, GID, Pathway,KO) %>%
  separate_rows(Pathway, sep = ',', convert = F) %>%
  filter(str_detect(Pathway, 'ko'))%>%separate_rows(KO, sep = "[,:]")%>%filter(KO!="ko")

pathway2name=read.table(file = paste0(script_dir,"/pathway2name.tsv"),header = T,sep="\t",check.names = F,comment.char = "")
KO2pathway=read.table(file = paste0(script_dir,"/KO2pathway.tsv"),header = T,sep="\t",check.names = F,comment.char = "",quote = "")

KO2Desc=dplyr::select(KO2pathway,KO,Desc)%>%distinct() %>%
  na.omit()

gene2pathway <- gene2pathway %>%
  left_join(KO2Desc, by = "KO") %>%
  left_join(pathway2name, by = "Pathway")%>%
  dplyr::select(GID,KO, Desc,Pathway, Pathway_Name, Pathway_Class, Pathway_Subclass) %>%
  distinct() %>%
  na.omit()


#做动植物的建议去除一些不关心的通路分类
cat("start\n")
head(gene2pathway)
cat("end\n")
if(!is.null(opt$exclude.Pathway_Class)){
  gene2pathway<-gene2pathway%>%filter(!Pathway_Class %in% opt$exclude.Pathway_Class)
}
if(!is.null(opt$exclude.Pathway_Subclass)){
  gene2pathway<-gene2pathway%>%filter(!Pathway_Subclass %in% opt$exclude.Pathway_Subclass)
}

#2023.6.15  更新
if(!is.null(opt$keep.Pathway)){
  keep=read.table(opt$keep.Pathway,header = F,sep="\t",comment.char = "",check.names = F)
  gene2pathway<-gene2pathway%>%filter(Pathway %in% keep$V1)
}


#GSEA富集分析基因列表
gene2pathwaylist <- dplyr::select(gene2pathway, GID,Pathway,Pathway_Name) %>%arrange(Pathway) %>%distinct()
write.table(gene2pathwaylist, paste0(opt$outdir, "/kegg.gene2pathway.tsv"), sep = "\t", quote = F,row.names = F)

#数据输出
write.table(gene2pathway, file = paste0(opt$outdir,"/kegg_anno_result.tsv"), sep = "\t", quote = F, row.names = F)
pathway2gene=dplyr::select(gene2pathway,Pathway,GID,Pathway_Name, Pathway_Class, Pathway_Subclass)%>%distinct() %>%na.omit()
pathway2name=dplyr::select(gene2pathway,Pathway,Pathway_Name)%>%distinct() %>%na.omit()
write.table(arrange(pathway2gene,Pathway), file =paste0(opt$outdir, "/pathway2gene.tsv"), sep = "\t", quote = F, row.names = F)
write.table(pathway2name, file =paste0(opt$outdir, "/kegg.pathway2name.tsv"), sep = "\t", quote = F, row.names = F)


#统计绘图 kegg : 2023.6.15 Pathway_Subclass 统计，更新 为Pathway_Name 统计
pathway_anno = length(unique(gene2pathway$GID))

pathway_stat <- dplyr::select(gene2pathway, GID, Pathway_Class, Pathway_Name) %>% 
  distinct() %>% 
  group_by(Pathway_Class, Pathway_Name) %>%
  summarise(Count = n(), Percentage = percent(n()/pathway_anno))

pathway_stat<-group_by(pathway_stat,Pathway_Class)%>%top_n(n=5, wt=Count)  #选出每个KEGG分类前5个注释最多的Subclass展示

pathway_stat<-arrange(pathway_stat,Pathway_Class,Count)

#pathway_stat=pathway_stat[order(pathway_stat$Pathway_Class,pathway_stat$Count,decreasing = F),]

pathway_stat$Pathway_Name <- ordered(pathway_stat$Pathway_Name, levels = pathway_stat$Pathway_Name) 
pathway_stat$Pathway_Class=factor(pathway_stat$Pathway_Class,levels=rev(unique(pathway_stat$Pathway_Class)),ordered = T)

write.table(pathway_stat, file = paste0(opt$outdir,"/kegg_anno_stat.tsv"), sep = "\t", quote = F, row.names = F)

p <- ggplot(pathway_stat, aes(x = Pathway_Name, y = Count)) +
  geom_bar(aes(fill = Pathway_Class), stat = 'identity') +
  #geom_text(aes(label = Count), nudge_y = 0.1) +  #柱子上添加数字
  #scale_y_continuous(labels=percent) + 
  scale_y_continuous(expand = expansion(mult = c(0, .1)))+
  scale_fill_brewer(palette = "Set2")+
  labs(y = "Number of genes", x ="KEGG Pathway", fill = "Class") +
  coord_flip() +
  theme_bw()+ theme(  
    panel.grid=element_blank(), 
    axis.text.x=element_text(colour="black"),
    axis.text.y=element_text(colour="black"),
    panel.border=element_rect(colour = "black"))+
  theme(legend.key = element_blank(),legend.title = element_blank())

ggsave(paste0(opt$outdir,"/kegg.pathway.pdf"), p, width =opt$width, height = opt$height)
ggsave(paste0(opt$outdir,"/kegg.pathway.png"), p, width =opt$width, height = opt$height,dpi = 300)



###############################################
# make OrgDB 
###############################################
# gene name
gene_info <- dplyr::select(emapper,  GID, Gene_Name) %>%
  dplyr::filter(!is.na(Gene_Name)) %>%
  dplyr::filter(Gene_Name != '-') 
eggnog_anno = length(gene_info$GID)

# gene to gene ontology
gene2go <- dplyr::select(emapper, GID, GO) %>%
  separate_rows(GO, sep = ',', convert = F) %>%
  filter(!is.na(GO)) %>%
  filter(str_detect(GO, '^GO')) %>%
  mutate(EVIDENCE = 'eggNOG') 


go2name=read.table(file =paste0(script_dir, "/go2name.tsv"),header = T,sep="\t",check.names = F,comment.char = "",quote = "")

gene2go.ann=gene2go%>%left_join(go2name,by="GO")%>%select(-EVIDENCE)
write.table(gene2go.ann, paste0(opt$outdir,"/go.go_anno_result.tsv"), sep = "\t", quote = F,row.names = F)


if(dir.exists(paste0(opt$outdir,'./org.My.eg.db'))){
  unlink(paste0(opt$outdir,'/org.My.eg.db'),recursive =TRUE)
}
# make org package
head(gene2go)
head(gene_info)
gene_info$SYMBOL=gene_info$GID

makeOrgPackage(gene_info=gene_info,
               go=gene2go,
               maintainer='huangls <huangls@biomics.com.cn>',
               author='huangls',
               outputDir=opt$outdir,
               tax_id=0000,
               #unlink=TRUE,
               genus='M',
               species='y',
               goTable="go",
               version="1.0")

# build package
print("pkgbuild")

# pkgbuild::build(paste0(opt$outdir,'/org.My.eg.db'), dest_path = opt$outdir)

# install package  
dir.create(paste0(opt$outdir,'/GO_orgdb'), recursive = T)
install.packages(paste0(opt$outdir,'/org.My.eg.db'),
                 repos = NULL, #从本地安装
                 type = "source",
                 lib = paste0(opt$outdir,'/GO_orgdb')) # 安装文件夹
library(org.My.eg.db, lib = paste0(opt$outdir,'/GO_orgdb'))

# file.remove(paste0(opt$outdir,'/org.My.eg.db_1.0.tar.gz'))
unlink(paste0(opt$outdir,'/org.My.eg.db'),recursive =TRUE)
###############################################
# GO statistics and plot  2023.6.15 修改为 可以设置
###############################################


go_anno = length(unique(gene2go$GID))

go_bp_name=subset(gene2go.ann,CLASS=="biological_process")
go_bp <- clusterProfiler::groupGO(gene     = unique(go_bp_name$GID),
                                  OrgDb    = org.My.eg.db,
                                  keyType  = "GID",
                                  ont      = "BP",
                                  level    = opt$go.level,
                                  readable = FALSE)

go_bp <- as.data.frame(go_bp)
go_bp$GO_Class <- "Biological Process"

go_cc_name=subset(gene2go.ann,CLASS=="cellular_component")
go_cc <- clusterProfiler::groupGO(gene     = unique(go_cc_name$GID),
                                  OrgDb    = org.My.eg.db,
                                  keyType  = "GID",
                                  ont      = "CC",
                                  level    = opt$go.level,
                                  readable = FALSE)

go_cc <- as.data.frame(go_cc)
go_cc$GO_Class <- "Cellular Component"

go_mf_name=subset(gene2go.ann,CLASS=="molecular_function")
go_mf <- clusterProfiler::groupGO(gene     = unique(go_mf_name$GID),
                                  OrgDb    = org.My.eg.db,
                                  keyType  = "GID",
                                  ont      = "MF",
                                  level    = opt$go.level,
                                  readable = FALSE)
go_mf <- as.data.frame(go_mf)
go_mf$GO_Class <- "Molecular Function"



go_all <- rbind(go_bp, go_cc, go_mf)
go_all=subset(go_all,Count>0)
write.table(go_all,paste0(opt$outdir, "/go.stat_level",opt$go.level,".txt"), sep = "\t", quote = F,row.names = F)
# #GO与基因的对应表
# go2gene <- dplyr::select(go_all, ID,geneID,GO_Class) %>%
#   separate_rows(geneID, sep = '/', convert = F)
# write.table(go2gene, paste0(opt$outdir, "/go2gene.level",opt$go.level,".tsv"), sep = "\t", quote = F,row.names = F)
# 
# #GSEA富集分析基因列表
# gene2golist <- dplyr::select(go_all, geneID,ID,Description) %>%
#   separate_rows(geneID, sep = '/', convert = F)
# write.table(gene2golist, paste0(opt$outdir, "/gene2go.level",opt$go.level,".tsv"), sep = "\t", quote = F,row.names = F)

########绘图输出########################

go_all<-group_by(go_all,GO_Class)%>%top_n(n=5, wt=Count)  #选出每个GO分类前5个注释最多的GO term展示
go_all$GO_Class <- factor(go_all$GO_Class, ordered=T,levels = c("Cellular Component","Biological Process","Molecular Function")) 
go_all=go_all[order(go_all$GO_Class,go_all$Count,decreasing =c( T,F)),]
go_all$Description <- ordered(go_all$Description, levels=go_all$Description) 

p <- ggplot(go_all) + 
  geom_bar(aes(x = Description, 
               y = Count,
               fill = GO_Class),
           stat = "identity") + 
  scale_y_continuous(expand = expansion(mult = c(0, .1)))+
  #facet_wrap(~GO_Class, scales = "free_x") + 
  coord_flip() +
  labs(title = "GO function classification", y = "Number of genes") +
  scale_x_discrete(labels=function(x) str_wrap(x, width=45))+  #防止GO 描述字符太多显示不下，做换行
  scale_fill_brewer(palette = "Set2")+
  theme_bw()+ theme(  
    panel.grid=element_blank(), 
    axis.text.x=element_text(colour="black"),
    axis.text.y=element_text(colour="black"),
    panel.border=element_rect(colour = "black"))+
    theme(legend.key = element_blank(),legend.title = element_blank())


ggsave(paste0(opt$outdir,"/go_level",opt$go.level,".pdf"), p, width = opt$width*0.75, height = opt$height*1.2)
ggsave(paste0(opt$outdir,"/go_level",opt$go.level,".png"), p, width = opt$width*0.75, height = opt$height*1.2,dpi = 300)



###############################################
# COG statistics and plot 
###############################################  
cog_funclass <- read_delim(paste(script_dir, "cog_class.tsv", sep = "/"), 
                           "\t", escape_double = FALSE, trim_ws = TRUE)

insert_comma <- function(x){
  str_c(x, sep = '', collapse = ',')
}

gene2cog <- dplyr::select(emapper, GID, COG) %>%
  filter(!is.na(COG)) %>%
  filter(COG != '-') %>%
  mutate(COG = sapply(str_split(COG, ''), insert_comma)) %>%
  separate_rows(COG, sep = ',', convert = F) %>%
  left_join(cog_funclass, by = c('COG' = 'COG'))

cog_anno = length(unique(gene2cog$GID))

write.table(gene2cog, file = paste0(opt$outdir,"/cog.anno_result.tsv"), sep = "\t", quote = F, row.names = F)

# table(gene2cog$COG)

#图片显示顺序
gene2cog=gene2cog[order(gene2cog$COG),]
gene2cog$COG_Name=factor(gene2cog$COG_Name,levels = unique(gene2cog$COG_Name),ordered = T)

#table(gene2cog$COG)

p <- ggplot(data = gene2cog) + 
  geom_bar(aes(x = COG, 
               fill = COG_Name)) +scale_fill_hue()+
  scale_y_continuous(expand = expansion(mult = c(0, .1)))+
  labs(title = "COG Function Classification ", 
       x = "",
       y = "Number of genes") +
  theme_bw() +
  theme( panel.grid=element_blank(), 
         axis.text.x=element_text(colour="black"),
         axis.text.y=element_text(colour="black"),
         panel.border=element_rect(colour = "black"),
         legend.key = element_blank(),legend.title = element_blank(),
        plot.title = element_text(hjust = 0.5),
        #legend.title = element_blank(),
        legend.key.size=unit(1,"line"),
        legend.text = element_text(size = 7.5)) +
  guides(fill=guide_legend(ncol=1))

ggsave(paste0(opt$outdir,"/cog.pdf"), p, width = opt$width, height = opt$height)
ggsave(paste0(opt$outdir,"/cog.png"), p, width = opt$width, height = opt$height,dpi = 300)
###############################################
# number and percentage 
###############################################  
total_gene = length(all_gene)
anno_stat <- tibble(
  database = c("eggNOG", "GO", "COG/KOG", "KEGG Pathway"),
  number = comma(c(eggnog_anno, go_anno, cog_anno, pathway_anno), digits = 0),
  percentage = percent(c(eggnog_anno, go_anno, cog_anno, pathway_anno)/total_gene)
)

write.table(anno_stat, paste0(opt$outdir,"/eggNOG_anno_stat.tsv"), quote = F, row.names = F, sep = "\t")
