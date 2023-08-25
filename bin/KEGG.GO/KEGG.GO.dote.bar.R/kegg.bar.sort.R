#!/path/to/Rscript

#加载R包
library(ggplot2)
library("argparse")

#创建一个 ArgumentParser 对象
parser <- ArgumentParser(description='KEGG rich bar analysis')
parser$add_argument("-i", "--data", type="character",required=T,
                    help="input data  file  path[required]")
parser$add_argument("-o", "--outdir", type="character", default=getwd(),
                    help="output file directory [default cwd]")
parser$add_argument("-n", "--name", type="character",help="cl name less")
parser$add_argument("-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default 5]",
                     metavar="number")
parser$add_argument("-W", "--width", type="double", default=10,

                    help="the width of pic   inches [default 10]",
                    metavar="number")
#parser$add_argument("-X", "--xlab", type="character", required=F,default="KEGG pathway",
#					          help="the x axis lab [default Chromosome]",
#					          metavar="label")
parser$add_argument("-X", "--xlab", type="character", required=F,default="",
                                                 help="the x axis lab [default Chromosome]",
                                                 metavar="label")
parser$add_argument("-Y", "--ylab", type="character", required=F,default="Number of Genes",
                    help="the y axis lab [default -log10P(observed)]",
                    metavar="label")	
parser$add_argument("-T", "--title", type="character",required=F, default="The Most enriched Kegg Pathway",
			              help="the main title",
			              metavar="title")
opt <- parser$parse_args()

#导入KEGG富集数据文件
KEGG<- read.table(opt$data, sep="\t", check.names = F, header = T, comment.char = "")

####筛选富集结果之后排序，再取前20
#筛选出显著的结果 进行排序，注意此处是升序排序 一旦-log2(Pvalue) 处理后实则是降序
#enrich <- 0.01
KEGG <- KEGG[order(KEGG$number, decreasing =T ),]
#head(GO)

#如果数目多于20 取最显著的20
#if(nrow(GO)>=20){
#  GO <- GO[1:20,]
#}


#出现显著性非常小（0) 不便进行对数转换 可以赋一个最小的值进行处理
#minPvalue <- 1e-15
#KEGG[KEGG$Pvalue==0,"Pvalue"] <- minPvalue

#数据一级分类聚集：针对Term_type进行二次排序
#查看KEGG$Term_type顺序
KEGG<- KEGG[order(KEGG$A,decreasing = F),]
#KEGG<- KEGG[order(KEGG$number, decreasing = F),]

#防止x 默认字母顺序  按照排序后的结果建立有序因子
#根据看图习惯 进行x,y互换，x轴垂直，靠近0坐标的柱子要求是最短的 levels = rev(GO$Description)
KEGG$B <- factor(KEGG$B, levels = rev(KEGG$B), ordered =T)
#KEGG$number <- factor(KEGG$number,levels = rev(KEGG$number), ordered =T)




####画图kegg.bar
#x轴通路名称 y轴富集因子 颜色富集显著性 大小基因数量
P_enrichBar <- ggplot(KEGG, aes(x =B, y = number,fill=A))+
  geom_bar(stat="identity",width = 0.8)+
  coord_flip()

###添加text标注 显示差异基因数量
#位置调整vjust hjust
P_enrichBar <- P_enrichBar +
  geom_text(aes(label=as.character(number)),position = "stack",vjust=0, hjust =0, size = 2)

###设置坐标轴标签、图片标题、图例标题、主题等
P_enrichBar <- P_enrichBar +
  labs(x = opt$xlab, y = opt$ylab, title = opt$title) +
  theme(
    plot.title = element_text(size = 25,face = "bold", vjust = 0.5, hjust = 0.5),
    legend.title = element_blank(),
    legend.text = element_text(size = 10, face = "bold"),
    legend.position = 'right',
    legend.key.size = unit(0.5,'cm'),
    
    axis.text.x=element_text(size = 10,face = "bold", vjust = 0.5, hjust = 0.25),
    axis.text.y=element_text(size = 7,face = "bold", vjust = 0.25, hjust = 1),
    
    axis.title.x = element_text(size = 10,face = "bold", vjust = 0.5, hjust = 0.5),
    axis.title.y = element_text(size = 10,face = "bold", vjust = 0.5, hjust = 0.5),
    
    panel.background = element_rect(fill = "transparent",colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    plot.background = element_rect(fill = "transparent",colour = "white")
  )

#set some reasonable defaults for the options that are needed,
#but were not specified.
if( !file.exists(opt$outdir) ){
	if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
		stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
	}
}


###图片显示比例不美观 可以通过调整保存长宽控制，或者在主题部分反复调整各标签大小值
png(file=paste0(opt$outdir,"/",opt$name,".png"), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(P_enrichBar)
dev.off()
pdf(file=paste0(opt$outdir,"/",opt$name,".pdf"), height=opt$height, width=opt$width)
print(P_enrichBar)
dev.off()
