#!/path/to/Rscript

#加载R包
library(ggplot2)
library("argparse")

#创建一个 ArgumentParser 对象
parser <- ArgumentParser(description='GO rich analysis')
parser$add_argument("-i", "--data", type="character",required=T,
                    help="input data  file  path[required]")
parser$add_argument("-o", "--outdir", type="character", default=getwd(),
                    help="output file directory [default cwd]")
parser$add_argument("-n", "--name", type="character",help="cl name less")
parser$add_argument( "-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default 5]",
                     metavar="number")
parser$add_argument("-W", "--width", type="double", default=6,
                    help="the width of pic   inches [default 10]",
                    metavar="number")
parser$add_argument("-X", "--xlab", type="character", required=F,default="Description",
					help="the x axis lab [default Chromosome]",
					metavar="label")
parser$add_argument("-Y", "--ylab", type="character", required=F,default="-log10(Pvalue)",
					help="the y axis lab [default -log10P(observed)]",
					metavar="label")	
parser$add_argument("-T", "--title", type="character",required=F, default="",
					help="the main title",
					metavar="title")
opt <- parser$parse_args()

#导入GO富集数据文件
GO<- read.table(opt$data, sep="\t", check.names = F, header = T, comment.char = "")

#出现显著性非常小（0) 不便进行对数转换 可以赋一个最小的值进行处理
minPvalue <- 1e-15
GO[GO$Pvalue==0,"Pvalue"] <- minPvalue

#GO数据一级分类聚集：针对Term_type进行二次排序
#查看GO$Term_type顺序
GO <- GO[order(GO$Term_type, decreasing = F),]

#防止x 默认字母顺序  按照排序后的结果建立有序因子
#根据看图习惯 进行x,y互换，x轴垂直，靠近0坐标的柱子要求是最短的 levels = rev(GO$Description)
GO$Description <- factor(GO$Description, levels = rev(GO$Description), ordered =T)

###4画图GO.bar
#x轴对应具体名称  y轴对应显著性大小， 并进行坐标轴翻转,通过fill填充颜色映射变量区分Term_type
P_enrichBar <- ggplot(GO, aes(x = Description, y = -log10(Pvalue), fill = Term_type))+
  geom_bar(stat="identity",width = 0.8)+
  coord_flip()

###添加text标注 显示差异基因数量
#位置调整vjust hjust
P_enrichBar <- P_enrichBar +
  geom_text(aes(label=as.character(Gene_number)),position = "stack",vjust=0, hjust = 0, size = 3)

####设置坐标轴标签、图片标题、图例标题、主题等
P_enrichBar <- P_enrichBar +
  labs(x = opt$xlab, y = opt$ylab, titile = opt$title,fill="") +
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
    plot.background = element_rect(fill = "transparent",colour = "black")
  )
####图片显示比例不美观 可以通过调整保存长宽控制，或者在主题部分反复调整各标签大小值
png(file=paste0(opt$outdir,"/",opt$name,".GO.bar.png"), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(P_enrichBar)
dev.off()
pdf(file=paste0(opt$outdir,"/",opt$name,".GO.bar.pdf"), height=opt$height, width=opt$width)
print(P_enrichBar)
dev.off()