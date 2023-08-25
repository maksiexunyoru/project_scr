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
parser$add_argument("-Y", "--ylab", type="character", required=F,default="Rich factor",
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

###画图GO.bubble
#x轴通路名称 y轴富集因子 颜色富集显著性 大小基因数量
P_dotplot <- ggplot(GO,aes(x = Description, y = Rich_factor),fill = Term_type)+
  geom_point(aes(color = -log10(Pvalue), size = Gene_number), alpha = 0.8)

#进行x轴和y轴 翻转coord_flip() x,y互换
P_dotplot <- P_dotplot + coord_flip()

#颜色调整scale_color_gradient()
P_dotplot <- P_dotplot + scale_color_gradient(low = "green", high = "red")

###坐标轴、图片标题、图例等标签文字
P_dotplot <- P_dotplot +
  labs(x = opt$xlab, y = opt$ylab, title =opt$title, color = "-log10(Pvalue)", fill="",size = "Gene number")

###主题调整 、或者使用默认主题
P_dotplot <- P_dotplot + theme_bw()
#P_dotplot + theme_dark()

###点大小 size映射变量后 显示大小范围控制
P_dotplot <- P_dotplot + scale_size_continuous(range=c(0,4))
png(file=paste0(opt$outdir,"/",opt$name,".GO.dote.png"), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(P_dotplot)
dev.off()
pdf(file=paste0(opt$outdir,"/",opt$name,".GO.dote.pdf"), height=opt$height, width=opt$width)
print(P_dotplot)
dev.off()
