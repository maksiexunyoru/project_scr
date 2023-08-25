#!/path/to/Rscript

#加载R包
library(ggplot2)
library("argparse")
#创建一个 ArgumentParser 对象
parser <- ArgumentParser(description='KEGG and GO rich analysis')
parser$add_argument("-i1", "--data1", type="character",required=T,
                    help="input data  file  path[required]")
parser$add_argument("-i2", "--data2", type="character",required=T,
                    help="input data  file  path[required]")
parser$add_argument("-o", "--outdir", type="character", default=getwd(),
                    help="output file directory [default cwd]")
parser$add_argument("-n", "--name", type="character",help="cl name less")
opt <- parser$parse_args()

#导入KEGG和GO富集数据文件
KEGG<- read.table(opt$data1, sep="\t", check.names = F, header = T, comment.char = "")
GO<- read.table(opt$data2, sep="\t", check.names = F, header = T, comment.char = "")

#出现显著性非常小（0) 不便进行对数转换 可以赋一个最小的值进行处理
minPvalue <- 1e-15
KEGG[KEGG$Pvalue==0,"Pvalue"] <- minPvalue
GO[GO$Pvalue==0,"Pvalue"] <- minPvalue

#GO数据一级分类聚集：针对Term_type进行二次排序
#查看GO$Term_type顺序
GO <- GO[order(GO$Term_type, decreasing = F),]

#防止x 默认字母顺序  按照排序后的结果建立有序因子
#根据看图习惯 进行x,y互换，x轴垂直，靠近0坐标的柱子要求是最短的 levels = rev(GO$Description)
GO$Description <- factor(GO$Description, levels = rev(GO$Description), ordered =T)

###画图
##1画图KEGGBubble
#x轴通路名称 y轴富集因子 颜色富集显著性 大小基因数量
P_dotplot <- ggplot(KEGG,aes(x = Kegg_pathway, y = Rich_Factor))+
  geom_point(aes(color = -log10(Pvalue), size = DEGs), alpha = 0.8)

#进行x轴和y轴 翻转coord_flip() x,y互换
P_dotplot <- P_dotplot + coord_flip()

#颜色调整scale_color_gradient()
P_dotplot <- P_dotplot + scale_color_gradient(low = "green", high = "red")

###坐标轴、图片标题、图例等标签文字
P_dotplot <- P_dotplot + 
  labs(x = "", y = "Rich factor", title = "", color = "-log10(Pvaule)", size = "DEGs Num")

###主题调整 、或者使用默认主题
P_dotplot<-P_dotplot + theme_bw()

###点大小 size映射变量后 显示大小范围控制
P_dotplot<-P_dotplot + scale_size_continuous(range=c(0,4))
ggsave(P_dotplot,path=opt$outdir,file=paste(opt$name,".KEGG.Bubble.pdf",sep=""),width = 10,height = 9)
ggsave(P_dotplot,path=opt$outdir,file=paste(opt$name,".KEGG.Bubble.png",sep=""),width = 10,height = 9)
#print (ggsave(P_dotplot,path=opt$outdir,file=paste(opt$name,".KEGG.Bubble.png",sep=""),width = 20,height = 9))
#dev.off()
####2画图kegg.bar
#x轴对应具体名称  y轴对应显著性大小， 并进行坐标轴翻转
P_enrichBar <- ggplot(KEGG, aes(x =Kegg_pathway, y = -log10(Pvalue)))+
  geom_bar(stat="identity",width = 0.8,fill="blue")+
  coord_flip()

###添加text标注 显示差异基因数量 
#位置调整vjust hjust
P_enrichBar <- P_enrichBar + 
  geom_text(aes(label=as.character(DEGs)),position = "stack",vjust=0, hjust = 0, size = 3)

###设置坐标轴标签、图片标题、图例标题、主题等
xlab=""
ylab="-log10(Pvalue)"
fill=""
title=""

P_enrichBar <- P_enrichBar + 
  labs(x = xlab, y = ylab, titile = title) +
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

###图片显示比例不美观 可以通过调整保存长宽控制，或者在主题部分反复调整各标签大小值
ggsave(P_enrichBar, path=opt$outdir,filename = paste(opt$name,".KEGG.Bar.pdf",sep=""),width = 18,height = 9)
ggsave(P_enrichBar, path=opt$outdir,filename = paste(opt$name,".KEGG.Bar.png",sep=""),width = 18,height = 9)
###3画图GO.bubble
#x轴通路名称 y轴富集因子 颜色富集显著性 大小基因数量
P_dotplot <- ggplot(GO,aes(x = Description, y = Rich_factor),fill = Term_type)+
  geom_point(aes(color = -log10(Pvalue), size = DEGs), alpha = 0.8)

#进行x轴和y轴 翻转coord_flip() x,y互换
P_dotplot <- P_dotplot + coord_flip()

#颜色调整scale_color_gradient()
P_dotplot <- P_dotplot + scale_color_gradient(low = "green", high = "red")

###坐标轴、图片标题、图例等标签文字
P_dotplot <- P_dotplot + 
  labs(x = "", y = "Rich factor", title = "", color = "-log10(Pvaule)", fill="",size = "DEGs Num")

###主题调整 、或者使用默认主题
P_dotplot<-P_dotplot + theme_bw()
#P_dotplot + theme_dark()

###点大小 size映射变量后 显示大小范围控制
P_dotplot<-P_dotplot + scale_size_continuous(range=c(4,10))
ggsave(P_dotplot,path=opt$outdir, filename = paste(opt$name,".GO.Bubble.pdf",sep=""),width = 20,height = 9)
ggsave(P_dotplot,path=opt$outdir, filename = paste(opt$name,".GO.Bubble.png",sep=""),width = 20,height = 9)
###4画图GO.bar
#x轴对应具体名称  y轴对应显著性大小， 并进行坐标轴翻转,通过fill填充颜色映射变量区分Term_type
P_enrichBar <- ggplot(GO, aes(x = Description, y = -log10(Pvalue), fill = Term_type))+
  geom_bar(stat="identity",width = 0.8)+
  coord_flip()

###添加text标注 显示差异基因数量 
#位置调整vjust hjust
P_enrichBar <- P_enrichBar + 
  geom_text(aes(label=as.character(DEGs)),position = "stack",vjust=0, hjust = 0, size = 3)

###设置坐标轴标签、图片标题、图例标题、主题等
xlab=""
ylab="-log10(Pvalue)"
fill=""
title=""

P_enrichBar <- P_enrichBar + 
  labs(x = xlab, y = ylab, titile = title, fill = fill) +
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
###图片显示比例不美观 可以通过调整保存长宽控制，或者在主题部分反复调整各标签大小值
ggsave(P_enrichBar, path=opt$outdir,filename = paste(opt$name,".GO.Bar.pdf",sep=""),width = 20,height = 9)
ggsave(P_enrichBar, path=opt$outdir,filename = paste(opt$name,".GO.Bar.png",sep=""),width = 20,height = 9)
