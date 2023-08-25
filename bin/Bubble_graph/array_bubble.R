#Rstudio
library(ggplot2)
library(ggExtra) #ggExtra 的核心函数是ggMarginal，主要目标是在ggplot2的散点图边缘加上直方图/密度图/箱型图。
library(igraph)	#https://www.jianshu.com/p/a40b7534155c 
#igraph 中所有布局算法都是 layout_*() 形式，每个布局算法都会返回一个 layout 实例，类似列表型的对象，包含了每个节点在图中的 x、y 坐标。
library(reshape2) #http://events.jianshu.io/p/f84fce2c4c6f
library(RColorBrewer)
library("ggsci")

workdir="D:/"
file="D:/pictures.txt"

pi<- read.table(file,sep="\t", check.names = F, header = T, comment.char = "")
df1<-reshape2::melt(pi)
df1$Lineage=factor(df1$Lineage,levels = c('Autographiviridae','Mitoviridae','Myoviridae','Partitiviridae','Peribunyaviridae','Phenuiviridae','Podoviridae','Siphoviridae','Studiervirinae','Virgaviridae','unclassified'))
p<-ggplot(df1,aes(x=Name,y=variable)) +
  geom_point(aes(color=Lineage,size=value))+
  theme_bw()+
  theme(axis.text.x =element_text(angle = -90,hjust = 0,vjust = 0.5),legend.title=element_text(size=8),
        legend.text=element_text(size=8))+
  labs(x="Taxonomic bins",y="Samples")+
  guides(color = guide_legend(override.aes = list(size = 2)),shape=guide_legend(override.aes=list(size=0.5)))+
#  scale_color_discrete(name="Taxonomic clade")+
  scale_size_continuous(name="Relative abundance")+
  theme(plot.margin=unit(rep(4,4),'cm'))+
  scale_color_manual(name="Taxonomic clade",values = c('Pink','MediumVioletRed','Purple','Blue','Green','#53261f','#ffc20e','Turquoise','GoldEnrod','OliveDrab','Red'))
#  scale_fill_brewer(palette = "Paired")
#  scale_colour_aaas() 
ggsave(filename = "D:/picture2.png",p,width=16,height = 8)
ggsave(filename = "D:/picture2.pdf",p,width=16,height = 8)

#  geom_point(aes(x =Name, y = C1, color = Lineage), alpha = 0.6, shape = 16)   # alpha 调整点的透明度；shape 调整点的形状
#  theme_bw() +
#  theme(legend.position = "bottom") + # 图例置于底部
#  labs(x = "Sepal Length", y = "Sepal Width") 

