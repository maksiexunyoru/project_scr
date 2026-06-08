#!/usr/bin/env Rscript
# parse parameter ---------------------------------------------------------
library(argparser, quietly=TRUE)
library(pheatmap)
library(ggplot2)
library(psych) # 载入包
library(readxl)
# Create a parser
p <- arg_parser("run heatmap of genes and metabolin")

# Add command line arguments
p <- add_argument(p, "--Method", help="correlate methods:pearson,spearman,kendall ", type="character")
p <- add_argument(p, "--adjust", help="adjust methods:fdr,none,holm, hochberg, hommel, bonferroni", type="character")
p <- add_argument(p, "--genetable", help="DEG_expression.csv", type="character")
p <- add_argument(p, "--metabolintbale", help="DEM_expr.csv",type="character")
p <- add_argument(p, "--kegg", help="kegg.$i.xls",type="character")
p <- add_argument(p,"--output",help = "output file name",type = "character")
p <- add_argument(p,"--pvalue",help = "pvalue cutoff")
p <- add_argument(p,"--cor_value",help = "cor value cutoff")
p <- add_argument(p,"--width",help = "width size")
p <- add_argument(p,"--height",help = "height size")
p <- add_argument(p, "--dirout", help="输出文件夹 ", type="character")#分组信息所选列
# Parse the command line arguments
argv <- parse_args(p)

adjust <- argv$adjust
method <- argv$Method
genetable <- argv$genetable
metatable <- argv$metabolintbale
kegg <- argv$kegg
corvalue <-argv$cor_value
pvalue <- argv$pvalue
output <- argv$output
width <- argv$width
height <- argv$height
dirout <- argv$dirout

if (!dir.exists(dirout)) {
  dir.create(dirout, recursive = TRUE)  # recursive = TRUE 可创建多层文件夹
}

# method =  "pearson"
# adjust =  "none" 

# genetable =  "/share/nas1/wanghj/project/zx-20241126-895_ref_30buckwheat/plant/join_analysis/res/03.差异相关性分析/03.2.相关性热图/CK-B0_vs_CK-B20.pathway.gene.xls"  
# metatable = "/share/nas1/wanghj/project/zx-20241126-895_ref_30buckwheat/plant/join_analysis/res/03.差异相关性分析/03.2.相关性热图/CK-B20_vs_CK-B0.diff.xls"

# -p 0.01  --cor_value 0.9 -w 80 --height 45

# kegg = "/share/nas1/wanghj/project/zx-20250109-112_ref_metabolism_6fish/join_analysis/res/02.KEGG富集分析/Kegg_D_vs_S.xlsx"
# kegg = "/share/nas1/wanghj/project/zx-20241126-895_ref_30buckwheat/plant/join_analysis/res/04.KEGG代谢通路中的差异基因和差异代谢物的相关性分析/metaclass.CK-B20_vs_CK-B0.diff.xls"

# 读取特定工作表，例如第4个工作表
# sheets <- excel_sheets(kegg)
# m.kegg <- read_excel(kegg, sheet = sheets[1])
m.kegg = read.delim(kegg, header = TRUE, sep = ",", stringsAsFactors = FALSE)
#读取注释到代谢通路上的差异代谢物
# m.kegg <- unique(m.kegg[!is.na(m.kegg[,4]),1])
m.kegg <- unique(m.kegg[m.kegg[,2] != " _",1])

# m.kegg2 <- as.vector(m.kegg[,1])
m.kegg2 <- as.vector(m.kegg)

# 代谢组与转录组的关联分析---------------------------------------------------------
print(1)
# 读取转录组表格
rnaseq<-read.csv(genetable,row.names = 1)
# 读取代谢组表格
metabolic<-read.csv(metatable,row.names = 1)
colnames(metabolic) <- gsub("\\.", "-", colnames(metabolic))

# metabolic2 <- metabolic[rownames(metabolic) %in% m.kegg2[[1]], ]
metabolic2 = metabolic
write.table(metabolic2,paste(dirout,"/",output,".meta.xls",sep=""),sep = ",",row.names = T)

# 转置
gene <- as.data.frame(t(rnaseq))
# 转置
meta <- as.data.frame(t(metabolic2))
print(2)
cor.result <- corr.test(meta,gene,method = method,adjust = adjust)
print(3)
result.r <- cor.result$r
result.p <- cor.result$p
r_value <-round(result.r,2)

pp <- result.p < pvalue
p001 <- result.p < 0.01
rr <- abs(result.r) > corvalue

if (is.na(height)==1){
  height<-length(meta)/10+3
}else{
  height <- height
}
print(paste0("height this is ",height))
if (is.na(width)==1){
  width<-length(gene)/10+8
}else{
  width <- width
}
print(paste0("width this is ",width))
#write.table(matrix(result.p,nrow =nrow(pp)),paste0(output,"pvalue.txt"),col.names = F,row.names = F)
write.table(result.p,paste0(dirout,"/",output,".pvalue.txt",sep=""))
#write.table(matrix(r_value,nrow =nrow(rr)),paste0(output,"correlation.txt"),col.names = F,row.names = F)
write.table(r_value,paste0(dirout,"/",output,".correlation.txt",sep=""))
p1<-pheatmap(result.r,number_color="white",fontsize_col = 9,display_numbers = matrix(ifelse(p001&rr == 1,"**",ifelse(pp&rr == 1,"*","")),nrow(pp)))
## 气泡图
pdat3 <- data.frame(x = rep(colnames(result.p), each = length(rownames(result.p))), ## y纵坐标复制 
                    y = rep(rownames(result.p), length(colnames(result.p))),        ## x横坐标复制
                    Cor = as.vector(cor.result$r),               ## 赋值corr值
                    P = as.vector(
                      ifelse(cor.result$p >= 0.05, 1, cor.result$p)
                    ))
p2 <- ggplot(pdat3, aes(x,y,colour = Cor, size = -log10(P))) +
	labs(x="",y="")+
  geom_point(aes(alpha = -log10(P))) + 
  scale_color_gradient2(low = 'blue',
                        mid = 'white',
                        high = 'red',
                        midpoint = 0) +
  scale_size_area() + theme_bw() +
  theme(axis.text.x = element_text(angle = 90))+
  ## 更改横纵坐标轴中的字体颜色、大小
  theme(axis.text.x = element_text(color = "black", size = 9),
        axis.text.y = element_text(colour = "black", size = 10))
draw_heatmap <- function(p1,p2,dirout,output,width,height){
  ggsave(p1,filename = paste0(dirout,"/",output,".heatmap.pdf",sep=""),width=width,height=height,limitsize = FALSE)
  #  ggsave(p1,filename = paste0(output,"heatmap.svg"),width=width,height=height)
    ggsave(p1,filename = paste0(dirout,"/",output,"heatmap.png"),width=width,height=height,limitsize = FALSE)
  ggsave(p2,filename = paste0(dirout,"/",output,".babbleplot.pdf",sep=""),width=width,height=height,limitsize = FALSE)
#  ggsave(p2,filename = paste0(output,"babbleplot.svg"),width=width,height=height)
  ggsave(p2,filename = paste0(dirout,"/",output,"babbleplot.png"),width=width,height=height,limitsize = FALSE)
}
draw_heatmap(p1,p2,dirout,output,height = as.numeric(height),width  = as.numeric(width))
