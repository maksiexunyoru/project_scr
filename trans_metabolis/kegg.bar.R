library(readxl)
library(argparser, quietly=TRUE)#参数解析器包

p <- arg_parser("run PCA")
# Add command line arguments#创建命令行参数
p <- add_argument(p, "--metabolomics", help="差异代谢物富集分析结果",type="character")#样本中代谢物峰面积数值
p <- add_argument(p, "--gene", help="差异基因富集分析结果",type="character")#样本分组信息
p <- add_argument(p,"--output",help = "output file name",type = "character")#输出文件
p <- add_argument(p, "--dirout", help="输出文件夹 ", type="character")#分组信息所选列

# Parse the command line arguments#分析命令行参数
argv <- parse_args(p)
meta <- argv$metabolomics
gene <-argv$gene
output <- argv$output
dirout <- argv$dirout

if (!dir.exists(dirout)) {
  dir.create(dirout, recursive = TRUE)  # recursive = TRUE 可创建多层文件夹
}
# meta = "/share/nas1/wanghj/project/zx-20241126-895_ref_30buckwheat/plant/join_analysis/res/02.KEGG富集分析/CK-B24_vs_CK-B20.KOenrich.xls"
# meta = "/share/nas1/wanghj/project/zx-20250109-112_ref_metabolism_6fish/join_analysis/res/02.KEGG富集分析/Kegg_D_vs_S.xlsx"
# gene = "/share/nas1/wanghj/project/zx-20250109-112_ref_metabolism_6fish/join_analysis/res/02.KEGG富集分析/D_vs_S.KEGG.enrich.stat.xls"
# 读取 Excel 文件
g.data <- read_excel(gene)

# 读取特定工作表，例如第4个工作表
# sheets <- excel_sheets(meta)
# m.data <- read_excel(meta, sheet = sheets[4])
m.data <- read.delim(meta, header = TRUE, sep = "\t", check.names = FALSE)

# 假设数据是一个数据框，提取指定列
g.selected_columns <-data.frame( g.data[, c(1,2,6)],log_transformed_col = -log10(g.data[, 6]))  # 替换为实际列索引
# m.selected_columns <- data.frame( m.data[, c(4,12)],log_transformed_col = -log10(m.data[, 12]))  # 替换为实际列索引
m.selected_columns <- data.frame( m.data[, c(3,7)],log_transformed_col = -log10(m.data[, 7]))  # 替换为实际列索引

colnames(g.selected_columns)<- c("pathway","Map_ID","gene_Pvalue","gene_-log10(Pvalue)")
colnames(m.selected_columns)<- c("pathway","meta_Pvalue","meta_-log10(Pvalue)")

#提取富集通路交集
merged_data <- merge(g.selected_columns,m.selected_columns, by = "pathway")

# 输出到新文件
write.table(merged_data, paste0(dirout,"/",output,".meta_gene.txt"),sep="\t", row.names = FALSE)

#########################################转录组和代谢组联合分析的差异分组中KEGG富集结果柱状图########

library(getopt)
library(ggplot2)
library(reshape2)
library(RColorBrewer)

#mycol<-brewer.pal(5, "Set1")
#dat <- read.table(merged_data, header=T, sep="\t", comment.char = "",check.names =F)
dat <- merged_data
dat=dat[,c("pathway","gene_-log10(Pvalue)","meta_-log10(Pvalue)")]
dat1=melt(dat,id="pathway")
dat1$variable<-factor(dat1$variable,levels = c('gene_-log10(Pvalue)','meta_-log10(Pvalue)'),
                      labels = c("gene","meta"))

p <- ggplot(data=dat1, aes(x=pathway, y=value, fill=variable)) +
  geom_bar(stat="identity", position=position_dodge())+
  ylab("-log10(Pvalue)")+ xlab("")

p <- p +theme_bw()+ theme(text = element_text(size = 23),panel.grid=element_blank(),
                          axis.text.x=element_text(colour="black",angle=70,hjust=1),axis.text.y=element_text(colour="black"),
                          panel.border=element_rect(colour = "black"))+
  scale_fill_manual(values = c("#cc0000","#1c4587"))+
  theme(legend.key = element_blank(),legend.title = element_blank(),
        plot.margin = margin(t = 1,  # 顶部边缘距离
                              r = 1,  # 右边边缘距离
                              b = 1,  # 底部边缘距离
                              l = 4,  # 左边边缘距离
                              unit = "cm"))+
  geom_hline(yintercept = 2,color = "black", linetype = "dashed")+
  geom_hline(yintercept = 1.3,color = "black", linetype = "dashed")+
  geom_text(,x=14,y=2.1,label="Pvalue<0.01",size=7)+
  geom_text(,x=14,y=1.4,label="Pvalue<0.05",size=7)
png(paste(dirout,"/",output,".kegg.bar.png",sep=""), height=3500, width=5000,res=300)
print(p)
dev.off()

p <- ggplot(data=dat1, aes(x=pathway, y=value, fill=variable)) +
  geom_bar(stat="identity", position=position_dodge())+
  ylab("-log10(Pvalue)")+ xlab("")

p <- p +theme_bw()+ theme(text = element_text(size =30),panel.grid=element_blank(),
                          axis.text.x=element_text(colour="black",angle=70,hjust=1),axis.text.y=element_text(colour="black"),
                          panel.border=element_rect(colour = "black"))+
  scale_fill_manual(values = c("#cc0000","#1c4587"))+
  theme(legend.key = element_blank(),legend.title = element_blank(),
        plot.margin = margin(t = 1,  # 顶部边缘距离
                             r = 1,  # 右边边缘距离
                             b = 1,  # 底部边缘距离
                             l = 4,  # 左边边缘距离
                             unit = "cm"))+
  geom_hline(yintercept = 2,color = "black", linetype = "dashed")+
  geom_hline(yintercept = 1.3,color = "black", linetype = "dashed")+
  geom_text(,x=14,y=2.1,label="Pvalue<0.01",size=9)+
  geom_text(,x=14,y=1.4,label="Pvalue<0.05",size=9)
pdf(paste(dirout,"/",output,".kegg.bar.pdf",sep=""), height=14, width=20)
print(p)
dev.off()
