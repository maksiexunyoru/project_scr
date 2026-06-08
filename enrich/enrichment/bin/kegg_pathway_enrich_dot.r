#!/usr/bin/env Rscript
args <-commandArgs(TRUE);##sampleName ##output dir ##identify file
library(ggplot2)
path=read.table(args[3],sep="\t",header=F,quote="")
#Pathway\tko\tEnrichment_Factor\tQ-value\tDEGene_number\n
colnames(path)<-c("Pathway_term","ko","Rich_factor","qvalue","DEGene_number")

if(nrow(path)>20){
	path<-path[1:20,]
}
p<-ggplot(path, aes(Rich_factor,Pathway_term))
p<-p+geom_point(aes(colour=qvalue,size=DEGene_number))+scale_colour_gradientn(colours=rainbow(4),guide = "colourbar") +expand_limits(color=seq(0, 1, by=0.25))
p<-p+ggtitle("Statistics of Pathway Enrichment") + xlab("Rich factor") +ylab("")
p<-p+theme_bw()+theme(axis.text=element_text( color="black", size=10))
p<-p+theme(panel.border=element_rect(colour = "black"))
p<-p+theme(plot.title=element_text(vjust=1), legend.key=element_blank())

png(paste(args[2],"/",args[1],".","KEGG_pathway_enrichment_scatterplot.png",sep=""), width=3000, height=2400, res=300)
print(p)
dev.off()
pdf(paste(args[2],"/",args[1],".","KEGG_pathway_enrichment_scatterplot.pdf",sep=""), width=8, height=7)
print(p)
dev.off()
















#!/usr/bin/env Rscript
library(ggplot2)
library(showtext)
setwd('~/1_project/zx-20250818-471_ref_12wheat/plot')

# 2. 定义读入和处理函数
process_data <- function(file_path, group_name) {
    if (!file.exists(file_path)) return(NULL)
    df <- read.table(file_path, sep="\t", header=TRUE, quote="")
    # 强制统一列名（对应你提供的数据格式）
    colnames(df) <- c("Pathway", "ko", "Rich_factor", "qvalue", "Count")
    df$Group <- group_name
    return(df)
}

# 3. 读取三个分组的数据 (请根据实际路径修改)
# 假设你的三个文件分别是 W_vs_A, W_vs_B, W_vs_C
df1 <- process_data("W_vs_A.KEGG.list", "W vs A")
df2 <- process_data("W_vs_B.KEGG.list", "W vs B")
df3 <- process_data("W_vs_C.KEGG.list", "W vs C")

# 合并数据
all_path <- rbind(df1, df2, df3)

# 4. 筛选数据：为了保证图面不乱，选取各组 Q-value 最小的前 10 个通路合并
top_pathways <- unique(all_path[order(all_path$qvalue), "Pathway"])[1:20] 
plot_data <- all_path[all_path$Pathway %in% top_pathways, ]
library(ggnewscale) # 必须用这个包来实现多重色阶


# 5. 绘图
p <- ggplot(plot_data, aes(x = Rich_factor, y = Pathway)) +
    # 核心：shape 对应分组，size 对应基因数，colour 对应 qvalue
    geom_point(aes(shape = Group, colour = qvalue, size = Count), alpha = 0.8) +
    
    # 设定形状：红色圆点(16)、蓝色方块(15)、绿色三角(17)
    scale_shape_manual(values = c("W vs A" = 16, "W vs B" = 15, "W vs C" = 17)) +
    
    # 设定颜色渐变（使用 rainbow 可能会太花，建议用标准的红黄蓝）
    scale_colour_gradientn(colours = rainbow(4)) +
    
    # 坐标轴与标题
    xlab("Rich factor") + ylab("") +
    ggtitle("Statistics of Pathway Enrichment") +
    
    # 6. 样式定制：24号新罗马字体
    theme_bw() +
    theme(
        text = element_text(family = "serif", size = 24),
        axis.text.x = element_text(color = "black", size = 24),
        axis.text.y = element_text(color = "black", size = 16), # 通路名太长建议稍微调小
        axis.title = element_text(size = 24),
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 20),
        panel.border = element_rect(colour = "black", fill = NA),
        plot.title = element_text(hjust = 0.5, size = 26),
        legend.key = element_blank()
    ) +
	guides(
        shape = guide_legend(order = 1, override.aes = list(size = 3)),
    )
p
# 7. 保存输出
# PDF 建议指定 cairo_pdf 确保字体嵌入成功
ggsave("Merged_KEGG_scatterplot.pdf", p, width = 12, height = 10, device = cairo_pdf)

# PNG 高清输出
png("Merged_KEGG_scatterplot.png", width = 3600, height = 3000, res = 300)
print(p)
dev.off()





path = all_path

# 确保 Group 列是因子，方便控制图例顺序
path$Group <- factor(path$Group, levels=c("W vs A", "W vs B", "W vs C"))

p1 = ggplot(mapping = aes(x = Rich_factor, y = Pathway)) +
    # --- 图层 1: W vs A (红色系) ---
    # 我们手动指定 shape 映射给 Group，这样会生成形状图例
	geom_point(data = subset(path, Group == "W vs A"), 
               aes(colour = qvalue, size = Count, shape = Group)) +
    scale_colour_gradient(low = "red", high = "#FFCCCC", name = "Q-val (W vs A)") +
    
    # 开启新的颜色色阶
    new_scale_color() +
    
    # --- 图层 2: W vs B (蓝色系) ---
    geom_point(data = subset(path, Group == "W vs B"), 
               aes(colour = qvalue, size = Count, shape = Group)) +
    scale_colour_gradient(low = "blue", high = "#CCCCFF", name = "Q-val (W vs B)") +
    
    # 开启新的颜色色阶
    new_scale_color() +
    
    # --- 图层 3: W vs C (绿色系) ---
    geom_point(data = subset(path, Group == "W vs C"), 
               aes(colour = qvalue, size = Count, shape = Group)) +
    scale_colour_gradient(low = "darkgreen", high = "#CCFFCC", name = "Q-val (W vs C)") +
    
    # --- 统一设置形状和分组图例 ---
    scale_shape_manual(name = "Comparison Group", 
                       values = c("W vs A" = 16, "W vs B" = 15, "W vs C" = 17)) +

    # 设置点的大小图例（控制气泡大小）
    scale_size_continuous(name = "Gene Count") +
	# 坐标轴与标题
	
    ggtitle("Statistics of Pathway Enrichment") +
    
    # 样式定制
    theme_bw() +
    theme(
        text = element_text(family = "serif", size = 20),
        axis.text = element_text(color="black", size = 14, family = "serif"),
        legend.text = element_text(size = 12, family = "serif"),
        legend.title = element_text(size = 14, family = "serif"),
        panel.border = element_rect(colour = "black", fill=NA),
        plot.title = element_text(hjust = 0.5, size = 24)
    ) +
    # 强制让形状图例和颜色图例分开显示，并且通过 guide 控制顺序
    guides(
        shape = guide_legend(order = 1, override.aes = list(size = 3)),
        size = guide_legend(order = 2)
    )

ggsave("Merged_KEGG_scatterplot.pdf", p1, width = 12, height = 10, device = cairo_pdf)

# PNG 高清输出
png("Merged_KEGG_scatterplot.png", width = 3600, height = 3000, res = 300)
print(p1)
dev.off()



