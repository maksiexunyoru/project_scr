#!/usr/bin Rscript
# parse parameter解析参数 ---------------------------------------------------------
library(argparser, quietly=TRUE)#参数解析器包
library(FactoMineR)
library(factoextra)
library(ggplot2)
library(psych) 
# Create a parser #创建解析器p
p <- arg_parser("run PCA")

# Add command line arguments#创建命令行参数
p <- add_argument(p, "--metabolintbale", help="01.all_meta_filter.csv",type="character")#样本中代谢物峰面积数值
p <- add_argument(p, "--group", help="01.group.csv",type="character")#样本分组信息
p <- add_argument(p,"--output",help = "output file name",type = "character")#输出文件
p <- add_argument(p, "--Line", help="the cluster line of 01.group.csv sep = , ", type="character")#分组信息所选列

# Parse the command line arguments#分析命令行参数
argv <- parse_args(p)
metatable <- argv$metabolintbale
group <-argv$group
output <- argv$output
line <- argv$Line

setwd("/share/nas1/wanghj/project/zx-20241126-895_ref_30buckwheat/plant/join_analysis/res/01.主成分分析")

meta1 = "meta_intensity.anno1.xls"
meta2 = "meta_intensity.anno2.xls"


data1 = read.delim(meta1, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
data2 = read.delim(meta2, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
library(tidyverse)
data11 = data1 %>%
	select(-2) %>%
	rename(Name = "Compound")

data22 = data2 %>%
	select(-c(1,3,4))

colnames(data22)
colnames(data11)


merged_data <- full_join(data11, data22, by = "Name") %>% 
  mutate(across(-Name, ~ replace_na(., 0)))

cols_to_remove <- grep("^(B2|B3|C2|C3|CK-B2|CK-B3|CK-C2|CK-C3)(-|$)", colnames(merged_data), value = TRUE)
filtered_data <- merged_data %>% 
  select(-all_of(cols_to_remove))

colnames(filtered_data)

prefix_mapping <- c(
  "A1" = "TEG-A0", "A2" = "TEG-A20", "A3" = "TEG-A24",
  "B1" = "TEG-A4", "C1" = "TEG-A16",
  "CK-A1" = "CK-B0", "CK-A2" = "CK-B20", "CK-A3" = "CK-B24",
  "CK-B1" = "CK-B4", "CK-C1" = "CK-B16"
)
colnames(filtered_data)


replace_prefix <- function(colname, mapping) {
  # 按前缀长度从长到短排序（防止短前缀先匹配）
  sorted_prefixes <- names(mapping)[order(-nchar(names(mapping)))]
  
  for (prefix in sorted_prefixes) {
    if (startsWith(colname, prefix)) {
      return(paste0(mapping[prefix], substring(colname, nchar(prefix) + 1)))
    }
  }
  return(colname)  # 没有匹配则返回原名称
}

new_colnames <- c("Name", sapply(colnames(filtered_data)[-1], replace_prefix, mapping = prefix_mapping))
colnames(filtered_data) <- new_colnames


filtered_data = filtered_data %>%
	column_to_rownames("Name") 

write.table(filtered_data, file = "meta_intensity.anno.xls", sep = "\t", quote = FALSE, row.names = TRUE)

group_info <- sapply(strsplit(colnames(filtered_data), "-"), function(x) {
  paste(x[-length(x)], collapse = "-")
})

# 创建分组数据框
group_df <- data.frame(
  sample = colnames(filtered_data),
  group = group_info,
  replicate = sapply(strsplit(colnames(filtered_data), "-"), tail, 1)
)

pca_data <- t(as.matrix(filtered_data))

dat.pca <- PCA(pca_data, graph = FALSE)
# ggplot(data = filtered_data)+geom_point(size=5)+
# 	labs(title = "PCA")

# rename
library(FactoMineR)
library(factoextra)
library(ggplot2)
library(RColorBrewer)

# 1. 准备分组信息
group_num <- length(unique(group_df$group))

# 2. 创建优化的颜色方案（支持10组）
if(group_num <= 12) {
  group_colors <- brewer.pal(group_num, "Set3")
} else {
  group_colors <- colorRampPalette(brewer.pal(12, "Set3"))(group_num)
}

# 3. 创建PCA图（禁用形状映射）

pca_coords <- as.data.frame(dat.pca$ind$coord)  # 获取个体坐标
colnames(pca_coords) <- paste0("PC", 1:ncol(pca_coords))
pca_coords$Group <- group_df$group  # 添加分组信息


library(ggplot2)
library(RColorBrewer)

# 1. 提取 PCA 坐标
pca_coords <- as.data.frame(dat.pca$ind$coord)  # 获取个体坐标
colnames(pca_coords) <- paste0("PC", 1:ncol(pca_coords))
pca_coords$Group <- group_df$group  # 添加分组信息

# 2. 创建颜色方案
group_num <- length(unique(group_df$group))
if (group_num <= 12) {
  group_colors <- brewer.pal(group_num, "Set3")
} else {
  group_colors <- colorRampPalette(brewer.pal(8, "Set2"))(group_num)
}
group_shapes <- c(16, 17, 15, 18, 19, 20, 3, 4, 8, 9)  # 实心形状：圆、三角、方形、菱形、圆、倒三角、加号、叉、星形、六边形
# 3. 绘制 PCA 图
pca_plot <- fviz_pca_ind(dat.pca,
                         col.ind = group_df$group,  # 按组着色
                         geom.ind = "point",        # 仅显示点
                         pointsize = 5,             # 点大小
                         mean.point = FALSE,        # 不显示均值点
                         shape.ind = group_df$group,  # 按组分配形状
                         legend.title = "Groups",
                         title = paste("metabolis PCA Plot (", group_num, "groups)"),
                         repel = TRUE) +            # 防止标签重叠
            scale_color_manual(values = group_colors) +
            scale_shape_manual(values = group_shapes) +  # 手动指定形状
            theme(
              plot.background = element_rect(fill = "white", colour = NA),  # 整个图形背景白色，无边框
              panel.background = element_rect(fill = "white", colour = "black"),  # 绘图区背景白色
              panel.grid.major = element_blank(),  # 移除主网格线
              panel.grid.minor = element_blank(),  # 移除次网格线
              legend.position = "right",
              legend.key.size = unit(0.5, "cm"),
              plot.title = element_text(hjust = 0.5, face = "bold"),
              axis.line = element_line(colour = "black")  # 保留坐标轴线
            )
# 4. 显示图形
print(pca_plot)

ggsave(plot = pca_plot, filename = ("PCA_plot.pdf"), width = 8, height = 6)
ggsave(plot = pca_plot, filename = ("PCA_plot.png"), width = 8, height = 6)



























## 读取数据
meta_all <- read.csv(metatable,row.names = 1)#读取数据.csv格式，第一列为行名
group <- read.csv(group)#读取分组数据

# 转置
meta <- as.data.frame(t(meta_all))

#绘图
dat.pca <- PCA(meta,graph = FALSE)
grouplist <- as.factor(group[,line])

dat.pca2 <- ggplot(data = meta)+geom_point(size=5)+
	labs(title = "PCA")

ggsave(plot = fviz_pca_ind(dat.pca,ind="point",col.ind=grouplist,show.legend=FALSE,legend.title="Groups",addEllipses = F),filename = paste0(output,"PCA_plot.pdf"),width = 8,height = 6)
ggsave(plot = fviz_pca_ind(dat.pca,ind="point",col.ind=grouplist,show.legend=FALSE,legend.title="Groups",addEllipses = F),filename = paste0(output,"PCA_plot.png"),width = 8,height = 6,bg='white')
ggsave(plot = fviz_pca_ind(dat.pca,ind="point",col.ind=grouplist,show.legend=FALSE,legend.title="Groups",addEllipses = F),filename = paste0(output,"PCA_plot.svg"),width = 8,height = 6)
ggsave(plot = fviz_pca_ind(dat.pca,geom.ind = "point",col.ind=grouplist,legend.title="Groups",addEllipses = F),filename = paste0(output,"PCA_plot_noname.pdf"),width = 8,height = 6)
ggsave(plot = fviz_pca_ind(dat.pca,geom.ind = "point",col.ind=grouplist,legend.title="Groups",addEllipses = F),filename = paste0(output,"PCA_plot_noname.png"),width = 8,height = 6,bg='white')
ggsave(plot = fviz_pca_ind(dat.pca,geom.ind = "point",col.ind=grouplist,legend.title="Groups",addEllipses = F),filename = paste0(output,"PCA_plot_noname.svg"),width = 8,height = 6)
