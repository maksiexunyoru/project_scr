library(Rtsne)
library(ggplot2)


file_path <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/ssgsea_mid_2.tsv"
# 读取数据
data <- read.table(file_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 计算每个细胞类型的方差
variances <- apply(data[, 2:ncol(data)], 2, var)

# 选择方差最大的前n个细胞类型，例如前3个
n <- 6
top_n_variances <- sort(variances, decreasing = TRUE)[1:n]
top_n_cell_types <- data[, names(top_n_variances)]

# 计算t-SNE坐标
tsne_results <- Rtsne(top_n_cell_types, perplexity = 30, check_duplicates = FALSE)

# 将t-SNE坐标添加到原始数据框中
data$TSNE1 <- tsne_results$Y[, 1]
data$TSNE2 <- tsne_results$Y[, 2]

# 根据最大方差的细胞类型为每个样本分组
data$group <- apply(top_n_cell_types, 1, which.max)
data$group <- as.factor(data$group)

# 为组分配细胞类型名称
levels(data$group) <- names(top_n_variances)

# 绘制t-SNE图
ggplot(data, aes(x = TSNE1, y = TSNE2, color = group)) +
  geom_point(size = 2) +
  theme_minimal() +
  theme(text = element_text(size = 14)) +
  labs(title = "t-SNE plot",
       x = "t-SNE 1",
       y = "t-SNE 2") +
  scale_color_discrete(name = "Cell types")

ggsave("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/tsne/tsne_cell.pdf", width = 8, height = 8)
ggsave("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/tsne/tsne_cell.png", width = 8, height = 8)
