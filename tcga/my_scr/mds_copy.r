# 加载所需的库
library(ggplot2)
library(tidyr)
library(dplyr)
library(tidyverse)
library(reshape2)

# 读取数据
file_path <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/4.tsv"
data <- read.table(file_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
a <- t(data)
# 将数据转换为长格式
long_data <- data %>%
  gather(key = "cell_type", value = "value", -barcode, -group)

# 计算每种细胞类型的非零患者数量

cell_counts <- long_data %>%
  group_by(cell_type, group) %>%
  filter(value > 0) %>%
  summarise(count = n(), .groups = 'drop') %>%
  ungroup()

# 计算每种细胞类型在每个组中的平均值
grouped_data <- long_data %>%
  group_by(cell_type, group) %>%
  summarise(value = mean(value), .groups = 'drop')


# 在 grouped_data 数据框中提取 group 列
group_column <- grouped_data %>%
  distinct(cell_type, group) %>%
  arrange(cell_type)

# 将分组数据转换为宽格式
wide_data <- spread(grouped_data, key = group, value = value)

# wide_data <- wide_data %>% 
#   filter(rowSums(wide_data[, -1]) > 0)
# 计算距离矩阵
dist_matrix <- dist(wide_data[, -1])

# 进行MDS分析
mds_results <- cmdscale(dist_matrix)

# 将MDS坐标添加到原始数据框中
wide_data$MDS1 <- mds_results[, 1]
wide_data$MDS2 <- mds_results[, 2]

# 将 group 列添加回 wide_data
# wide_data <- cbind(group_column, wide_data)

wide_data <- wide_data %>%
  left_join(group_column, by = "cell_type")

# 计算每个细胞类型在每个组中的平均 MDS 坐标
avg_mds_coords <- aggregate(cbind(MDS1, MDS2) ~ cell_type + group, data = wide_data, FUN = mean)

# 将患者数量添加到数据框中
result_data <- left_join(avg_mds_coords, cell_counts, by = c("cell_type", "group"))

# 绘制MDS图 no_name
# ggplot(result_data, aes(x = MDS1, y = MDS2, color = group)) +
#   geom_point(aes(size = count), alpha = 0.5) +
#   theme_minimal() +
#   theme(text = element_text(size = 14)) +
#   labs(
#     title = "MDS plot",
#     x = "MDS 1",
#     y = "MDS 2"
#   ) +
#   scale_color_discrete(name = "Group") +
#   scale_size_continuous(range = c(1, 10), name = "Number of patients")



# 绘制MDS图 with_name
p <- ggplot(result_data, aes(x = MDS1, y = MDS2, color = group)) +
  geom_point(aes(size = count), alpha = 0.5) +
  theme_minimal() +
  theme(text = element_text(size = 14)) +
  labs(
    title = "MDS plot",
    x = "MDS 1",
    y = "MDS 2"
  ) +
  scale_color_discrete(name = "Group") +
  scale_size_continuous(range = c(1, 10), name = "Number of patients")
p
# 添加样本名
p <- p + geom_text(aes(label = cell_type, size = count), size = 4, nudge_x = 0.001, nudge_y = 0.001)

# 保存图片
ggsave("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/md5/mds_plot.png", p, width = 10, height = 10, units = "in", dpi = 300)
ggsave("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/md5/mds_plot.pdf", p, width = 10, height = 10, units = "in", dpi = 300)
