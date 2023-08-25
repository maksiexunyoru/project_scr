# 加载所需的库
library(ggplot2)
library(tidyr)
library(dplyr)
library(tidyverse)
library(reshape2)

# 读取数据
file_path <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/4.tsv"
data <- read.table(file_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 将数据转换为长格式
long_data <- data %>%
  gather(key = "cell_type", value = "value", -barcode, -group)

# 计算每种细胞类型的非零患者数量
cell_counts <- long_data %>%
  group_by(cell_type, group) %>%
  filter(value > 0) %>%
  summarise(count = n(), .groups = 'drop') %>%
  ungroup()

# 计算每种细胞类型在每个组中的平均值（grouped_data）
grouped_data <- long_data %>%
  group_by(cell_type, group) %>%
  summarise(value = mean(value), .groups = 'drop')

# 获取分组名称
group_names <- unique(grouped_data$group)

# 将"group"列转换为宽格式并计算两个组之间的平均值差异
group_diff <- grouped_data %>%
  spread(key = group, value = value) %>%
  mutate(diff = !!sym(group_names[1]) - !!sym(group_names[2])) %>%
  select(cell_type, diff)

# 筛选出在某个组中表现好的细胞类型
good_cells <- group_diff %>%
  filter(diff > 0) %>%
  select(cell_type)

# ...（之前的代码保持不变）

# 更新grouped_data数据框，仅包含表现好的细胞类型
best_group <- group_diff %>%
  mutate(best_group = ifelse(diff > 0, "high", "low")) %>%
  select(cell_type, best_group)

grouped_data_1 <- grouped_data %>%
  inner_join(best_group, by = "cell_type") %>%
  filter(group == best_group) %>%
  group_by(cell_type, group) %>%
  summarise(value = sum(value), .groups = 'drop')

# 在 grouped_data 数据框中提取 group 列
group_column <- grouped_data_1 %>%
  distinct(cell_type, group) %>%
  arrange(cell_type)

# ...（后续代码保持不变）
grouped_data_1
# 将分组数据转换为宽格式
wide_data <- grouped_data_1 %>%
  pivot_wider(names_from = cell_type, values_from = value, values_fill = 0)

# 计算距离矩阵
dist_matrix <- dist(wide_data[, -1])

# 进行MDS分析
mds_results <- cmdscale(dist_matrix)

# 将MDS坐标添加到原始数据框中
wide_data$MDS1 <- mds_results[, 1]
wide_data$MDS2 <- mds_results[, 2]

# 将 group 列添加回 wide_data
wide_data <- cbind(group_column, wide_data)

# 计算每个细胞类型在每个组中的平均 MDS 坐标
avg_mds_coords <- aggregate(cbind(MDS1, MDS2) ~ cell_type + group, data = wide_data, FUN = mean)

# 将患者数量添加到数据框中
result_data <- left_join(avg_mds_coords, cell_counts, by = c("cell_type", "group"))

# ...（后续绘图代码保持不变）
