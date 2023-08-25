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
#删去grouped_data中value为0的行
grouped_data <- grouped_data %>%
  filter(value > 0)

# 获取分组名称
group_names <- unique(grouped_data$group)

# 将"group"列转换为宽格式并计算两个组之间的平均值差异
group_diff <- grouped_data %>%
  spread(key = group, value = value) %>%
  mutate(diff = !!sym(group_names[1]) - !!sym(group_names[2])) %>%
  select(cell_type, diff)

best_group <- group_diff %>%
  mutate(best_group = ifelse(diff > 0, "high", "low")) %>%
  select(cell_type, best_group)

best_grouped_data <- grouped_data %>%
  inner_join(best_group, by = "cell_type") %>%
  filter(group == best_group) %>%
  group_by(cell_type, group) %>%
  summarise(value = sum(value), .groups = 'drop')

# 在 grouped_data 数据框中提取 group 列
group_column_all <- best_grouped_data %>%
  distinct(cell_type, group) %>%
  arrange(cell_type)


# 在 grouped_data 数据框中提取 group 列
group_column <- grouped_data %>%
  distinct(cell_type, group) %>%
  arrange(cell_type)

# 将分组数据转换为宽格式
wide_data <- spread(grouped_data, key = group, value = value)

# 计算距离矩阵
dist_matrix <- dist(wide_data[, -1])

# 进行MDS分析
mds_results <- cmdscale(dist_matrix)

# 将MDS坐标添加到原始数据框中
wide_data$MDS1 <- mds_results[, 1]
wide_data$MDS2 <- mds_results[, 2]
wide_data

# 将 group 列添加回 wide_data
wide_data_mid <- cbind(group_column, wide_data)
wide_data_mid=wide_data_mid[,-1]
# names(group_column_all) = c("cell_type", "bestgroup")
# head(group_column_all)
# head(wide_data)
# names(wide_data)
# names(group_column_all)


# 两个文件根据前两列合并，第一个文件第一列的每个都有重复第二列是分组每个样本两个分组，后面还有不重要的第3，第四行，第二个文件只有一个文件和一个分组，我需要让第一个文件根据第二个文件去重复的

# wide_data_fin <- merge(wide_data, group_column_all, by = c("cell_type", "group"), all = FALSE)
# wide_data_fin <- merge(wide_data, group_column_all, by.x = c("cell_type", "group"), by.y = c("cell_type", "group"), all = FALSE)


wide_data_fin <- wide_data_mid %>%
  inner_join(group_column_all, by = "cell_type") %>%
  filter(group.x == group.y) %>%
  group_by(cell_type, group.y) 
  # %>%summarise(value = sum(value), .groups = 'drop')

names(wide_data_fin)[1] <- "group"



# 计算每个细胞类型在每个组中的平均 MDS 坐标
avg_mds_coords <- aggregate(cbind(MDS1, MDS2) ~ cell_type + group, data = wide_data_fin, FUN = mean)

# 将患者数量添加到数据框中
result_data <- left_join(avg_mds_coords, cell_counts, by = c("cell_type", "group"))




# ...（后续绘图代码保持不变）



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
px
# 保存图片
ggsave("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/md5/mds_plot.png", p, width = 10, height = 10, units = "in", dpi = 600)
ggsave("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/md5/mds_plot.pdf", p, width = 10, height = 10, units = "in", dpi = 600)
