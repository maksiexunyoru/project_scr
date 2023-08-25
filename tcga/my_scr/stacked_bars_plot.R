library(ggplot2)
library(tidyr)
library(dplyr)
library(scales)

# 请将以下路径替换为您的数据集路径
data_path <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/3.tsv"

# Read data
# data <- read.table(data_path, header = TRUE, sep = "\t")
data <- read.table(data_path, header = TRUE, stringsAsFactors = FALSE)

data_long <- data %>%
  gather(cell_type, value, -group, -barcode) %>%
  arrange(group, cell_type)

# 横向柱状图
ggplot(data_long, aes(x = cell_type, y = value, fill = group)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  scale_fill_manual(values = c("#ded946a9", "#6d55e8")) +
  scale_y_continuous(labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.1)) +
  labs(x = "Immune Subpopulations", y = "Enrichment Percent", fill = "Group") +
  ggtitle("Correspondence analysis of immune subpopulations in HCC")


ggsave("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/group/stacked_bars_plot.png", width = 10, height = 6)
ggsave("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/group/stacked_bars_plot.pdf", width = 10, height = 6)

