library(ggplot2)
library(fgsea)
library(reshape2)
library(dplyr)
library(tidyr)
library(tidyverse)
library(broom)
library(ggrepel)


path <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/fin/fin.tsv"
data <- read.table(path, header = T, sep = "\t", stringsAsFactors = F)



path_risk <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/fin/risk.txt"
risk <- read.table(path_risk, header = T, sep = "\t", stringsAsFactors = F)
names(risk) <- c("barcode", "risk")


data <- merge(risk, data, by = "barcode", all.x = T)
data$stage <- gsub(" ", "_", data$stage)

# 去掉stage列为N的行

data <- data[!data$stage == "N", ]
# group和stage中的值去重取出
group <- unique(data$group)
stage <- unique(data$stage)

# 将data按group，state分为8组
for (i in 1:length(group)) {
  for (j in 1:length(stage)) {
    assign(paste0("data", "_", group[i], "_", stage[j]), data[data$group == group[i] & data$stage == stage[j], ])
    assign(paste0("data", "_", group[i], "_", stage[j]), subset(get(paste0("data", "_", group[i], "_", stage[j])), select = -c(3, 4)))
  }
}

# 获得数据名的列表
data_list <- list()
for (i in 1:length(group)) {
  for (j in 1:length(stage)) {
    data_list <- append(data_list, paste0("data", "_", group[i], "_", stage[j]))
  }
}




for (data_name in data_list) {
  current_data <- get(data_name)

  # 将数据分成高风险和低风险组
  high_risk <- current_data %>% filter(risk == "high")
  low_risk <- current_data %>% filter(risk == "low")

  # 使用独立双样本t检验计算每个细胞类型的p值
  cell_types <- colnames(current_data)[-(1:2)] # 从第3列开始获取细胞类型名称
  t_test_results <- list()

  for (cell_type in cell_types) {
    t_test <- t.test(high_risk[[cell_type]], low_risk[[cell_type]])
    t_test_results[[cell_type]] <- tidy(t_test)
  }

  # 整合所有结果到一个数据框
  p_value_data <- bind_rows(t_test_results, .id = "cell_type")

  # 计算q值
  p_values <- p_value_data$p.value
  q_values <- p.adjust(p_values, method = "BH")
  # 将q值添加到数据框中
  p_value_data$q_value <- q_values

  p_value_data$log10_q_value <- -log10(p_value_data$q_value)


  # 计算每个细胞类型在所有样本中的NES平均值
  nes_mean <- current_data %>%
    select(-barcode, -risk) %>%
    summarise(across(everything(), mean))

  # 将结果转换为数据框
  nes_mean <- nes_mean %>% pivot_longer(everything(), names_to = "cell_type", values_to = "nes_mean")

  p_value_data_fin <- select(p_value_data, 1, ncol(p_value_data))

  # 合并nes_mean和p_value_data
  result <- left_join(nes_mean, p_value_data_fin, by = "cell_type")
  write.table(result, paste0("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/fin/res/", data_name, "_", "nes.txt"), sep = "\t", quote = F, row.names = F)


  p <- ggplot(result, aes(x = nes_mean, y = log10_q_value, label = cell_type)) +
    geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf), fill = "#ffffff") + # 添加背景
    geom_point(size = 3, color = "blue") +
    geom_text_repel(size = 4) + # 为每个点添加标签
    xlab("NES") +
    ylab("-log10(q_value)") +
    theme_minimal() + # 使用简洁的主题
    theme(
      text = element_text(size = 12),
      axis.text = element_text(size = 14), # 放大坐标轴上的字体
      axis.line = element_line(color = "black", size = 1.2)
    ) + # 增加坐标轴线条粗细
    geom_hline(yintercept = seq(min(result$log10_q_value), max(result$log10_q_value), by = 1), linetype = "dashed", color = "grey", size = 0.5) +
    geom_vline(xintercept = seq(min(result$nes_mean), max(result$nes_mean), by = 0.1), linetype = "dashed", color = "grey", size = 0.5)



  ggsave(p, filename = paste0("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/fin/res/", "tmb_", data_name, "_", "nes.png"), width = 10, height = 10, units = "in", dpi = 600)
  ggsave(p, filename = paste0("/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/fin/res/", "tmb_", data_name, "_", "nes.pdf"), width = 10, height = 10, units = "in", dpi = 600)
}
