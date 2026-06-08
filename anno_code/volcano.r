library(ggplot2)
library(data.table)

input_file = '/share/nas1/wanghj/person/zx-20200701-123_deg/ann/Gln-7S1_Gln-7S2_Gln-7S4_vs_FM1_FM2_FM3/Gln-7S1_Gln-7S2_Gln-7S4_vs_FM1_FM2_FM3.va.xls'
outputdile = '/share/nas1/wanghj/person/zx-20200701-123_deg/my/Gln-7S1_Gln-7S2_Gln-7S4_vs_FM1_FM2_FM3.DEG.final.volcano.png'
outputdile_pdf = '/share/nas1/wanghj/person/zx-20200701-123_deg/my/Gln-7S1_Gln-7S2_Gln-7S4_vs_FM1_FM2_FM3.DEG.final.volcano.pdf'

de <- fread(input_file)

# compute -log10(FDR)
de$negLog10Pvalue <- -log10(de$p_values)

significance_threshold <- 0.05  
fc_cutoff <- log2(1.5)

# Categorize based on thresholds
de$category <- with(de, ifelse(p_values < significance_threshold & log2FC > fc_cutoff, 'Up',
                         ifelse(p_values < significance_threshold & log2FC < -fc_cutoff, 'Down', 'Normal')))

# 创建火山图
volcano_plot <- ggplot(de, aes(x = log2FC, y = negLog10Pvalue, colour = category)) +
  geom_point() +
  scale_color_manual(values = c('Up' = 'red', 'Down' = 'green', 'Normal' = 'blue')) +
  geom_hline(yintercept = -log10(significance_threshold), linetype = "dashed") +
  geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed") +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill=NA, size=1),
    panel.background = element_rect(fill = "white", colour = NA),  # 图表区域背景
    plot.background = element_rect(fill = "white", colour = NA),  # 整个图的背景
    text = element_text(size = 20),
    legend.title = element_blank()  # 移除图例标题
  ) +
  labs(x = "log2(FC)", y = "-Log10(P-value)", title = "Volcano Plot")

print(volcano_plot)

ggsave(outputdile, width = 8, height = 10, dpi = 600)
ggsave(outputdile_pdf, width = 8, height = 10, dpi = 600)
