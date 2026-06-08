#!/usr/bin/env Rscript

library(argparse)
library(dplyr)
library(ggplot2)

parser <- ArgumentParser(description = "GO enrichment analysis")
parser$add_argument("-d", "--DE_results", type = "character", required = TRUE, help = "Differential expression results file")
parser$add_argument("-g", "--GO2id", type = "character", required = TRUE, help = "GO ID file")
parser$add_argument("-k", "--key", type = "character", default = "demo", help = "Differential group identifier")
parser$add_argument("-p", "--Pvalue", type = "numeric", default = 0.05, help = "P-value cutoff for enrichment")
parser$add_argument("-q", "--Qvalue", type = "numeric", default = 0.1, help = "Q-value cutoff for enrichment")

args <- parser$parse_args()

# Assuming GO2name is constant and provided
GO2name = '/share/work/wanghj/project_scr/enrich/Enrich/go.txt'


args$GO2id = '/share/work/wanghj/project_scr/enrich/test/enrichment/go_anno.txt'
args$DE_results = '/share/work/wanghj/project_scr/enrich/test/gene.xls'



# Read files
diff_genes = read.delim(args$DE_results, stringsAsFactors = FALSE)
names(diff_genes) = 'gene_id'

go_annotations = read.delim(args$GO2id, colClasses = 'character', stringsAsFactors = FALSE)
names(go_annotations) = c('gene_id', 'go_id')

go_class = read.delim(GO2name, colClasses = 'character', header = FALSE, stringsAsFactors = FALSE)
names(go_class) = c('go_id', 'go_description', 'go_class', 'detailed')


# 合并差异基因与背景基因集注释
enrichment_data <- merge(diff_genes, go_annotations, by = "gene_id")

# 计算每个GO术语下的差异基因数量
go_counts <- enrichment_data %>%
    group_by(go_id) %>%
    summarise(count = n(), .groups = 'drop')

# 合并GO术语的描述
enriched_go <- merge(go_counts, go_class, by = "go_id")

# 计算背景基因集总数
background_counts <- go_annotations %>%
    group_by(go_id) %>%
    summarise(total = n(), .groups = 'drop')

# 合并背景基因数目
enriched_go <- merge(enriched_go, background_counts, by = "go_id")

# 定义富集分析函数
enrichment_test <- function(count, total, total_genes) {
  p_value <- phyper(count - 1, total, total_genes - total, count, lower.tail = FALSE)
  return(p_value)
}

# 应用富集分析
total_genes <- nrow(go_annotations %>% distinct(gene_id))  # 唯一基因总数
enriched_go$p_value <- mapply(enrichment_test, enriched_go$count, enriched_go$total, MoreArgs = list(total_genes = total_genes))
enriched_go$q_value <- p.adjust(enriched_go$p_value, method = "BH")
enriched_go <- enriched_go %>% mutate(GeneRatio = count / total)

# 筛选显著富集的GO术语
significant_go <- enriched_go %>%
    filter(p_value < args$Pvalue, q_value < args$Qvalue)


top_terms_per_class <- significant_go %>%
  group_by(go_class) %>%
  top_n(10, wt = count) %>%
  ungroup() %>%
  mutate(go_description = reorder(go_description, count))

# 绘制条形图，根据不同的本体进行分组显示
p <- ggplot(top_terms_per_class, aes(x = go_description, y = GeneRatio, size = count, color = q_value)) +
  geom_point(alpha = 0.7) +
  scale_size(range = c(3, 12)) +  # 控制点的大小范围
  scale_color_gradient(low = "blue", high = "red") +
  theme_minimal() +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),  # GO术语文本角度调整
        strip.background = element_blank(),
        strip.text = element_text(face = "bold")) +
  labs(title = "GO Enrichment Analysis", x = "GO Term", y = "Gene Ratio", color = "p.adjust", size = "Count") +
  facet_wrap(~ go_class, scales = "free", ncol = 1)  # 每个本体显示在不同列

# 保存图像
ggsave(paste0(args$key, "_GO_enrichment_plot.pdf"), plot = p, width = 10, height = 8)

