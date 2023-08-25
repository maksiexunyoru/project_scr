library(fgsea)
library(tidyverse)
library(data.table)

# 读取基因表达数据和基因集数据
expr_file <- "/share/nas5/wanghj/person/cancer/ann/ann2/02.sample_select/TCGA-LUAD_gene_expression_TPM.tsv"
geneset_file <- "/share/nas5/wanghj/project_scr/tcga/immune_gene_set/geneset28.Bindea.tsv"


# 读取并整理基因表达数据
expr_data <- fread(expr_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
rownames(expr_data) <- expr_data$ID

# 转换表达矩阵为数值类型
expr_data <- as.data.frame(apply(expr_data, 2, as.numeric))

# 对数转换并标准化表达数据
expr_data_log2 <- log2(expr_data + 1)
expr_data_norm <- t(apply(expr_data_log2, 1, scale))

# 过滤掉表达值较低的基因
# expr_data_filtered <- expr_data_norm[rowMeans(expr_data_log2) >= 1, ]


# 计算每个基因的统计量（这里我们使用平均表达值）
gene_stats <- rowMeans(expr_data_filtered)

# 读取并整理基因集数据
geneset_data <- read_delim(geneset_file, delim = "\t", col_names = c("CellType", "Symbol"))

# 创建基因集列表
geneset_list <- split(geneset_data$Symbol, geneset_data$CellType)

names(gene_stats) = rownames(expr_data_filtered)


# 计算 NES 和 q 值
fgsea_res <- fgseaMultilevel(pathways = geneset_list, stats = gene_stats)

# 将结果保存到文件
write_tsv(fgsea_res, "fgsea_output.tsv")


ssGSEA <- gsva(expr,gset.list,
	method=ssgsea,         #c("gsva", "ssgsea", "zscore", "plage")
	kcdf=opt$kcdf,    #c("Gaussian", "Poisson", "none")
	ssgsea.norm=T,            ###ssgsea.norm参数用最大值与最小值间的绝对差对ssGSEA分数进行标准化
	abs.ranking=TRUE) 