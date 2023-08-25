library(GSVA)
library(fgsea)
library(tidyverse)
library(data.table)
library(org.Hs.eg.db)
library(dplyr)

# 读取基因表达数据和基因集数据
expset <- "/share/nas5/wanghj/person/cancer/ann/ann2/02.sample_select/TCGA-LUAD_gene_expression_TPM.tsv"
geneset <- "/share/nas5/wanghj/project_scr/tcga/immune_gene_set/geneset28.Bindea.tsv"

geneset_df <- read.table(geneset, sep = "\t", header = T, check.names = F, stringsAsFactors = F)
gset.list <- split(geneset_df$Symbol, geneset_df$CellType)

expr <- fread(expset, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
rownames(expr) <- expr$ID
expr <- expr[, -1]
expr <- as.matrix(expr)

# 计算基因的平均表达
gene_mean <- rowMeans(expr)
names(gene_mean) <- rownames(expr)

# 对基因按表达量进行排序
gene_rank <- rank(-gene_mean, ties.method = "min")
gene_rank <- setNames(gene_rank, names(gene_mean))

# 筛选基因集中的基因
filtered_gset_list <- lapply(gset.list, function(x) x[x %in% rownames(expr)])

# 使用 fgsea 进行 GSEA 分析
fgsea_res <- fgsea(pathways = filtered_gset_list,
                   stats = gene_rank,
                   minSize = 15,
                   maxSize = 500,
                   nPermSimple = 100000)

# 计算 q 值
fgsea_res$qval <- p.adjust(fgsea_res$pval, method = "BH")

# 检查 NA 值的原因
na_pathways <- fgsea_res %>% filter(is.na(NES))
print("Pathways with NA values:")
print(na_pathways$pathway)

# 保存结果
# write.table(fgsea_res, file = "fgsea_result_with_qvalues_filtered_genes.tsv", sep = "\t", quote = F, row.names = F)











