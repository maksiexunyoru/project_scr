library(data.table)
library(matrixStats)


tmpdata <- "/share/nas5/wanghj/person/cancer/TCGA-LUAD/01.data/TCGA-LUAD_gene_expression_TPM.tsv"





# 使用 fread 函数读取大文件
tmp <- fread(tmpdata, header = TRUE)

# 将行名设置为第一列
rownames(tmp) <- tmp[, 1]
tmp <- tmp[, -1]

# 转置数据，使每行表示一个样本
tmp_transposed <- data.table::transpose(tmp)

# 计算每个样本的总 TPM 值
tmp_sum <- rowSums(tmp_transposed)

# 计算高 TPM 阈值，例如第 75 百分位数
high_tpm_threshold <- quantile(tmp_sum, 0.75)

# 确定每个样本的综合 TPM 值是否为高
samples_high_tpm <- tmp_sum > high_tpm_threshold

# 输出结果
samples_high_tpm



