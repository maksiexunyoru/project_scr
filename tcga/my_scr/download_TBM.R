#!/usr/bin/env Rscript

# 加载所需库
library(TCGAbiolinks)
library(tidyverse)
library(maftools)
library(optparse)

# 设置命令行参数
option_list <- list(
  make_option(c("-o", "--outdir"), type = "character", default = ".", help = "Output directory, default is current directory."),
  make_option(c("-c", "--cancer"), type = "character", default = "LUAD", help = "Cancer type, default is LUAD.")
)

# 解析命令行参数
parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

# 查询并下载指定癌症类型的突变数据
query <- GDCquery(
  project = paste0("TCGA-", args$cancer),
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)

GDCdownload(query)
maf_file <- GDCprepare(query)

# 将 MAF 文件转换为 maftools 对象
maf_obj <- maftools::read.maf(maf = maf_file)

# 提取每个样本的突变计数
mutation_counts <- with(maf_obj@data, table(Tumor_Sample_Barcode))

# 计算每个患者的 TMB
genome_length <- 3e9
tmb_results <- mutation_counts / genome_length

# 转换 TMB 结果为数据框
tmb_df <- data.frame(Sample = names(tmb_results), TMB = as.vector(tmb_results))

# 创建输出目录（如果不存在）
if (!dir.exists(args$outdir)) {
  dir.create(args$outdir)
}

# 保存 TMB 数据到 CSV 文件
output_file <- file.path(args$outdir, paste0(args$cancer, "_tmb_results.csv"))
write.table(tmb_df, file = output_file, sep = ",", col.names = TRUE, row.names = FALSE, quote = FALSE)
