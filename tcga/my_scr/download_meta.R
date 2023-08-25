#!/usr/bin/env Rscript

# 加载所需库
library(TCGAbiolinks)
library(tidyverse)
library(optparse)

# 设置命令行参数
option_list <- list(
  make_option(c("-o", "--outdir"), type = "character", default = ".", help = "Output directory, default is current directory."),
  make_option(c("-c", "--cancer"), type = "character", default = "LUAD", help = "Cancer type, default is LUAD.")
)

# 解析命令行参数
parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

# 查询并下载指定癌症类型的临床数据
query <- GDCquery(
  project = paste0("TCGA-", args$cancer),
  data.category = "Clinical",
  data.type = "Clinical Data"
)

GDCdownload(query)
clinical_data <- GDCprepare_clinic(query, clinical.info = "patient")

# 提取感兴趣的列
metadata <- clinical_data %>%
  dplyr::select(sample_id = submitter_id, barcode = bcr_patient_barcode, days_to_collection, initial_weight, state) %>%
  mutate(sample_type = "Primary solid Tumor", shortLetterCode = "TP", definition = "Primary solid Tumor", sample_type_id = 1)

# 创建输出目录（如果不存在）
if (!dir.exists(args$outdir)) {
  dir.create(args$outdir)
}

# 保存 metadata 到 CSV 文件
output_file <- file.path(args$outdir, paste0(args$cancer, "_metadata.csv"))
write.table(metadata, file = output_file, sep = ",", col.names = TRUE, row.names = FALSE, quote = FALSE)
