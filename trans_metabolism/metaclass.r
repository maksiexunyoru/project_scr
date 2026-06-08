library(readxl)
library(argparser, quietly=TRUE)#参数解析器包
library(dplyr)  # 加载dplyr包 
p <- arg_parser("run PCA")
# Add command line arguments#创建命令行参数
p <- add_argument(p, "--mPOS", help="差异代谢物富集分析结果",type="character")#样本中代谢物峰面积数值
p <- add_argument(p, "--mNEG", help="差异代谢物富集分析结果",type="character")#样本中代谢物峰面积数值
p <- add_argument(p,"--output",help = "output file name",type = "character")#输出文件
p <- add_argument(p, "--dirout", help="输出文件夹 ", type="character")#分组信息所选列

# Parse the command line arguments#分析命令行参数
argv <- parse_args(p)
metapos <- argv$mPOS
metaneg <- argv$mNEG
output <- argv$output
#dirout <- argv$dirout

#if (!dir.exists(dirout)) {
#  dir.create(dirout, recursive = TRUE)  # recursive = TRUE 可创建多层文件夹
#}

# setwd('/share/nas1/wanghj/project/zx-20240531-716-1_ref_12corn/join_analysis/res/03.差异相关性分析/03.1.九象限图')
# metapos <- 'meta_CK-ZD_vs_CK-RD_pos.xlsx'
# metaneg <- 'meta_CK-ZD_vs_CK-RD_neg.xlsx'
# output <- 'CK-ZD_vs_CK-RD'


# 读取 Excel 文件

# 读取特定工作表，例如第4个工作表
#sheets <- excel_sheets(meta)
#m.data <- read_excel(meta, sheet = sheets[4])
m.datapos <- read_excel(metapos)
m.dataneg <- read_excel(metaneg)

#合并数据框
combined_data <- bind_rows(m.datapos, m.dataneg)

#selected_data <- m.datapos %>% select(one_of(colnames(combined_data)))

# 假设数据是一个数据框，提取指定列
#g.selected_columns <-data.frame( g.data[, c(1,2,6)],log_transformed_col = -log2(g.data[, 5]))  # 替换为实际列索引

#m.selected_columns <- combined_data[!is.na(combined_data[,2]) & combined_data[,4]>1 & combined_data[,6]<0.05,]
m.selected_columns <- combined_data %>%
    select(4, 5, 10, 12:21) %>%
    filter(!is.na(.[,2]) & .[,7]>1 & .[,5]<0.05)
colnames(m.selected_columns)

# m.selected_columns2 <-m.selected_columns[, c(3,12)]
m.selected_columns2 <-m.selected_columns[, c(1,3)]
colnames(m.selected_columns2) <- c("Name","Class")
#提取富集通路交集
#merged_data <- merge(g.selected_columns,m.selected_columns, by = "pathway")

# 输出到新文件
write.table(m.selected_columns2, paste("metaclass.",output,".xls",sep=""),sep=",", row.names = FALSE)
