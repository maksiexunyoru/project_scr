library(optparse)
library(survival)
library(ggplot2)
library(dplyr)
library(tibble)
library(survival)
library(survminer)
# 定义命令行参数
option_list <- list(
    make_option("--input",
        dest = "input_file", type = "character",
        help = "input file path"
    ),
    make_option("--survival",
        dest = "survival_file", type = "character",
        help = "survival file path"
    ),
    make_option("--output",
        dest = "output_file", type = "character",
        help = "output file path"
    ),
    make_option("--title",
        dest = "title", type = "character",
        help = "plot title"
    ),
    make_option("--x_axis",
        dest = "x_axis", type = "character",
        help = "x-axis label"
    ),
    make_option("--y_axis",
        dest = "y_axis", type = "character",
        help = "y-axis label"
    )
)

# 解析命令行参数
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)
setwd('/share/nas1/wanghj/person/cancer/ann/TCGA-LUAD_designation_gene')
opt$input_file <- "filtered_gene_expression.tsv"
opt$survival_file <- "metadata_survival_time.tsv"
opt$output_file <- "merge.csv"
opt$title <- "Survival Analysis Plot"
opt$x_axis <- "Time (days)"
opt$y_axis <- "Survival Probability"

cell_type_data <- read.table(opt$input_file, sep = "\t", stringsAsFactors = FALSE)
survival_data <- read.table(opt$survival_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
survival_data <- survival_data[, c("barcode", "TIME", "EVENT")]
cell_type_data <- t(cell_type_data)
cell_type_data[1, 1] <- "barcode"

colnames(cell_type_data) <- as.character(cell_type_data[1, ])
cell_type_data <- cell_type_data[-1, ]

# 合并数据
merged_data <- merge(survival_data, cell_type_data, by = "barcode", header = TRUE)
write.table(merged_data, opt$output_file, sep = "\t",quote = FALSE, row.names = FALSE)




library(gridExtra)






# 加载必要的包
library(survival)
library(survminer)

# 从文件中读取数据
data <- read.csv( opt$output_file, header = TRUE, sep = "\t")

num_cell_types <- ncol(data) - 3

# 循环绘制每个细胞类型的生存分析图
for (i in 4:(3 + num_cell_types)) {
    # 提取细胞类型名称
    cell_type <- colnames(data)[i]

    # 检查数据集列名
    if (is.null(cell_type)) {
        cat("The column name at index", i, "is NULL. Skipping this iteration...\n")
        next
    }

    # 创建生存对象
    survival_obj <- Surv(data$TIME, data$EVENT)

    # 将细胞类型数据分为高风险和低风险组
    median_value <- median(data[, cell_type], na.rm = TRUE)
    data$RiskGroup <- ifelse(data[, cell_type] > median_value, "High", "Low")

    # 拟合Kaplan-Meier生存曲线
    km_fit <- survfit(survival_obj ~ data$RiskGroup)

    # 使用ggsurvplot绘制生存曲线
    plot <- ggsurvplot(km_fit,
        data = data,
        risk.table = TRUE,
        conf.int = TRUE,
        pval = TRUE,
        pval.coord = c(0.7, 0.1),
        risk.table.title = "Number at risk",
        risk.table.height = 0.25,
        risk.table.y.text.col = TRUE,
        ggtheme = theme_bw(),
        palette = c("dodgerblue", "firebrick"),
        legend.title = "Risk Group",
        legend.labs = c("High", "Low")
    )

    # 修改表格样式和标题
    plot$plot <- plot$plot +
        theme(
            axis.text.y = element_text(size = 8, color = "black"),
            axis.text.x = element_text(size = 8, color = "black"),
            legend.title = element_text(size = 12, face = "bold"),
            legend.text = element_text(size = 12),
            plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
            plot.subtitle = element_text(size = 12, hjust = 0.5)
        ) +
        labs(
            title = cell_type,
            subtitle = "High risk (blue) vs. Low risk (red)"
        ) +
        theme(
            plot.title.position = "plot",
            legend.position = "bottom"
        )

    # 添加中位生存时间线
    median_surv_time <- median(with(km_fit, time[time > 0]))
    plot$table <- plot$table +
        geom_vline(xintercept = median_surv_time, linetype = "dashed", color = "darkgreen")

    # 将绘制的生存分析图保存为文件
    ggsave(
        filename = paste("survival_analysis_", cell_type, ".png", sep = ""),
        plot = plot$plot, path = "/share/nas1/wanghj/person/cancer/ann/TCGA-LUAD_designation_gene/plot"
    )
    ggsave(
        filename = paste("survival_analysis_", cell_type, ".pdf", sep = ""),
        plot = plot$plot, path = "/share/nas1/wanghj/person/cancer/ann/TCGA-LUAD_designation_gene/plot"
    )

    png(filename = paste0("/share/nas1/wanghj/person/cancer/ann/TCGA-LUAD_designation_gene/plot/survival_analysis_withtable", cell_type, ".png"))
    print(plot)
    dev.off()
    pdf_filename = paste0("/share/nas1/wanghj/person/cancer/ann/TCGA-LUAD_designation_gene/plot/survival_analysis_withtable", cell_type, ".pdf")
    pdf(file = pdf_filename)
    print(plot)
    dev.off()
}































library(survival)
library(survminer)
library(gridExtra)
# 从文件中读取数据
data <- read.csv("/share/nas5/wanghj/person/cancer/ann/TCGA-LUAD/03.DDR_Subtype/immu/merge.csv", header = TRUE, sep = "\t")


# 提取细胞类型名称
cell_type <- "B.cells.naive"

# 将细胞类型数据分为高风险和低风险组


# 自定义函数，用于计算p值
calculate_p_value <- function(cutoff, data, cell_type) {
    data$RiskGroup <- ifelse(data[[cell_type]] > cutoff, "High", "Low")
    cox_model <- coxph(survival_obj ~ data$RiskGroup)
    summary(cox_model)$sctest[3]
}

# 在循环中添加以下代码
best_cutoff <- -1
best_p_value <- 1

# 尝试从0.1到0.9的分位数，以查找最佳分割点
for (q in seq(0.1, 0.9, by = 0.1)) {
    cutoff <- quantile(data[[cell_type]], q, na.rm = TRUE)
    p_value <- calculate_p_value(cutoff, data, cell_type)

    if (p_value < best_p_value) {
        best_p_value <- p_value
        best_cutoff <- cutoff
    }
}
best_cutoff
p_value
# 如果找到了最佳分割点，将数据分为高风险和低风险组
if (best_cutoff != -1) {
    data$RiskGroup <- ifelse(data[[cell_type]] > best_cutoff, "High", "Low")
}

# 创建生存对象
survival_obj <- Surv(data$TIME, data$EVENT)

# 拟合Cox比例风险回归模型
km_fit <- survfit(survival_obj ~ data$RiskGroup)

ggsurvplot(km_fit,
    data = data,
    surv.median.line = "hv",
    conf.int = TRUE,
    pval = TRUE,
    risk.table = TRUE
)























library(survival)
library(survminer)
library(gridExtra)
library(gtable)

# 从文件中读取数据
data <- read.csv("/share/nas5/wanghj/person/cancer/ann/TCGA-LUAD/03.DDR_Subtype/immu/merge.csv", header = TRUE, sep = "\t")
data <- data[, colSums(data != 0) != 0]
# 提取细胞类型名称

cell_types <- colnames(data)[-(1:3)]

for (cell_type in cell_types) {
    # 自定义函数，用于计算p值
    calculate_p_value <- function(cutoff, data, cell_type) {
        data$RiskGroup <- ifelse(data[[cell_type]] > cutoff, "High", "Low")
        cox_model <- coxph(survival_obj ~ data$RiskGroup)
        summary(cox_model)$sctest[3]
    }

    # 在循环中添加以下代码
    best_cutoff <- -1
    best_p_value <- 1

    # 尝试从0.1到0.9的分位数，以查找最佳分割点
    for (q in seq(0.1, 0.9, by = 0.1)) {
        cutoff <- quantile(data[[cell_type]], q, na.rm = TRUE)
        p_value <- calculate_p_value(cutoff, data, cell_type)

        if (p_value < best_p_value) {
            best_p_value <- p_value
            best_cutoff <- cutoff
        }
    }

    # 如果找到了最佳分割点，将数据分为高风险和低风险组
    if (best_cutoff != -1) {
        data$RiskGroup <- ifelse(data[[cell_type]] > best_cutoff, "High", "Low")
    }

    # 创建生存对象
    survival_obj <- Surv(data$TIME, data$EVENT)

    # 拟合Cox比例风险回归模型
    km_fit <- survfit(survival_obj ~ data$RiskGroup)

    # 绘制生存分析图
    plot <- ggsurvplot(km_fit,
        data = data,
        surv.median.line = "hv",
        conf.int = TRUE,
        pval = TRUE,
        risk.table = TRUE,
        risk.table.y.text.col = TRUE,
        risk.table.y.text = FALSE,
        legend.labs = c("High", "Low")
    )

    # 保存生存分析图和风险表
    g <- arrangeGrob(plot$plot, plot$table, ncol = 1)
    ggsave(paste0("/share/nas5/wanghj/person/cancer/ann/TCGA-LUAD/03.DDR_Subtype/immu/plot/", cell_type, ".png"), g)
}
