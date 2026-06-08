library(getopt)
library(VennDiagram)
library(Vennerable)

# 命令行参数
spec <- matrix(c(
  'help', 'h', 0, "logical", "Show help",
  'input', 'i', 1, "character", "Input file (required)",
  'output', 'o', 1, "character", "Output directory (default: current dir)",
  'name', 'n', 1, "character", "Output file prefix (default: demo)"
), byrow = TRUE, ncol = 5)

opt <- getopt(spec)
if (!is.null(opt$help) || is.null(opt$input)) {
  cat(getopt(spec, usage = TRUE))
  q(status = 1)
}

opt$output <- if (is.null(opt$output)) getwd() else opt$output
opt$name <- if (is.null(opt$name)) "demo" else opt$name

# opt$input = "/share/nas1/wanghj/project/zx-20250421-195_ref_21insect/venn/venn_result/group_6_7_up.txt"
# 读取数据并转换为列表
mydata <- read.delim(opt$input, header = TRUE, check.names = FALSE, na.strings = "", sep = "\t")
mydata <- mydata[, colSums(is.na(mydata)) < nrow(mydata)]
if (ncol(mydata) == 2) {
  mydata <- mydata[, c(2, 1)]
}
head(mydata)

data_list <- apply(mydata, 2, na.omit)
infile_num <- length(data_list)

# 检查分组数量
if (infile_num > 9) stop("Error: Maximum 9 groups supported.")

# 保存交集数据到文件
get_data_list <- function(data_list, out_file) {
  uniq_all_id <- unique(unlist(data_list))
  uniq_all_id <- uniq_all_id[uniq_all_id != ""]
  aa <- matrix(NA, nrow = length(uniq_all_id), ncol = length(data_list) + 1)
  aa[, 1] <- uniq_all_id
  for (i in 1:length(data_list)) {
    aa[, i + 1] <- ifelse(uniq_all_id %in% data_list[[i]], uniq_all_id, "-")
  }
  colnames(aa) <- c("all_deg_id", names(data_list))
  write.table(aa, file = out_file, quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)
}
get_data_list(data_list, paste0(opt$output, "/", opt$name, ".xls"))

# 统一绘图函数
draw_venn <- function(data_list, file_name, n_sets) {
  colors <- c("deeppink", "lightpink", "peachpuff2", "khaki1", "darkseagreen2")[1:n_sets]
  cat_colors <- c("dodgerblue", "darkorchid1", "seagreen3", "red", "goldenrod1")[1:n_sets]
  
  venn_plot <- venn.diagram(
    x = data_list,
    filename = NULL,
    fill = colors,
    alpha = 0.5,
    cex = 1.6,
    cat.cex = 1.3,
    cat.col = cat_colors,
    cat.dist = rep(0.05, n_sets),  # 防止名称溢出
    ext.text = F,              # 长名称延伸到外部
    ext.dist = 0.2,              # 外部名称距离
    margin = 0.15,                # 整体边距
    lwd = 1,                    # 边框线宽
	col = cat_colors,
	lty = "solid",      # 线条样式，
    fontfamily = "sans",
    cat.fontfamily = "sans"
  )
  
  # 保存 PDF
  pdf(paste0(file_name, ".pdf"), width = 10, height = 10)
  grid.draw(venn_plot)
  dev.off()
  
  # 保存 PNG
  png(paste0(file_name, ".png"), width = 3000, height = 3000, res = 300)
  grid.draw(venn_plot)
  dev.off()
}

# 根据分组数量绘图
file_name <- paste0(opt$output, "/", opt$name)
if (infile_num <= 5) {
  draw_venn(data_list, file_name, infile_num)
} else {
  data <- Venn(data_list)
  pdf(paste0(file_name, ".pdf"), width = 10, height = 10)
  plot(data, doWeight = FALSE, type = ifelse(infile_num == 4, "ellipses", "circles"))
  dev.off()
  png(paste0(file_name, ".png"), width = 3000, height = 3000, res = 300)
  plot(data, doWeight = FALSE, type = ifelse(infile_num == 4, "ellipses", "circles"))
  dev.off()
}