#!/usr/bin/Rscript

############################################################################
# 北京组学生物科技有限公司
# author huangls
# date 2021.05.23
# version 1.0
# 学习R课程：
# R 语言入门与基础绘图：
# https://zzw.h5.xeknow.com/s/2G8tHr
# R 语言绘图ggplot2等等：
# https://zzw.h5.xeknow.com/s/26edpc

###############################################################################################



# 设置镜像，
local({
  r <- getOption("repos")
  r["CRAN"] <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"
  options(repos = r)
})



# 2 安装bioconductor常用包
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")



p <- "argparse"

if (!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))) {
  install.packages(p, warn.conflicts = FALSE)
  suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
}

parser <- ArgumentParser(description = "t-Distributed Stochastic Neighbor Embedding t-SNE analysis: https://www.omicsclass.com/article/1498")

parser$add_argument("-i", "--input",
  type = "character", required = T,
  help = "input the dataset martix [required]",
  metavar = "filepath"
)
parser$add_argument("-m", "--metadata",
  type = "character", required = T,
  help = "input metadata file path[required]",
  metavar = "metadata"
)
parser$add_argument("-d", "--dims",
  type = "integer", required = F, default = 2,
  help = "set   Output dimensionality [default=2]",
  metavar = "dims"
)
parser$add_argument("-p", "--perplexity",
  type = "integer", required = F, default = 50,
  help = "Perplexity parameter (should not be bigger than 3 * perplexity < nrow(X) - 1, see details for interpretation) [default 50]",
  metavar = "perplexity"
)
parser$add_argument("--theta",
  type = "double", required = F, default = 0.5,
  help = "Speed/accuracy trade-off (increase for less accuracy), set to 0.0 for exact TSNE [default 0.5]",
  metavar = "theta"
)
parser$add_argument("-M", "--initial_dims",
  type = "integer", required = F, default = 50,
  help = "the number of dimensions that should be retained in the initial PCA step [default 50]",
  metavar = "initial_dims"
)
parser$add_argument("-T", "--top",
  type = "integer", required = F, default = NULL,
  help = "select top gene to analysis [default NULL]",
  metavar = "top"
)
parser$add_argument("-g", "--group",
  type = "character", required = T,
  help = "input group id in metadata file to fill color[required]",
  metavar = "group"
)
parser$add_argument("-s", "--size",
  type = "integer", required = F, default = 3,
  help = "point size [optional, default: 3]",
  metavar = "size"
)
parser$add_argument("-a", "--alpha",
  type = "double", default = 1,
  help = "point transparency [0-1] [optional, default: 1]",
  metavar = "alpha"
)
parser$add_argument("-e", "--ellipse",
  action = "store_true",
  help = "whether draw ellipse [optional, default: False]"
)
parser$add_argument("-L", "--label",
  action = "store_true",
  help = "whether show pionts sample name [optional, default: False]"
)
parser$add_argument("-X", "--x.lab",
  type = "character", default = "t-SNE1",
  help = "the label for x axis [optional, default: t-SNE1]",
  metavar = "x.lab"
)
parser$add_argument("-Y", "--y.lab",
  type = "character", default = "t-SNE2",
  help = "the label for y axis [optional, default: t-SNE2]",
  metavar = "y.lab"
)
parser$add_argument("-t", "--title",
  type = "character", default = "t-SNE",
  help = "the label for main title [optional, default: t-SNE]",
  metavar = "title"
)
parser$add_argument("-o", "--outdir",
  type = "character", default = getwd(),
  help = "output file directory [default cwd]",
  metavar = "outdir"
)
parser$add_argument("-n", "--name",
  type = "character", default = "demo",
  help = "out file name prefix [default demo]",
  metavar = "prefix"
)
parser$add_argument("-H", "--height",
  type = "double", default = 5,
  help = "the height of pic   inches  [default 5]",
  metavar = "height"
)
parser$add_argument("-W", "--width",
  type = "double", default = 5,
  help = "the width of pic   inches [default 5]",
  metavar = "width"
)
opt <- parser$parse_args()

# parser$print_help()
# set some reasonable defaults for the options that are needed,
# but were not specified.
if (!file.exists(opt$outdir)) {
  if (!dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)) {
    stop(paste("dir.create failed: outdir=", opt$outdir, sep = ""))
  }
}



# 包的加载

package_list <- c("tidyverse", "reshape2", "RColorBrewer", "Rtsne")
# 判断R包加载是否成功如果加载不成功自动安装
for (p in package_list) {
  if (!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))) {
    install.packages(p, warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

# package_list <- c("GSVA","limma","GSEABase","cmapR","ConsensusClusterPlus")
#
# for(p in package_list){
#   if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install(p)
#     suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
#   }
# }



mycolorc <- list(
  brewer.pal(5, "Blues"),
  brewer.pal(5, "BuGn"),
  brewer.pal(5, "BuPu"),
  brewer.pal(5, "Oranges"),
  brewer.pal(5, "Reds"),
  brewer.pal(5, "Greys")
)
mycolor <- c(
  brewer.pal(9, "Set1"),
  brewer.pal(8, "Set2"),
  brewer.pal(12, "Set3"),
  brewer.pal(12, "Paired"),
  brewer.pal(8, "Dark2"),
  brewer.pal(8, "Accent")
)
#-----------------------------------------------------------------
# reading data
#-----------------------------------------------------------------
# reading data
# 注意跳过第一行：skip=1
df <- read.table(opt$input, header = T, row.names = 1, check.names = F, stringsAsFactors = F, sep = "\t")

# df=df[!rownames(df)%in%c("P-value",	"Correlation",	"RMSE"),]


df <- df[rowSums(df) > 0, ]

if (!is.null(opt$top)) {
  probesetvar <- apply(df, 1, var) # 表达变化大的基因
  df <- df[order(probesetvar, decreasing = TRUE)[1:opt$top], ]
}

metadata <- read.table(opt$metadata, header = T, check.names = F, row.names = 1, stringsAsFactors = F, sep = "\t", comment.char = "")


# (nrow(data)-1)/3  perplexity

df <- t(df)

tsne <- Rtsne(df,
  dims = opt$dims,
  initial_dims = opt$initial_dims,
  perplexity = opt$perplexity,
  theta = opt$theta,
  pca = T,
  verbose = T
)


# 首先dims代表你所计算结果的维度，通常我们想要的得到的就是2。
# initial_dims是在初始PCA分析步骤中保留的数据维度，一般设置为50维，这里的维度指的是数据的列数。
# perplexity，困惑度，原本定义是“expected density”。是指我们预估每一个cluster所包含的样本数，不同的perplexity跑出来的结果有所不同。
# 接下来theta，是精确度和速度的trade-off，等于0代表执行完全精确的t-SNE(速度会很慢)。
# pca，选择T代表是否执行一个初始的PCA步骤，常规选择T。
# 最后verbose，也就是你是否显示计算的进程。
# 接下来我们看一下输出的结果。最主要的结果是tsne中包含的矩阵Y。代表我们需要的，在二维平面中显示每一个样本位置的信息。




# plot(tsne$Y,col=iris$Species,asp=1)


p.data <- as.data.frame(tsne$Y)

# p.data
rownames(p.data) <- rownames(df)
# print("aa")
metadata <- metadata[rownames(df), ]

p.data <- cbind(p.data, metadata)


write.table(p.data, file = paste(opt$outdir, "/", opt$name, ".t-SNE.tsv", sep = ""), quote = F, sep = "\t", row.names = T)




mycol <- c(brewer.pal(9, "Set1"), brewer.pal(7, "Set2"), brewer.pal(12, "Set3"), brewer.pal(12, "Paired"), brewer.pal(8, "Dark2"), brewer.pal(7, "Accent"))
shape.value <- c(15:20, 1:14, 21:25)

# 绘图
p <- ggplot(p.data, aes(x = V1, y = V2, group = get(opt$group))) +
  geom_point(aes(shape = get(opt$group), color = get(opt$group), fill = get(opt$group)), size = opt$size, alpha = opt$alpha) +
  scale_shape_manual(name = opt$group, values = shape.value) +
  scale_color_manual(name = opt$group, values = mycol) +
  scale_fill_manual(name = opt$group, values = mycol) +
  # stat_ellipse()+
  xlab(opt$x.lab) +
  ylab(opt$y.lab) +
  labs(title = opt$title) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(colour = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.border = element_rect(colour = "black"),
    legend.key = element_blank(), plot.title = element_text(hjust = 0.5)
  )
#
# ggsave(filename=paste(opt$outdir,"/",opt$name,".pdf",sep=""),plot=p)
# ggsave(filename=paste(opt$outdir,"/",opt$name,".png",sep=""),type="cairo-png",plot=p)


# 是否添加置信椭圆
if (opt$ellipse) {
  p <- p + stat_ellipse(aes(color = get(opt$group)), level = 0.68)
}
if (opt$label) {
  p <- p + geom_text_repel(label = paste(rownames(p.data)), colour = "black", size = 2)
}

pdf(file = paste(opt$outdir, "/", opt$name, ".pdf", sep = ""), height = opt$height, width = opt$width)
print(p)
dev.off()
png(filename = paste(opt$outdir, "/", opt$name, ".png", sep = ""), height = opt$height * 300, width = opt$width * 300, res = 300, units = "px")
print(p)
dev.off()
