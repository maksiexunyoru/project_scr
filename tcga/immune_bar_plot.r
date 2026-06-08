#!/usr/bin/Rscript

############################################################################
# 北京组学生物科技有限公司
# author huangls
# date 2021.05.20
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

parser <- ArgumentParser(description = "immune  bar plot : https://www.omicsclass.com/article/1491")

parser$add_argument("-i", "--input",
    type = "character", required = T,
    help = "input the immune martix [required]",
    metavar = "filepath"
)
parser$add_argument("-t", "--title",
    type = "character", required = F, default = "cell type",
    help = "input legend tittle name [default cell type]",
    metavar = "title"
)
parser$add_argument("-a", "--xlab",
    type = "character", required = F, default = "sample",
    help = "input xlab [default sample]",
    metavar = "xlab"
)
parser$add_argument("-b", "--ylab",
    type = "character", required = F, default = "fraction",
    help = "input ylab [default fraction]",
    metavar = "ylab"
)
parser$add_argument("-m", "--metadata",
    type = "character", required = F, default = NULL,
    help = "input metadata file [default NULL]",
    metavar = "metadata"
)
parser$add_argument("-g", "--group",
    type = "character", required = F, nargs = "+", default = NULL,
    help = "name of group order [default NULL]",
    metavar = "group"
)
parser$add_argument("-x", "--no.xaxis",
    action = "store_true",
    help = "not show x axis sample name  [default False]"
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
    type = "double", default = 7,
    help = "the height of pic   inches  [default 7]",
    metavar = "height"
)
parser$add_argument("-W", "--width",
    type = "double", default = 12,
    help = "the width of pic   inches [default 12]",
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


# require(ggplot2)
# library(reshape2)
# require(RColorBrewer)
# library("stringr")

# 包的加载

package_list <- c("tidyverse", "reshape2", "RColorBrewer")
# 判断R包加载是否成功如果加载不成功自动安装
for (p in package_list) {
    if (!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))) {
        install.packages(p, warn.conflicts = FALSE)
        suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
    }
}

# package_list <- c("GSVA","limma","GSEABase","cmapR")
#
# for(p in package_list){
#   if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install(p)
#     suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
#   }
# }



#-----------------------------------------------------------------
# reading data
#-----------------------------------------------------------------
# reading data
# 注意跳过第一行：skip=1
df <- read.table(opt$input, sep = "\t", header = TRUE, check.names = FALSE, comment.char = "", row.names = 1)

df <- df[!rownames(df) %in% c("P-value", "Correlation", "RMSE"), ]


# if(all(apply(df,2,sum)==1) ==TRUE){
#
# }else{
#
#   col.sum=apply(df,2,sum)
#   df=t(t(df)/col.sum)
#
# }

df$cell_type <- row.names(df)
# 排序

if (ncol(df) > 2) {
    odf <- df[order(rowSums(sapply(df[, 1:(ncol(df) - 1)], as.double)), decreasing = T), ]
} else {
    odf <- df[order(df[, 2], decreasing = T), ]
}

myorder <- rownames(odf)

cell_type <- rownames(odf)

# 指定柱状图中分类顺序



myorder <- setdiff(myorder, c("uncharacterized cell"))



mdf <- melt(odf, id.vars = "cell_type")
colnames(mdf) <- c("cell_type", "sample", "value")


mycol <- c(brewer.pal(7, "Set2"), rev(brewer.pal(8, "Set1")), brewer.pal(8, "Set3"), brewer.pal(12, "Paired"), brewer.pal(8, "Dark2"), brewer.pal(7, "Accent"))

if ("uncharacterized cell" %in% cell_type) {
    cell_type <- factor(cell_type, levels = c("uncharacterized cell", rev(myorder)), ordered = T)
    mycol <- c(mycol[1:(length(cell_type) - 1)], "gray")
} else {
    cell_type <- factor(cell_type, levels = c(rev(myorder)), ordered = T)
}

# 按照分组进行绘图，方便输出


if (!is.null(opt$metadata) & !is.null(opt$group)) {
    metadata <- read.table(opt$metadata, check.names = F, comment.char = "", sep = "\t", header = T, row.names = 1)
    metadata <- metadata[unique(mdf$sample), ]
    for (g in opt$group) {
        order_index <- order(metadata[, g], rownames(metadata))
        sam_order <- rownames(metadata)[order_index]

        mdf$sample <- factor(mdf$sample, levels = sam_order, order = T)

        p <- ggplot(mdf, aes(sample, as.double(value))) +
            geom_bar(aes(fill = cell_type), stat = "identity", width = 1) +
            scale_fill_manual(values = mycol, name = opt$title) +
            labs(y = opt$ylab, x = opt$xlab, fill = opt$title) +
            # coord_cartesian(ylim = c(0, 1),expand = FALSE)
            coord_cartesian(expand = FALSE)
        p <- p + theme_classic() + theme(
            # 	panel.grid=element_blank(),
            axis.text.x = element_text(colour = "black", angle = 45, hjust = 1), axis.text.y = element_text(colour = "black")
        ) +
            theme(legend.key = element_blank())

        if (opt$no.xaxis) {
            p <- p + theme(axis.text.x = element_blank()) + theme(axis.ticks.x = element_blank())
        }




        pdf(file = paste(opt$outdir, "/", opt$name, "_", g, "_ordered.pdf", sep = ""), height = opt$height, width = opt$width)
        print(p)
        dev.off()
        png(filename = paste(opt$outdir, "/", opt$name, "_", g, "_ordered.png", sep = ""), height = opt$height * 300, width = opt$width * 300, res = 300, units = "px")
        print(p)
        dev.off()
    }
} else {
    p <- ggplot(mdf, aes(sample, as.double(value))) +
        geom_bar(aes(fill = cell_type), stat = "identity", width = 1) +
        scale_fill_manual(values = mycol, name = opt$title) +
        labs(y = opt$ylab, x = opt$xlab, fill = opt$title) +
        # coord_cartesian(ylim = c(0, 1),expand = FALSE)
        coord_cartesian(expand = FALSE)
    p <- p + theme_classic() + theme(
        # 	panel.grid=element_blank(),
        axis.text.x = element_text(colour = "black", angle = 45, hjust = 1), axis.text.y = element_text(colour = "black")
    ) +
        theme(legend.key = element_blank())
    if (opt$no.xaxis) {
        p <- p + theme(axis.text.x = element_blank()) + theme(axis.ticks.x = element_blank())
    }
    pdf(file = paste(opt$outdir, "/", opt$name, ".pdf", sep = ""), height = opt$height, width = opt$width)
    print(p)
    dev.off()
    png(filename = paste(opt$outdir, "/", opt$name, ".png", sep = ""), height = opt$height * 300, width = opt$width * 300, res = 300, units = "px")
    print(p)
    dev.off()
}
