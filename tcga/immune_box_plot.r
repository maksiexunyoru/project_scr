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

parser <- ArgumentParser(description = "immune box plot : https://www.omicsclass.com/article/1497")

parser$add_argument("-i", "--input",
    type = "character", required = T,
    help = "input immune result file[required]",
    metavar = "filepath"
)

parser$add_argument("-m", "--metadata",
    type = "character", required = T,
    help = "input metadata file path[required]",
    metavar = "filepath"
)
parser$add_argument("-g", "--group",
    type = "character", required = T,
    help = "group name from metadata to test[required]",
    metavar = "group"
)
parser$add_argument("-b", "--groupby",
    type = "character", required = F, default = NULL,
    help = "main group name from metadata to subset [default NULL]",
    metavar = "groupby"
)
parser$add_argument("-p", "--palette",
    type = "character", required = F, default = "lancet",
    help = "fill palette in ggsci : eg npg lancet... for more info:https://nanx.me/ggsci/articles/ggsci.html [default lancet]",
    metavar = "palette"
)
parser$add_argument("-G", "--geom",
    type = "character", nargs = "+", required = F, default = "boxplot",
    help = "set type  of plot: boxplot, point, violin, splitviolin  [default=boxplot]",
    metavar = "geom"
)
parser$add_argument("-T", "--title",
    type = "character", default = "imm",
    help = "the label for main title [optional, default: 'imm']",
    metavar = "title"
)
parser$add_argument("-x", "--xlab",
    type = "character", required = F, default = "cell type",
    help = "input xlab [default cell type]",
    metavar = "xlab"
)
parser$add_argument("-y", "--ylab",
    type = "character", required = F, default = "fraction",
    help = "input ylab [default fraction]",
    metavar = "ylab"
)
parser$add_argument("-o", "--outdir",
    type = "character", default = getwd(),
    help = "output file directory [default cwd]",
    metavar = "path"
)
parser$add_argument("-n", "--name",
    type = "character", default = "demo",
    help = "out file name prefix [default demo]",
    metavar = "prefix"
)
parser$add_argument("-H", "--height",
    type = "double", default = 5,
    help = "the height of pic   inches  [default 5]",
    metavar = "number"
)
parser$add_argument("-W", "--width",
    type = "double", default = 8,
    help = "the width of pic   inches [default 8]",
    metavar = "number"
)

opt <- parser$parse_args()

if (!file.exists(opt$outdir)) {
    if (!dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)) {
        stop(paste("dir.create failed: outdir=", opt$outdir, sep = ""))
    }
}

# 包的加载

package_list <- c("tidyverse", "reshape2", "RColorBrewer", "ggsci")
# 判断R包加载是否成功如果加载不成功自动安装
for (p in package_list) {
    if (!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))) {
        install.packages(p, warn.conflicts = FALSE)
        suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
    }
}
############################################# 3

GeomSplitViolin <- ggproto("GeomSplitViolin", GeomViolin, draw_group = function(self, data, ..., draw_quantiles = NULL) {
    data <- transform(data, xminv = x - violinwidth * (x - xmin), xmaxv = x + violinwidth * (xmax - x))
    grp <- data[1, "group"]
    newdata <- plyr::arrange(transform(data, x = if (grp %% 2 == 1) xminv else xmaxv), if (grp %% 2 == 1) y else -y)
    newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
    newdata[c(1, nrow(newdata) - 1, nrow(newdata)), "x"] <- round(newdata[1, "x"])
    if (length(draw_quantiles) > 0 & !scales::zero_range(range(data$y))) {
        stopifnot(all(draw_quantiles >= 0), all(draw_quantiles <= 1))
        quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
        aesthetics <- data[rep(1, nrow(quantiles)), setdiff(names(data), c("x", "y")), drop = FALSE]
        aesthetics$alpha <- rep(1, nrow(quantiles))
        both <- cbind(quantiles, aesthetics)
        quantile_grob <- GeomPath$draw_panel(both, ...)
        ggplot2:::ggname("geom_splitviolin", grid::grobTree(GeomPolygon$draw_panel(newdata, ...), quantile_grob))
    } else {
        ggplot2:::ggname("geom_splitviolin", GeomPolygon$draw_panel(newdata, ...))
    }
})

geom_splitviolin <- function(mapping = NULL, data = NULL, colour = NA, stat = "ydensity", position = "identity", ..., draw_quantiles = NULL, trim = TRUE, scale = "area", na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
    layer(data = data, mapping = mapping, stat = stat, geom = GeomSplitViolin, position = position, show.legend = show.legend, inherit.aes = inherit.aes, params = list(trim = trim, colour = colour, scale = scale, draw_quantiles = draw_quantiles, na.rm = na.rm, ...))
}

#######################################################


immune.mat <- read.table(opt$input, header = T, row.names = 1, check.names = F, stringsAsFactors = F, sep = "\t")

immune.mat <- immune.mat[!rownames(immune.mat) %in% c("P-value", "Correlation", "RMSE"), ]


cell_type <- rownames(immune.mat)


immune.mat <- t(immune.mat)

metadata <- read.table(opt$metadata, header = T, row.names = 1, check.names = F, stringsAsFactors = F, sep = "\t", comment.char = "")

metadata <- metadata[rownames(immune.mat), ]
mydata <- cbind(immune.mat, metadata)

# mydata<-mydata[,c(cell_type,opt$group)]

mydata$barcode <- row.names(mydata)

df <- mydata %>% gather(cell_type, value, all_of(cell_type))

# head(df)

groupby <- NULL

if (!is.null(opt$groupby)) {
    groupby <- paste0(".~", opt$groupby)
}








p <- qplot(
    data = df, x = cell_type, y = value, fill = get(opt$group),
    main = opt$title,
    xlab = opt$xlab,
    geom = opt$geom,
    ylab = opt$ylab
) + labs(fill = opt$group) +
    get(paste0("scale_fill_", opt$palette))() +
    facet_grid(groupby) +
    theme_bw() + theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(colour = "black"),
        panel.border = element_rect(colour = "black"),
        legend.key = element_blank(),
        plot.title = element_text(hjust = 0.5)
    )


# if("splitviolin" %in% opt$geom ){
#
#   if(is.null(opt$groupby)){
#     print(opt$group)
#     summary_data <- df %>%
#       group_by(cell_type,.data[[opt$group]] ) %>%
#       summarise(
#         mean = mean(value),
#         min = mean(value) - qnorm(0.975)*sd(value)/sqrt(n()),
#         max = mean(value) + qnorm(0.975)*sd(value)/sqrt(n()),.groups = 'drop'
#       )
#    p= p+geom_pointrange(
#       data = summary_data,
#       aes(cell_type, mean, ymin=min, ymax=max),
#       shape = 20,
#       colour = "black",
#       alpha = 0.8,
#       #size=0.5,
#       position = position_dodge(width = 0.2)
#     )
#   } else{
#     summary_data <- df %>%
#       group_by(cell_type,.data[[opt$groupby]],.data[[opt$group]] ) %>%
#       summarise(
#         mean = mean(value),
#         min = mean(value) - qnorm(0.975)*sd(value)/sqrt(n()),
#         max = mean(value) + qnorm(0.975)*sd(value)/sqrt(n()),.groups = 'drop'
#       )
#    p= p+geom_pointrange(
#       data = summary_data,
#       aes(cell_type, mean, ymin=min, ymax=max,group=!!(opt$groupby)),
#       shape = 20,
#       colour = "black",
#       alpha = 0.8,
#       #size=0.5,
#       position = position_dodge(width = 0.2)
#     )
#   }
#
#
# }



png(filename = paste0(opt$outdir, "/", opt$name, ".", opt$geom, ".png"), height = opt$height * 300, width = opt$width * 300, res = 300, units = "px")
print(p)
dev.off()
pdf(file = paste0(opt$outdir, "/", opt$name, ".", opt$geom, ".pdf"), height = opt$height, width = opt$width)
print(p)
dev.off()
