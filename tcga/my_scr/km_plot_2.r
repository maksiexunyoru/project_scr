#!/usr/bin/Rscript

# 设置镜像
local({
  r <- getOption("repos")
  r["CRAN"] <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"
  options(repos = r)
})

# 安装bioconductor常用包
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")

p <- "argparse"
if (!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))) {
  install.packages(p, warn.conflicts = FALSE)
  suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
}

test5 <- ArgumentParser(description = "KM plot")
test5$add_argument("-m", "--metadata",
  type = "character", required = F,
  help = "input the path to the clinical information file containing survival data[required]", metavar = "metadata"
)
test5$add_argument("--surv_cut",
  action = "store_true",
  help = "Whether to group by surv_cutpoint function[optional,default:False]"
)
test5$add_argument("--median_cut",
  action = "store_true",
  help = "Whether to group by median[optional,default:False]"
)
test5$add_argument("-l", "--log2",
  action = "store_true",
  help = "Whether to do the log2 transformation of a continuous variable[default FALSE]"
)
test5$add_argument("-t", "--time",
  type = "character", default = "OS_Time",
  help = "Specifies the column name for the lifetime[optional,default:OS_Time]", metavar = "time"
)
test5$add_argument("-s", "--status",
  type = "character", default = "OS_Status",
  help = "Specifies the survival event column name[optional,default:OS_Status]", metavar = "status"
)
test5$add_argument("-g", "--group",
  type = "character", default = "m6acluster",
  help = "Specifies the column name that contains grouping information[optional,default:m6acluster]", metavar = "group"
)
test5$add_argument("-n", "--name",
  type = "character", default = "group",
  help = "The column name of the sample grouping information after the samples are grouped according to continuous variables[optional,default:group]", metavar = "name"
)
test5$add_argument("-y", "--ylab",
  type = "character", default = "Overall survival",
  help = "Image y axis name[optional,default:Overall survival]", metavar = "ylab"
)
test5$add_argument("-H", "--height",
  type = "double", default = 6,
  help = "the height of dumbbell plot[optional,default 6]"
)
test5$add_argument("-W", "--width",
  type = "double", default = 8,
  help = "the width of dumbbell plot[optional,default 8]"
)
test5$add_argument("-o", "--outdir",
  type = "character", default = getwd(),
  help = "output file directory[optional,default cwd]", metavar = "outdir"
)
test5$add_argument("-p", "--prefix",
  type = "character", default = "m6a",
  help = "out file name prefix[optional,default m6a]", metavar = "prefix"
)
opt <- test5$parse_args()

if (!file.exists(opt$outdir)) {
  if (!dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)) {
    stop(paste("dir.create failed: outdir=", opt$outdir, sep = ""))
  }
}

# 包的加载
package_list <- c("survminer", "survival")
# 判断R包加载是否成功如果加载不成功自动安装
for (p in package_list) {
  if (!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))) {
    install.packages(p, warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}


# opt$metadata <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/output_file_2.txt"
opt$metadata <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/output_file.txt"

opt$time <- "TIME"
opt$status <- "EVENT"
# opt$outdir <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/outdir_2"
opt$outdir <- "/share/nas5/wanghj/person/cancer/ann/ann2/03.TIME/tmb/outdir"

clin <- read.table(opt$metadata, sep = "\t", header = T, check.names = F)
num_cell_types <- ncol(clin) - 3
num_cell_types
# 循环绘制每个细胞类型的生存分析图
for (i in 4:(3 + num_cell_types)) {
  name_1 <- colnames(clin)[i]
  name_1
  opt$group <- name_1
  opt$prefix <- name_1

  if (opt$log2) {
    clin[, opt$group] <- log2(clin[, opt$group] + 1)
  }

  if (opt$surv_cut) {
    res.cut <- surv_cutpoint(clin, time = opt$time, event = opt$status, variables = opt$group)
    res.cat <- surv_categorize(res.cut)
    time <- res.cat[, opt$time]
    status <- res.cat[, opt$status]
    group <- res.cat[, opt$group]
    fit <- survfit(Surv(time, status) ~ group, data = res.cat)
    p <- ggsurvplot(fit, data = clin, pval = T, ylab = opt$ylab, risk.table = T)
    clin[, opt$name] <- group
    write.table(clin, file = paste(opt$outdir, "/", "metadata.tsv", sep = ""), row.names = F, col.names = T, sep = "\t", quote = F)
  } else if (opt$median_cut) {
    time <- clin[, opt$time]
    status <- clin[, opt$status]
    group <- ifelse(clin[, opt$group] > median(clin[, opt$group]), "High", "Low")
    fit <- survfit(Surv(time, status) ~ group, data = clin)
    p <- ggsurvplot(fit, data = clin, pval = T, ylab = opt$ylab, risk.table = T)
    clin[, opt$name] <- group
    write.table(clin, file = paste(opt$outdir, "/", "metadata.tsv", sep = ""), row.names = F, col.names = T, sep = "\t", quote = F)
  } else {
    time <- clin[, opt$time]
    status <- clin[, opt$status]
    group <- clin[, opt$group]
    fit <- survfit(Surv(time, status) ~ group, data = clin)
    p <- ggsurvplot(fit, data = clin, pval = T, ylab = opt$ylab, risk.table = T)
    p$plot <- p$plot +
      annotate("text", x = max(time) / 2, y = 0.8, label = opt$prefix, size = 6, fontface = "bold", color = "#000000")
  }
  output_filename <- paste(opt$outdir, "/", opt$prefix, "_km_plot", sep = "")
  output_filename <- gsub(" ", "_", output_filename)
  pdf(file = paste0(output_filename,".pdf"), height = opt$height, width = opt$width)
  print(p)
  dev.off()
  png(filename = paste0(output_filename,".png"), height = opt$height * 300, width = opt$width * 300, res = 300, units = "px")
  print(p)
  dev.off()
}

