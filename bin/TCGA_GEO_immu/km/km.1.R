#!/usr/bin/Rscript
############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.05.23
#version 1.0
#学习R课程：
#R 语言入门与基础绘图：
# https://study.163.com/course/introduction/1209073807.htm?share=1&shareId=1030291076
#R 语言绘图ggplot2等等：
# https://study.163.com/course/introduction/1006149012.htm?share=1&shareId=1030291076
###############################################################################################

#设置镜像，
local({r <- getOption("repos")  
r["CRAN"] <- "http://mirrors.tuna.tsinghua.edu.cn/CRAN/"   
options(repos=r)}) 

#2 安装bioconductor常用包
options(BioC_mirror="https://mirrors.tuna.tsinghua.edu.cn/bioconductor")

#R包
p="argparse"

#如果
if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
  install.packages(p,  warn.conflicts = FALSE)
  suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
}
#创建一个 ArgumentParser 对象
#大多数对 ArgumentParser 构造方法的调用都会使用 description= 关键字参数。
parser <- ArgumentParser(description='KM surival analysis')

parser$add_argument("-i", "--data", type="character",required=T,
                    help="input data  file  path[required]",
                    metavar="data")

parser$add_argument( "-t", "--time", type="character",required=T,
                     help="set suvival time column name [required]",
                     metavar="time")
parser$add_argument( "-e", "--event", type="character",required=T, 
                     help="set event  column name [required]",
                     metavar="event")
parser$add_argument( "-v", "--variate", type="character",nargs='+',required=T, 
                     help=" variate  for cox analysis [required]",
                     metavar="variate")
# parser$add_argument( "-P", "--predict.time", type="double",required=F, default=1000,
#                      help=" Time point of the ROC curve to select cutoff [default 1000]",
#                      metavar="predict.time")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument("-p", "--prefix", type="character", default="km",
                    help="out file name prefix [default km]",
                    metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=10,
                     help="the height of pic   inches  [default 10]",
                     metavar="height")
parser$add_argument("-W", "--width", type="double", default=6,
                    help="the width of pic   inches [default 6]",
                    metavar="width")
opt <- parser$parse_args()

#parser$print_help()
#set some reasonable defaults for the options that are needed,
#but were not specified.
if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}



#包的加载

package_list <- c("tidyverse","survival","survminer")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}

# package_list <- c("RegParallel")
# 
# for(p in package_list){
#   if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install(p)
#     suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
#   }
# }



# mycolorc=list(
#   brewer.pal(5, "Blues"),
#   brewer.pal(5, "BuGn"),
#   brewer.pal(5, "BuPu"),
#   brewer.pal(5, "Oranges"),
#   brewer.pal(5, "Reds"),
#   brewer.pal(5, "Greys"))
# mycolor=c(
#   brewer.pal(9, "Set1"),
#   brewer.pal(8, "Set2"),
#   brewer.pal(12, "Set3"),
#   brewer.pal(12, "Paired"),
#   brewer.pal(8, "Dark2"),
#   brewer.pal(8, "Accent"))
#-----------------------------------------------------------------
# reading data
#-----------------------------------------------------------------





# f=as.formula(paste0("Surv(",opt$time,",",opt$event,")~",paste(Variable,collapse="+")))
# f



#https://cran.r-project.org/web/packages/glmnet/vignettes/Coxnet.pdf

df<-read.table(opt$data,header=T,check.names = F,row.names=1,stringsAsFactors = F,sep="\t",comment.char = "")


f=paste0("Surv(",opt$time,",",opt$event,")~",paste(opt$variate,collapse = "+"))


fit <- survfit(eval(parse(text = f)), data = df)
#print(fit)

# Summary of survival curves
#summary(fit)
# Access to the sort summary table
#summary(fit)$table

d <- data.frame(time = fit$time,
                n.risk = fit$n.risk,
                n.event = fit$n.event,
                n.censor = fit$n.censor,
                surv = fit$surv,
                upper = fit$upper,
                lower = fit$lower
)
#head(d)
#Log-Rank test comparing survival curves: survdiff()
#surv_diff <- survdiff(as.formula(f), data = df)
#surv_diff

write.table(f, file = paste(opt$outdir,"/",opt$prefix,".km.tsv",sep=""), row.names =T,quote = F,sep="\t")


p<-ggsurvplot(fit,data=df,pval = TRUE, 
              conf.int = FALSE,
              risk.table = TRUE,
              risk.table.col = "strata",
              linetype = "strata",
              surv.median.line = "hv",
              ggtheme = theme_classic(),
              palette =  "Set1",
              ncensor.plot = TRUE)
#p$table <- p$table + theme(axis.line = element_blank())
#p$plot <- p$plot + labs(title = "Survival Curves")



pdf(file=paste(opt$outdir,"/",opt$prefix,".km_plot.pdf",sep=""), height=opt$height, width=opt$width)
print(p)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".km_plot.png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(p)
dev.off()














