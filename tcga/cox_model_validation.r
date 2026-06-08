#!/usr/bin/Rscript

############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.05.23
#version 1.0
#学习R课程：
#R 语言入门与基础绘图：
# https://zzw.h5.xeknow.com/s/2G8tHr
#R 语言绘图ggplot2等等：
# https://zzw.h5.xeknow.com/s/26edpc

###############################################################################################



#设置镜像，
local({r <- getOption("repos")  
r["CRAN"] <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"   
options(repos=r)}) 



#2 安装bioconductor常用包
options(BioC_mirror="https://mirrors.tuna.tsinghua.edu.cn/bioconductor")


p="argparse"

if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
  install.packages(p,  warn.conflicts = FALSE)
  suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
}

parser <- ArgumentParser(description='cox regression analysis gene expression')


parser$add_argument("-i", "--data", type="character",required=T,
                    help="input data  file  path[required]",
                    metavar="data")
parser$add_argument("-m", "--model", type="character",required=T,
                    help="input cox model rda data  file  path[required]",
                    metavar="model")

parser$add_argument( "-t", "--time", type="character",required=T,
                     help="set suvival time column name [required]",
                     metavar="time")
parser$add_argument( "-e", "--event", type="character",required=T, 
                     help="set event  column name must 0 or 1 code format [required]",
                     metavar="event")
# parser$add_argument( "--log2", action='store_true',
#                        help="whether do log2 transfrom for expression data [optional, default: False]")
parser$add_argument( "--remodel", action='store_true',
                        help="whether rebuild new model [optional, default: False]")

# parser$add_argument( "-v", "--variate", type="character",nargs='+',required=T, 
#                      help=" variate  for cox analysis [required]",
#                      metavar="variate")
parser$add_argument( "-P", "--predict.time", type="double",nargs='+',required=F, default=c(365,1095,1825),
                     help=" Time point to draw the ROC curve  [default 365 1095 1825]",
                     metavar="predict.time")
parser$add_argument( "-c", "--cut.score", type="double",required=F, default=NULL,
                     help="set cut score value to divide high and low risk groups  [default median]",
                     metavar="cut.score")
parser$add_argument( "-s", "--seed", type="integer",required=F, default=2021,
                     help="set random seed [default %(default)s]",
                     metavar="seed")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default %(default)s]",
                     metavar="outdir")
parser$add_argument("-p", "--prefix", type="character", default="model",
                    help="out file name prefix [default %(default)s]",
                    metavar="prefix")
# parser$add_argument( "-H", "--height", type="double", default=10,
#                      help="the height of pic   inches  [default %(default)s]",
#                      metavar="height")
# parser$add_argument("-W", "--width", type="double", default=10,
#                     help="the width of pic   inches [default %(default)s]",
#                     metavar="width")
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

package_list <- c("tidyverse","survival","survminer","survivalROC","rms","GGally","pheatmap","plotROC","RColorBrewer")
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


mycol=c(brewer.pal(6,"Set1"),brewer.pal(8,"Dark2"),brewer.pal(7,"Accent"))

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


coxdata<-read.table(opt$data,header=T,check.names = F,stringsAsFactors = F,sep="\t",comment.char = "")


#Variable=opt$variate


load(opt$model)


coefficients=model$coefficients

Variable<-names(coefficients)

cat("check Variable:\n")
Variable
Variable=gsub("`","",Variable)


Variable %in% colnames(coxdata)

coxdata=coxdata[,c(opt$time,opt$event,Variable)]

#coxdata[,opt$time]
#coxdata[,opt$time]<-coxdata[,opt$time]*30
head(coxdata)


#公式中防止基因名字中的 - 出现错误，加上 ``
Variable.add=gsub("(.+-.+)","`\\1`",Variable)

f=as.formula(paste0("Surv(",opt$time,",",opt$event,")~",paste(Variable.add,collapse="+")))
f

# 是否重新构建模型

if(opt$remodel){
  model <- coxph( f,data = coxdata )
}




#########################Hazard ratio 绘图###########################################
Variable=gsub("`","",Variable)




############################################################
# 8. 基于ROC 构建风险模型
# 对 Cut-off 值进行优化，选择最优分组阈值
############################################################
# 在训练数据上检验模型
multi_model_risk_values <- predict(model,coxdata[,Variable],type="lp")  # log(h(t,x)) 根据模型计算每一个样本的风险值


# ROC 优化,确定划分高风险，低风险阈值
#predict.time =1000   #设置中位生存期预测的ROC值
#plot(mysurv)
mylabel=NULL
cut_value=NULL
AUC=NULL
sroclong=NULL
for(t in opt$predict.time){
  
  ROC_opt= survivalROC(Stime=coxdata[,opt$time],
                       status=coxdata[,opt$event],
                       marker = multi_model_risk_values,
                       predict.time = t,method="KM")
  
  #print(ROC_opt)
  
  min_index <- with(ROC_opt, which.min(1-TP+ FP))
  cut_value = c(cut_value,ROC_opt$cut.values[min_index])
  AUC=c(AUC,round(ROC_opt$AUC,3))
  
  mylabel=c(mylabel,paste("AUC at",t,"=",round(ROC_opt$AUC,3)))
  
  sroclong=rbind(sroclong,data.frame(TPF = ROC_opt[["TP"]], FPF = ROC_opt[["FP"]], 
                                     c = ROC_opt[["cut.values"]], 
                                     time = rep(ROC_opt[["predict.time"]], length(ROC_opt[["FP"]]))))
}

#sroclong <- do.call(rbind, sroc)
write.table(sroclong, file = paste(opt$outdir,"/",opt$prefix,".roc.res.tsv",sep=""), row.names =F,quote = F,sep="\t")

data.frame(time=opt$predict.time,auc=AUC,optimal_cut_score=cut_value)


basicplot=ggplot(sroclong, aes(x = FPF, y = TPF, label = c, color = as.factor(time))) + 
  geom_roc(labels = FALSE, stat = "identity",size=0.8,n.cuts = 0) + 
  geom_abline(intercept = 0, slope = 1,color="black",size = 0.8,linetype="dashed",alpha=0.8)+
  #style_roc()+
  #style_roc(guide=guides(pcol="black"),theme = theme_bw)+
  xlab("False positive rate")+ ylab("True positive rate")+
  scale_color_brewer(palette = "Set1",name="Time")+
  theme_bw()+ theme(  
    panel.grid=element_blank(), 
    axis.text.x=element_text(colour="black"),
    axis.text.y=element_text(colour="black"),
    panel.border=element_rect(colour = "black"),
    legend.key = element_blank(),plot.title = element_text(hjust = 0.5))

p=basicplot+annotate("text", x = 0.5, y = 0.25,hjust = 0,
                     label = paste(mylabel,collapse = "\n"))


# 绘制ROC
pdf(file = paste(opt$outdir,"/",opt$prefix,".ROC_result.pdf",sep="") ,height = 5,width = 5)
print(p)
dev.off()
png(filename  = paste(opt$outdir,"/",opt$prefix,".ROC_result.png",sep="") ,height = 5*300,width = 5*300,res=300,units = "px")
print(p)
dev.off()






############################################################
#根据模型划分高低风险组
#KM生存分析验证生存差异
############################################################


#method: Kaplan-Meier survival curve was analyzed by “survival” R package and evaluated by log-rank test.

mysurv <- Surv(coxdata[,opt$time], coxdata[,opt$event])
coxdata$riskScore <- multi_model_risk_values

cut.score=NULL
if(is.null(opt$cut.score)){
  cut.score=median(coxdata$riskScore)
}else{
  cut.score=opt$cut.score
}

cat("cut.score:")
cut.score



group=ifelse(coxdata$riskScore>=cut.score,'high','low')

#group=factor(group,levels = c("low","high"),order=F)

coxdata$risk.group <- group
kmfit <- survfit(mysurv ~ coxdata$risk.group,data=coxdata)
#summary(kmfit)


p<-ggsurvplot(kmfit,data=coxdata,
              pval = TRUE, conf.int = FALSE,
              risk.table = TRUE, 
              risk.table.col = "strata", 
              linetype = "strata", 
              surv.median.line = "hv", 
              ggtheme = theme_classic(), 
              palette =  "Set1",
              ncensor.plot = TRUE
)
#p$table <- p$table + theme(axis.line = element_blank())
p$plot <- p$plot + labs(title = "Survival Curves")



pdf(file=paste(opt$outdir,"/",opt$prefix,".km_plot.pdf",sep=""), height=10, width=6)
print(p)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".km_plot.png",sep=""), height=10*300, width=6*300, res=300, units="px")
print(p)
dev.off()


# 按照Risk Score 排序  绘制散点图
coxdata <- coxdata[order(coxdata$riskScore),]
#coxdata$index <- c(1:nrow(coxdata))

c(1:nrow(coxdata))
# Risk Score 分布

p=ggplot(coxdata,aes(x=c(1:nrow(coxdata)), y=riskScore,color=risk.group))+ 
  geom_point()+geom_vline(xintercept = table(coxdata$risk.group)["low"],linetype =2)+
  scale_color_manual(values = c("high"="#e41a1c","low"="#377eb8"))+
  theme_bw()+ylab("Risk Score")+xlab("Index")+ theme(  
    panel.grid=element_blank(), 
    axis.text.x=element_text(colour="black"),
    axis.text.y=element_text(colour="black"),
    panel.border=element_rect(colour = "black"),
    legend.key = element_blank(),plot.title = element_text(hjust = 0.5))



pdf(file=paste(opt$outdir,"/",opt$prefix,".Risk_Score.pdf",sep=""), height=4, width=7)
print(p)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".Risk_Score.png",sep=""), height=4*300, width=7*300, res=300, units="px")
print(p)
dev.off()


# 绘制不同个体的生存时间
STATUS<-ifelse(coxdata[,opt$event]==1,"Dead","Alive")

p=ggplot(coxdata, aes(x=c(1:nrow(coxdata)), y=coxdata[,opt$time], colour=as.factor(STATUS))) + 
  geom_point()+scale_color_manual(values = c("Dead"="#e41a1c","Alive"="#377eb8"),name="")+
  theme_bw()+ylab("Survival TIME")+xlab("Index")+theme(  
    panel.grid=element_blank(), 
    axis.text.x=element_text(colour="black"),
    axis.text.y=element_text(colour="black"),
    panel.border=element_rect(colour = "black"),
    legend.key = element_blank(),plot.title = element_text(hjust = 0.5))

pdf(file=paste(opt$outdir,"/",opt$prefix,".survival_time_scatter.pdf",sep=""), height=4, width=7)
print(p)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".survival_time_scatter.png",sep=""), height=4*300, width=7*300, res=300, units="px")
print(p)
dev.off()


####################signature heatmap  biomarker基因表达量绘制热图

annotation_col = data.frame(risk.group = factor(coxdata$risk.group))  

rownames(annotation_col)= rownames(coxdata)

gene_expr <- t(coxdata[,Variable])

#colnames(gene_expr) <- rownames(coxdata)





ann_colors = list(
  risk.group = c("high"="#e41a1c","low"="#377eb8")
  
)




pdf(file=paste(opt$outdir,"/",opt$prefix,".expr_heatmap.pdf",sep=""), height=5, width=9)
pheatmap(gene_expr,annotation_col=annotation_col,
         cluster_cols =  FALSE,scale = "row", 
         color = colorRampPalette(c("blue", "white", "red"))(100),
         show_colnames = F,border=FALSE,
         annotation_colors = ann_colors)

dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".expr_heatmap.png",sep=""), height=5*300, width=9*300, res=300, units="px")
pheatmap(gene_expr,annotation_col=annotation_col,
         cluster_cols =  FALSE,scale = "row", 
         color = colorRampPalette(c("blue", "white", "red"))(100),
         show_colnames = F,border=FALSE,
         annotation_colors = ann_colors)

dev.off()



write.table(data.frame(ID=row.names(coxdata),coxdata,check.names = F), file = paste(opt$outdir,"/",opt$prefix,".Risk_Score.tsv",sep=""), row.names =F,quote = F,sep="\t")






