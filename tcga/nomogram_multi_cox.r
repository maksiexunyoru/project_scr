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

parser <- ArgumentParser(description='cox regression analysis gene expression:https://www.omicsclass.com/article/1535')


parser$add_argument("-i", "--data", type="character",required=T,
                    help="input data  file  path[required]",
                    metavar="data")

parser$add_argument( "-t", "--time", type="character",required=T,
                     help="set suvival time column name [required]",
                     metavar="time")
parser$add_argument( "-e", "--event", type="character",required=T, 
                     help="set event  column name must 0 or 1 code format [required]",
                     metavar="event")
parser$add_argument( "-v", "--variate", type="character",nargs='+',required=T, 
                     help=" variate  for cox analysis [required]",
                     metavar="variate")
parser$add_argument( "-P", "--predict.time", type="double",nargs='+',required=F, default=c(365,1095,1825),
                     help=" Time point to draw the ROC curve  [default 365 1095 1825]",
                     metavar="predict.time")
parser$add_argument( "-c", "--cut.score", type="double",required=F, default=NULL,
                     help="set cut score value to divide high and low risk groups  [default median]",
                     metavar="cut.score")
parser$add_argument( "-s", "--seed", type="integer",required=F, default=2021,
                     help="set random seed [default 2021]",
                     metavar="seed")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument("-p", "--prefix", type="character", default="cox",
                    help="out file name prefix [default cox]",
                    metavar="prefix")
# parser$add_argument( "-H", "--height", type="double", default=10,
#                      help="the height of pic   inches  [default 10]",
#                      metavar="height")
# parser$add_argument("-W", "--width", type="double", default=10,
#                     help="the width of pic   inches [default 10]",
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


coxdata<-read.table(opt$data,header=T,check.names = F,row.names=1,stringsAsFactors = F,sep="\t",comment.char = "")


Variable=opt$variate

c(opt$time,opt$event,Variable)
c(opt$time,opt$event,Variable) %in% colnames(coxdata)


coxdata=coxdata[,c(opt$time,opt$event,Variable)]

Variable.add=gsub("(.+-.+)","`\\1`",Variable)

f=as.formula(paste0("Surv(",opt$time,",",opt$event,")~",paste(Variable.add,collapse="+")))
f

coxdata<-na.omit(coxdata)
str(coxdata)

head(coxdata)
Multi_coxph_model <- coxph( f,data = coxdata )
#Multi_coxph_model <- cph( f,data = coxdata ,x=T,y=T)

#stop()

model<-Multi_coxph_model
save(file=paste0(opt$outdir,"/","coxmodel.rda",sep="") ,model)
sink(file=paste0(opt$outdir,"/",opt$prefix,".model.txt",sep=""))
cat("f=")
f
cat("\n===========summary model=====================\n")
summary(Multi_coxph_model)

sink()


#########################Hazard ratio 绘图###########################################
Variable=gsub("`","",Variable)

height=5+length(Variable)

pdf(file=paste(opt$outdir,"/",opt$prefix,".Hazard-Ratio.pdf",sep=""), height=height, width=10)
ggforest(Multi_coxph_model,  #coxph得到的Cox回归结果
         data = coxdata,  #数据集
         main = 'Hazard ratio',  #标题
         #cpositions = c(0.05, 0.15, 0.35),  #前三列距离
         fontsize = 1, #字体大小
         #refLabel = 'reference', #相对变量的数值标签，也可改为1
         noDigits = 3 #保留HR值以及95%CI的小数位数
)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".Hazard-Ratio.png",sep=""), height=height*300, width=10*300, res=300, units="px")
ggforest(Multi_coxph_model,  #coxph得到的Cox回归结果
         data = coxdata,  #数据集
         main = 'Hazard ratio',  #标题
         #cpositions = c(0.05, 0.15, 0.35),  #前三列距离
         fontsize = 1, #字体大小
         #refLabel = 'reference', #相对变量的数值标签，也可改为1
         noDigits = 3 #保留HR值以及95%CI的小数位数
)
dev.off()


#stop()

# 汇总多因素分析结果
Multi_sum <- summary(Multi_coxph_model)
# 提取多因素结果
MHR <- round(Multi_sum$coefficients[,2],2)
Multi_name<-rownames(Multi_sum$coefficients)
MPValue <- Multi_sum$coefficients[,5]
MCIL <- round(Multi_sum$conf.int[,3],2)
MCIU <- round(Multi_sum$conf.int[,4],2)
MCI <- paste0(MCIL,'-', MCIU)

Multi_vars <- data.frame('Characteristics' = Multi_name,
                           "coefficients"=Multi_coxph_model$coefficients,
                           'Hazard Ratio' = MHR,
                           'CI95' = MCI,
                           'P.value' = MPValue)


write.table(Multi_vars, file = paste(opt$outdir,"/",opt$prefix,".Hazard-Ratio.tsv",sep=""), row.names =F,quote = F,sep="\t")


##################################################
#原假设为符合PH假定 协变量(基因表达量)对生存率的影响不随时间的改变而改变 :https://www.omicsclass.com/article/1128
#zphmodel<-cox.zph(Multi_coxph_model,transform="km", global=TRUE)
#write.table(zphmodel$table, file = paste(opt$outdir,"/",opt$prefix,".PHtest.tsv",sep=""), row.names =T,quote = F,sep="\t")


# vif<-rms::vif(Multi_coxph_model)
# cat("vif:","\n")
# vif


cat(" stepwise elimination method:","\n",paste0(opt$outdir,"/",opt$prefix,".StepwiseAIC.txt\n",sep=""))
sink(file=paste0(opt$outdir,"/",opt$prefix,".StepwiseAIC.txt",sep=""))
stats::step(Multi_coxph_model)
sink()
########################################
# ##############################nomogram
############################################
coxm <- cph( f,data = coxdata ,x=T,y=T,surv=T)
survx <- Survival(coxm)
funs<-lapply(opt$predict.time, function(t){eval(parse(text=paste0("function(x) survx(",t,",x)")))})
funlabel=paste(opt$predict.time,"Pr(Survival)")
#funlabel
#funs


pdf(file=paste(opt$outdir,"/",opt$prefix,".nomogram.pdf",sep=""), height=10, width=12)
dd = datadist(coxdata)
options(datadist='dd')
plot(nomogram(coxm, fun=funs,
              funlabel=funlabel))
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".nomogram.png",sep=""), height=10*300, width=12*300, res=300, units="px")

plot(nomogram(coxm, fun=funs,
              funlabel=funlabel))
dev.off()




# pdf(file=paste(opt$outdir,"/",opt$prefix,".nomogram1.pdf",sep=""), height=10, width=12)
# 
# regplot(Multi_coxph_model, clickable=F, pdf=T,
#               points=TRUE, rank="sd",failtime = opt$predict.time,droplines=T,prfail = T,
#               other=(list(bvcol="red",sq="green",obscol="blue")))
# dev.off()


################################################################################
#units(coxdata$TIME) <- "day"

for (t in 1:length(opt$predict.time)){
  set.seed(opt$seed)
  res.cox1 <- cph(f, data = coxdata,surv=T,x=TRUE, y=TRUE,time.inc=opt$predict.time[t])
  
  #cal <- calibrate(res.cox1, cmethod='KM', method="boot",u=t,m=38,B=228)
  cal <- calibrate(res.cox1, cmethod='KM', method="boot",u=opt$predict.time[t],m=floor(nrow(coxdata)/3),B=1000)
  ## 参数说明：
  ## 1、绘制校正曲线前需要在模型函数中添加参数x=T, y=T，详细参考帮助
  ## 2、u需要与之前模型中定义好的time.inc一致，即365或730；
  ## 3、m要根据样本量来确定，由于标准曲线一般将所有样本分为3组（在图中显示3个点）,
  ##    而m代表每组的样本量数，因此m*3应该等于或近似等于样本量；
  ## 4、B代表最大再抽样的次数
  
  png(filename=paste(opt$outdir,"/",opt$prefix,sprintf(".nomogram_calibrate%s.png",opt$predict.time[t]),sep=""), height=7*300, width=7*300, res=300, units="px")
  
  par(mar=c(5,4,4,2)+0.1)
  plot(cal,lwd=2,lty=1,cex.lab=1.2, cex.axis=1, cex.main=1.2, cex.sub=0.6, 
       errbar.col=mycol[t],sub=F,
       xlab=sprintf("Nomogram-Predicted Probability of %s  OS",opt$predict.time[t])   ,
       ylab=sprintf("Actual  %s DFS (proportion)" ,opt$predict.time[t]) ,
       col=mycol[t])

  
  
  dev.off()
  pdf(file=paste(opt$outdir,"/",opt$prefix,sprintf(".nomogram_calibrate%s.pdf",opt$predict.time[t]),sep=""), height=7, width=7)
  par(mar=c(5,4,4,2)+0.1)
  plot(cal,lwd=2,lty=1,cex.lab=1.2, cex.axis=1, cex.main=1.2, cex.sub=0.6, 
       errbar.col=mycol[t],sub=F,
       xlab=sprintf("Nomogram-Predicted Probability of %s  OS",opt$predict.time[t])   ,
       ylab=sprintf("Actual  %s DFS (proportion)" ,opt$predict.time[t]) ,
       col=mycol[t])
  dev.off()
  
  
}







############################################################
# 8. 基于ROC 构建风险模型
# 对 Cut-off 值进行优化，选择最优分组阈值
############################################################
# 在训练数据上检验模型
multi_model_risk_values <- predict(Multi_coxph_model,coxdata[,Variable],type="lp")  # log(h(t,x))-log(h0(t)) = b 根据模型计算每一个样品的风险值

#multi_model_risk_values <- predict(Multi_coxph_model,coxdata[,Variable],type="response")  # log(h(t,x))-log(h0(t)) = b 根据模型计算每一个样品的风险值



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





