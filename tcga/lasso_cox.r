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

parser <- ArgumentParser(description='lasso cox regression analysis: https://www.omicsclass.com/article/1508')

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
parser$add_argument( "-s", "--seed", type="integer",required=F, default=2021,
                     help="set random seed [default 2021]",
                     metavar="seed")
parser$add_argument( "-l", "--lambda", type="integer",required=F, default=NULL,
                     help="set lambda cut off [default NULL]",
                     metavar="lambda")
parser$add_argument( "-P", "--predict.time", type="double",nargs='+',required=F, default=c(365,1095,1825),
                      help=" Time point of the ROC curve to select cutoff [default 365 1095 1825]",
                      metavar="predict.time")
# parser$add_argument( "--log2", action='store_true',
#                       help="whether do log2 transfrom for expression data [optional, default: False]")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="outdir")
parser$add_argument("-p", "--prefix", type="character", default="lasso_cox",
                    help="out file name prefix [default lasso_cox]",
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

package_list <- c("tidyverse","glmnet","survival","survminer","RColorBrewer","survivalROC","rms","GGally","pheatmap","plotROC")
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





# f=as.formula(paste0("Surv(",opt$time,",",opt$event,")~",paste(Variable,collapse="+")))
# f



#https://cran.r-project.org/web/packages/glmnet/vignettes/Coxnet.pdf

coxdata<-read.table(opt$data,header=T,check.names = F,row.names=1,stringsAsFactors = F,sep="\t",comment.char = "")

Variable=opt$variate
x=as.matrix(coxdata[,Variable]) 
coxdata=coxdata[,c(opt$time,opt$event,Variable)]

y=data.matrix(Surv(coxdata[,opt$time],coxdata[,opt$event])) 


set.seed(opt$seed)
fit <- glmnet(x, y, family = "cox", maxit = 1000,alpha = 1)  #cox

print(fit)
# 列%Dev代表了由模型解释的残差的比例，对于线性模型来说就是模型拟合的R^2(R-squred)。
# 它在0和1之间，越接近1说明模型的表现越好，
# 如果是0，说明模型的预测结果还不如直接把因变量的均值作为预测值来的有效。

pdf(file=paste(opt$outdir,"/",opt$prefix,".lasso_lambda.pdf",sep=""), height=5, width=7)

plot(fit,xvar = "lambda",label = TRUE)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".lasso_lambda.png",sep=""), height=5*300, width=7*300, res=300, units="px")

plot(fit,xvar = "lambda",label = TRUE)
dev.off()




#该图中展示了，在模型建立过程中，在不同的λ状态下入选特征的数量和系数；而且，随着λ的增大，入选的特征参数随之减小，而系数绝对值却随之增大。同时，有相当都的系数一直接近于0，直到最后一个特征加入模型。

#Cross-validation  选择合适的λ值
set.seed(opt$seed)
cvfit <- cv.glmnet(x, y, family = "cox", type.measure = "deviance", maxit = 1000,nfolds=10)

pdf(file=paste(opt$outdir,"/",opt$prefix,".lasso_cv.pdf",sep=""), height=5, width=7)
plot(cvfit) 
#其中两条虚线分别指示了两个特殊的λ值 
abline(v = log(c(cvfit$lambda.min,cvfit$lambda.1se)),lty="dashed")

dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".lasso_cv.png",sep=""), height=5*300, width=7*300, res=300, units="px")
plot(cvfit) 
#其中两条虚线分别指示了两个特殊的λ值 
abline(v = log(c(cvfit$lambda.min,cvfit$lambda.1se)),lty="dashed")

dev.off()



#在该结果中，随着特征数量的不断选择与模拟，最终得到两个模型，分别为最佳模型（左侧虚线）和最简模型（右侧虚线）；其中，上方的数值代表该λ值时纳入模型的特征数量。
#基于该图选择最佳的λ，一般可以采用两个内置函数实现cvfit$lambda.min和 cvfit$lambda.1se 。


#输出相关系数
#cv.fit$lambda.min  #最佳lambda值
#cv.fit$lambda.1se #指在lambda.min一个标准差范围内得到的最简单模型的那一个lambda值。因为lambda值达到一定大小之后，继续增加模型自变量个数及缩小lambda值，并不能显著提高模型性能，lambda.lse给出的就是一个具备优良性能但是自变量个数最少的模型


lambda=NULL
lassoGene=NULL
actCoef=NULL
if(is.null(opt$lambda)){  #不设置lambda 使用默认的
    
  
  lambda=cvfit$lambda.min
  
  coef = coef(fit, s = lambda) 
  
  print("select the optimal OS-related signature genes with nonzero coefficients\n")
  print(coef)
  index = which(coef != 0) 
  actCoef = coef[index] 
  lassoGene = row.names(coef)[index] 
  geneCoef = cbind(Gene=lassoGene,Coef=actCoef) 
  geneCoef   #查看模型的相关系数
  write.table(geneCoef, file = paste(opt$outdir,"/",opt$prefix,".geneCoef.lambda.min.tsv",sep=""), row.names =F,quote = F,sep="\t")
  
  #coef = coef(fit, s = cvfit$lambda.1se) 
  #index = which(coef != 0) 
  #actCoef = coef[index] 
  #lassoGene = row.names(coef)[index] 
  #geneCoef = cbind(Gene=lassoGene,Coef=actCoef) 
  #geneCoef   #查看模型的相关系数
  
  
  #write.table(geneCoef, file = paste(opt$outdir,"/",opt$prefix,".geneCoef.lambda.1se.tsv",sep=""), row.names =F,quote = F,sep="\t")
  
  
  
  #x=as.matrix(coxdata[,Variable]) 
  #y=data.matrix(Surv(coxdata[,opt$time],coxdata[,opt$event]))

}else{
  lambda=opt$lambda
  coef = coef(fit, s = lambda) 
  print("select the optimal OS-related GRGs with nonzero coefficients\n")
  index = which(coef != 0) 
  actCoef = coef[index] 
  lassoGene = row.names(coef)[index] 
  geneCoef = cbind(Gene=lassoGene,Coef=actCoef) 
  geneCoef   #查看模型的相关系数
  
  write.table(geneCoef, file = paste(opt$outdir,"/",opt$prefix,".geneCoef.lambda.tsv",sep=""), row.names =F,quote = F,sep="\t")
  
}

#基因中的-杠，不合法字符处理
lassoGene.add=gsub("(.+-.+)","`\\1`",lassoGene)

f=as.formula(paste0("Surv(",opt$time,",",opt$event,")~",paste(lassoGene.add,collapse="+")))
f

Multi_coxph_model <- coxph( f,data = coxdata ,init=actCoef,iter.max=0)
Multi_coxph_model



model=Multi_coxph_model
save(file=paste0(opt$outdir,"/","lassomodel.rda",sep="") ,model)

sink(file=paste0(opt$outdir,"/",opt$prefix,".lasso.model.txt",sep=""))
cat("f=")
f

cat("\n===========summary model=====================\n")
summary(Multi_coxph_model)

#print("lasso.coef")
#lasso.coef <- predict(cvfit, s = lambda, type = 'coefficients')
#lasso.coef

sink()

#########################Hazard ratio 绘图###########################################
Variable=gsub("`","",lassoGene)

pdf(file=paste(opt$outdir,"/",opt$prefix,".Hazard-Ratio.pdf",sep=""), height=10, width=10)
ggforest(Multi_coxph_model,  #coxph得到的Cox回归结果
         data = coxdata,  #数据集
         main = 'Hazard ratio',  #标题
         cpositions = c(0.05, 0.15, 0.35),  #前三列距离
         fontsize = 1, #字体大小
         #refLabel = 'reference', #相对变量的数值标签，也可改为1
         noDigits = 3 #保留HR值以及95%CI的小数位数
)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".Hazard-Ratio.png",sep=""), height=10*300, width=10*300, res=300, units="px")
ggforest(Multi_coxph_model,  #coxph得到的Cox回归结果
         data = coxdata,  #数据集
         main = 'Hazard ratio',  #标题
         cpositions = c(0.05, 0.15, 0.35),  #前三列距离
         fontsize = 1, #字体大小
         #refLabel = 'reference', #相对变量的数值标签，也可改为1
         noDigits = 3 #保留HR值以及95%CI的小数位数
)
dev.off()




# 汇总多因素分析结果
Multi_sum <- summary(Multi_coxph_model)
# 提取多因素结果
MHR <- round(Multi_sum$coefficients[,2],2)
Multi_name<-rownames(Multi_sum$coefficients)
MPValue <- Multi_sum$coefficients[,5]
MCIL <- round(Multi_sum$conf.int[,3],2)
MCIU <- round(Multi_sum$conf.int[,4],2)
MCI <- paste0(MCIL,'-', MCIU)
Multi_name=gsub("`","",Multi_name)

Multi_vars <- data.frame('Characteristics' = Multi_name,
                         "coefficients"=Multi_coxph_model$coefficients,
                         'Hazard Ratio' = MHR,
                         'CI95' = MCI,
                         'P.value' = MPValue)


write.table(Multi_vars, file = paste(opt$outdir,"/",opt$prefix,".Hazard-Ratio.tsv",sep=""), row.names =T,quote = F,sep="\t")


##################################################
#原假设为符合PH假定 协变量(基因表达量)对生存率的影响不随时间的改变而改变 :https://www.omicsclass.com/article/1128
#pdf(file = "PH_test_result.pdf",height = 15,width = 12)
zphmodel<-cox.zph(Multi_coxph_model,transform="km", global=TRUE)

#zphmodel$table

#ggcoxzph(zphmodel)
#dev.off()

write.table(zphmodel$table, file = paste(opt$outdir,"/",opt$prefix,".PHtest.tsv",sep=""), row.names =T,quote = F,sep="\t")



#相关性分析
corp=ggpairs(coxdata[,Variable],axisLabels = "show") +theme_bw()+ theme(  
  panel.grid=element_blank(), 
  axis.text.x=element_text(colour="black"),
  axis.text.y=element_text(colour="black"),
  panel.border=element_rect(colour = "black"),
  legend.key = element_blank(),plot.title = element_text(hjust = 0.5))

pdf(file=paste(opt$outdir,"/",opt$prefix,".gene_expr_cor.pdf",sep=""), height=length(Variable), width=length(Variable))
print(corp)
dev.off()
png(filename=paste(opt$outdir,"/",opt$prefix,".gene_expr_cor.png",sep=""), height=length(Variable)*300, width=length(Variable)*300, res=300, units="px")
print(corp)
dev.off()

#vif<-rms::vif(Multi_coxph_model)
#cat("vif:","\n")
#vif
#cat(" A Stepwise Reduction of Model:","\n")
#sink(file=paste0(opt$outdir,"/",opt$prefix,".StepwiseAIC.txt",sep=""))
#stats::step(Multi_coxph_model)
#sink()
########################################
# ##############################nomogram
############################################
# coxm <- cph( f,data = coxdata ,x=T,y=T,surv=T,init=actCoef,iter.max=0)
# survx <- Survival(coxm)
# funs<-lapply(opt$predict.time, function(t){eval(parse(text=paste0("function(x) survx(",t,",x)")))})
# funlabel=paste(opt$predict.time,"Pr(Survival)")
# #funlabel
# #funs
# 
# 
# pdf(file=paste(opt$outdir,"/",opt$prefix,".nomogram.pdf",sep=""), height=10, width=10)
# dd = datadist(coxdata)
# options(datadist='dd')
# plot(nomogram(coxm, fun=funs,
#               funlabel=funlabel))
# dev.off()
# png(filename=paste(opt$outdir,"/",opt$prefix,".nomogram.png",sep=""), height=10*300, width=10*300, res=300, units="px")
# 
# plot(nomogram(coxm, fun=funs,
#               funlabel=funlabel))
# dev.off()


#Variable
#lassoGene

#units(coxdata$TIME) <- "day"
for (t in 1:length(opt$predict.time)){
  set.seed(opt$seed)
  res.cox1 <- cph(f, data = coxdata,surv=T,x=TRUE, y=TRUE,time.inc=opt$predict.time[t],init=actCoef,iter.max=0)
  
  #print(Variable,        lassoGene)
  #cal <- calibrate(res.cox1, cmethod='KM', method="boot",u=t,m=38,B=228)
  cal <- calibrate(res.cox1, cmethod='KM', method="boot",u=opt$predict.time[t],m=floor(nrow(coxdata)/3))
  ## 参数说明：
  ## 1、绘制校正曲线前需要在模型函数中添加参数x=T, y=T，详细参考帮助
  ## 2、u需要与之前模型中定义好的time.inc一致，即365或730；
  ## 3、m要根据样本量来确定，由于标准曲线一般将所有样本分为3组（在图中显示3个点）,
  ##    而m代表每组的样本量数，因此m*3应该等于或近似等于样本量；
  ## 4、B代表最大再抽样的样本量
  
  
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

multi_model_risk_values <- predict(Multi_coxph_model,coxdata[,lassoGene],type="lp")  #log(h(t,x))-log(h0(t)) = b根据模型计算每一个样品的风险值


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

#head(sroclong)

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


mysurv <- Surv(coxdata[,opt$time], coxdata[,opt$event])
coxdata$riskScore <- predict(Multi_coxph_model,coxdata[,lassoGene],type="risk")

cut.score=NULL
if(is.null(opt$cut.score)){
  cut.score=median(coxdata$riskScore)
}else{
  cut.score=opt$cut.score
}

cat("cut.score:")
cut.score



group=ifelse(coxdata$riskScore>=cut.score,'high','low')

#group=factor(group,levels = c("low","high"),order=T)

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


# 按照Risk Score 排序  绘制三点图
coxdata <- coxdata[order(coxdata$riskScore),]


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

# signature heatmap  biomarker基因表达量绘制热图
# signature heatmap  biomarker基因表达量绘制热图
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


no.lassoGene=setdiff(opt$variate,lassoGene)

write.table(data.frame(ID=row.names(coxdata),coxdata[,!colnames(coxdata)%in%no.lassoGene],check.names = F), file = paste(opt$outdir,"/",opt$prefix,".Risk_Score.tsv",sep=""), row.names =F,quote = F,sep="\t")












