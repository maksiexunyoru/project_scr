#!/usr/bin/Rscript
############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2020.07.29
#version 1.0
#学习R课程：
#R 语言入门与基础绘图：
# https://study.163.com/course/introduction/1209073807.htm?share=1&shareId=1030291076
#R 语言绘图ggplot2等等：
# https://study.163.com/course/introduction/1006149012.htm?share=1&shareId=1030291076

###############################################################################################

library("argparse")
parser <- ArgumentParser(description='rda,cca and db-rda analysis and scatter plot')
# parser$add_argument( "-i", "--input", type="character",required=T,
#                      help="input file  otu  table [required]",
#                      metavar="otu table")
# parser$add_argument("-f", "--fastmap", type="character",required=T,
#                     help="input fastmap file path[required]",
#                     metavar="fastmap")
# parser$add_argument("-E", "--env", type="character",required=T,
#                     help="input env factre matrix file path[required]",
#                     metavar="env")
# parser$add_argument( "-g", "--groups", type="character",required=T,nargs='+',
#                      help="input groups id in fastmap file to fill color[required]",
#                      metavar="groups")
parser$add_argument( "-X", "--threshold", type="double",required=F,default=NULL,
                     help=" threshold to filter low abundance otu [default=NULL]",
                     metavar="threshold")
parser$add_argument( "-s", "--size", type="integer",required=F,default=3,
                     help="point size [optional, default: 3]",
                     metavar="size")
parser$add_argument("-a", "--alpha", type="double", default=1,
                    help="point transparency [0-1] [optional, default: 1]",
                    metavar="double")
parser$add_argument("-e", "--ellipse", action='store_true',
                    help="whether draw ellipse [optional, default: False]")
parser$add_argument("-L", "--label", action='store_true',
                    help="whether show pionts sample name [optional, default: False]")
parser$add_argument("-S", "--arrowsp", action='store_true',
                    help="whether show  species in pic [optional, default: False]")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="outdir file directory [default cwd]",
                     metavar="path")
parser$add_argument( "-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default 5]",
                     metavar="number")
parser$add_argument("-W", "--width", type="double", default=5,
                    help="the width of pic   inches [default 5]",
                    metavar="number")

opt <- parser$parse_args()

opt$input <- '/share/nas5/wanghj/project/zx-20221121-37_18s_15xiaolongxia/ann/3.export_data/taxa_summary/absolute_abundance/feature_table_tax_rare_L6.txt'
opt$env <- '/share/nas5/wanghj/project/zx-20221121-37_18s_15xiaolongxia/env.txt'
opt$fastmap <- '/share/nas5/wanghj/project/zx-20221121-37_18s_15xiaolongxia/fastmap.txt'
opt$groups <- 'food'
opt$outdir <- '/share/nas5/wanghj/project/zx-20221121-37_18s_15xiaolongxia/ann/12.env_factor/genus'
opt$threshold <- '0.001'



if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}


library("ggplot2")
library("vegan")
library("ggrepel")
library("RColorBrewer")
library("corrplot")
library("stringr")
library("dplyr")
library(permute)
library(lattice)
library(vegan)
library(reshape)

#############
fastmap=read.table(opt$fastmap,sep="\t",header=T,check.names=F,row.names=1,comment.char="")
otu_table=read.table(opt$input,sep="\t",header=T,skip=1,check.names=F,row.names=1,comment.char="")
env =read.table(opt$env, header=T,sep="\t",check.names=F,row.names=1,comment.char="")

if("taxonomy"%in% colnames(otu_table)){
  otu_table=otu_table[,-ncol(otu_table)]
}


#处理第一列物种分类名字
spe.names<-str_split(rownames(otu_table),";",simplify=T)
if(ncol(spe.names)>1){
  spe.name<-str_replace(spe.names[,ncol(spe.names)],"^\\w__","")
  
  otu_table$spe.name<-spe.name
  
  otu_table=otu_table %>% group_by(spe.name) %>% summarize_all(sum)
  
  otu_table=as.data.frame(otu_table)
  
  
  rownames(otu_table)<-otu_table$spe.name
  otu_table=otu_table[,-1]
}



############
otu=t(otu_table)
otu = as.data.frame(rrarefy(otu, range(rowSums(otu))[1]))  #按最小值抽平

if(!is.null(opt$threshold)){
  otu <- otu[,colSums(otu)/sum(otu)>=opt$threshold]
}



#交叉筛选 确保样本一致
env = na.omit(env)
inter=intersect(rownames(env),rownames(otu))
env=env[inter,]
otu=otu[inter,]
fastmap=fastmap[inter,]


###数据转换

#otu table Hellinger 转换选择：如果转化，后面分析RDA时即为tb-RDA分析：
#Hellinger预转化（处理包含很多0值的群落物种数据时，推荐使用）
otu = decostand(otu, "hellinger")
# 将环境因子进行log+1自然对数转化，使得环境因子数据更均一
env = log1p(env) 

###环境因子相关性分析
env_corr=cor(env,method="spearman")  #c("pearson", "kendall", "spearman")
#设置色板
palette_1 <- RColorBrewer::brewer.pal(n=11, name = "RdYlBu")
palette_2 <- rev(palette_1) # 色板反向
#绘图


pdf(file=paste(opt$outdir,"/","env_corr.pdf",sep=""), height=opt$height*1.5, width=opt$width*1.5)

corrplot(env_corr, method = "square", type = "lower", order="AOE",number.cex=0.5,
         col = palette_2, tl.pos = "tp", tl.col = "blue", cl.pos = "r", 
         title = "env corr", mar = c(1,5,4,1))
corrplot(env_corr, method = "number", type = "upper",order="AOE",number.cex=0.5,
         col = palette_2,add = TRUE, diag = FALSE, tl.pos = "n", cl.pos = "n", 
         mar = c(1,4,4,1))
dev.off()
png(filename=paste(opt$outdir,"/","env_corr.png",sep=""), height=opt$height*300*1.5, width=opt$width*300*1.5, res=300, units="px")
corrplot(env_corr, method = "square", type = "lower", order="AOE",number.cex=0.5,
         col = palette_2, tl.pos = "tp", tl.col = "blue", cl.pos = "r", 
         title = "env corr", mar = c(1,5,4,1))
corrplot(env_corr, method = "number", type = "upper",order="AOE",number.cex=0.5,
         col = palette_2,add = TRUE, diag = FALSE, tl.pos = "n", cl.pos = "n", 
         mar = c(1,4,4,1))
dev.off()


#mantel test 分析


mt<-function(otu,env){
  vars <- colnames(env)
  models<-list()
  for (i in seq_along(vars)){
    otu_bray<-vegdist(otu,method = "bray")
    env_dis<-vegdist(env[vars[i]],method = "euclidean")
    model <- mantel(otu_bray,env_dis, permutations=999)
    name <- vars[i]
    statistic <- model$statistic
    signif <- model$signif
    models[[i]] <- data.frame(name = name, statistic = statistic, signif = signif, row.names = NULL)
    
  }
  
  models %>%  bind_rows()
  
}

mantel_result=mt(otu,env)
mantel_result
write.table(mantel_result,file=paste(opt$outdir,"/","mantel_test.txt",sep=""),sep="\t",quote=F,col.names=T,row.names=F)


#adonis 分析




#decorana   cca or cda
decorana<-decorana(otu)
decorana
decorana$Axis_lengths
sink(paste(opt$outdir,"/","decorana.txt",sep = ""),append=FALSE)
decorana
sink(file=NULL)


#bioenv 环境因子筛选分析
bioenv <- summary(bioenv(otu,env,method="pearson"))
sink(paste(opt$outdir,"/","bioenv.txt",sep = ""),append=FALSE)
bioenv
sink(file=NULL)

#################################rda分析#######################################
head(env)
rda_result=rda(otu~.,data=env,scale=T)
rda_result$CCA$biplot

sink(paste(opt$outdir,"/","explain_env.rda.txt",sep = ""),append=FALSE)
rda_result
sink(file=NULL)
#anova(rda_result,permu=999)
rda_test <- anova(rda_result,permutations=1000)
sink(paste(opt$outdir,"/","anova.rda.txt",sep = ""),append=FALSE)
rda_test
sink(file=NULL)

ef= envfit(rda_result,env,permu=1000)
sink(paste(opt$outdir,"/","envfit_rda.txt",sep = ""),append=FALSE)
ef
sink(file=NULL)

a<-rda_result$CCA$eig[1]/rda_result$CCA$tot.chi
b<-rda_result$CCA$eig[2]/rda_result$CCA$tot.chi
c<-rda_result$CCA$tot.chi/rda_result$tot.chi
prda1<-round(a*100,2)
prda2<-round(b*100,2)
prda<-round(c*100,2)


################################cca######################################################
cca_result=cca(otu~.,data=env,scale=T)

sink(paste(opt$outdir,"/","explain_env.cca.txt",sep = ""),append=FALSE)
cca_result
sink(file=NULL)
#anova(cca_result,permu=999)
cca_test <- anova(cca_result,permutations=1000)
sink(paste(opt$outdir,"/","anova.cca.txt",sep = ""),append=FALSE)
cca_test
sink(file=NULL)

ef= envfit(cca_result,env,permu=1000)
sink(paste(opt$outdir,"/","envfit_cca.txt",sep = ""),append=FALSE)
ef
sink(file=NULL)

a<-cca_result$CCA$eig[1]/cca_result$CCA$tot.chi
b<-cca_result$CCA$eig[2]/cca_result$CCA$tot.chi
c<-cca_result$CCA$tot.chi/cca_result$tot.chi
pcca1<-round(a*100,2)
pcca2<-round(b*100,2)
pcca<-round(c*100,2)


########################db_rda 分析#######################################3


db_rda_result <- capscale(otu~., data=env, distance = 'bray', add = TRUE,sqrt.dist = TRUE)

db_rda_test = anova(db_rda_result, permutations = 1000)


sink(paste(opt$outdir,"/","anova.db-rda.txt",sep = ""),append=FALSE)
db_rda_test
sink(file=NULL)


pdb_rda1 <- round(db_rda_result$CCA$eig[1]/db_rda_result$CCA$tot.chi*100,2)
pdb_rda2 <- round(db_rda_result$CCA$eig[2]/db_rda_result$CCA$tot.chi*100,2)

#总解释比例
pdb_rda <- round(db_rda_result$CCA$tot.chi/db_rda_result$tot.chi*100,2)


##########################绘图输出####################################


theme_update(plot.title = element_text(hjust = 0.5))

dark24<-brewer.pal(4, "Dark2")
sp_color="#FF9900"

mycol=c(brewer.pal(8,"Dark2"),brewer.pal(9,"Set1"),brewer.pal(7,"Set2"),brewer.pal(12,"Paired"),brewer.pal(7,"Accent"))
myshape <- c(15:20,1:14,21:25)

for (s in c(1:1)){
  
  scor_rda = scores(rda_result, choices = 1:2,display=c("sp", "si", "bp"), scaling=s)
  write.csv(scor_rda$sites,file=paste(opt$outdir,"/","scale",s,"_","rda.sample.csv",sep = ""))   #样本排序坐标
  write.csv(rda_result$CCA$biplot,file=paste(opt$outdir,"/","scale",s,"_","rda.env.csv",sep = ""))  #环境因子排序坐标
  #write.csv(scor_rda$biplot,file=paste(opt$outdir,"/","scale",s,"_","rda.env.csv",sep = ""))  #环境因子排序坐标
  write.csv(scor_rda$species,file=paste(opt$outdir,"/","scale",s,"_","rda.species.csv",sep = ""))   #物种排序坐标
  
  scor_cca = scores(cca_result,choices = 1:2, display=c("sp", "si", "bp"), scaling=s)
  #write.csv(scor_cca$sites,file=paste(opt$outdir,"/","scale",s,"_","cca.sample.csv",sep = ""))   #样本排序坐标
  write.csv(cca_result$CCA$biplot,file=paste(opt$outdir,"/","scale",s,"_","cca.env.csv",sep = ""))  #环境因子排序坐标
  write.csv(scor_cca$biplot,file=paste(opt$outdir,"/","scale",s,"_","cca.env.csv",sep = ""))  #环境因子排序坐标
  write.csv(scor_cca$species,file=paste(opt$outdir,"/","scale",s,"_","cca.species.csv",sep = ""))   #物种排序坐标
  
  scor_db_rda <- scores(db_rda_result,choices = 1:2,display =c("sp","wa","bp") ,scaling = s)  
  write.csv(scor_db_rda$sites,file=paste(opt$outdir,"/","scale",s,"_","db_rda.sample.csv",sep = ""))   #样本排序坐标
  write.csv(db_rda_result$CCA$biplot,file=paste(opt$outdir,"/","scale",s,"_","db_rda.env.csv",sep = ""))  #环境因子排序坐标
  #write.csv(scor_db_rda$biplot,file=paste(opt$outdir,"/","scale",s,"_","db_rda.env.csv",sep = ""))  #环境因子排序坐标
  write.csv(scor_db_rda$species,file=paste(opt$outdir,"/","scale",s,"_","db_rda.species.csv",sep = ""))   #物种排序坐标
  
  for (i in c("cca","rda","db_rda")){
    
    scor=paste0("scor_",i)
    res=paste0(i,"_result")
    siteplot <- as.data.frame(get(scor)$sites[,1:2])
    envarrow <- as.data.frame(get(res)$CCA$biplot[,1:2])
    #envarrow <- as.data.frame(get(scor)$biplot[,1:2])
    speciesarrow <- as.data.frame(get(scor)$species[,1:2])
    
    test_p<- round(get(paste0(i,"_test"))$`Pr(>F)`[1],4)
    p1=get(paste0("p",i,"1"))
    p2=get(paste0("p",i,"2"))
    p=get(paste0("p",i))
    
    if(length(p)>1){
      print(p)
      print(paste0("p",i))
    }
    
    
    
    if(i=="cca"){
      leb="CCA"
      #print(paste0("p",i))
      #print(p)
    }
    if(i=="rda"){
      leb="RDA"
    }
    if(i=="db_rda"){
      leb="CAP"
    }
    for (g in opt$groups){
      
      #print("siteplot")
      #print(dim(siteplot))
      #print("fastmap")
      #print(dim(fastmap))
      #print("speciesarrow")
      #print(speciesarrow)
      siteplot$group=fastmap[,g]
      gg<-ggplot(data=siteplot,aes(x=siteplot[,1], y=siteplot[,2])) +
        geom_point(aes(color = group,shape=group),size = opt$size,alpha=opt$alpha) + 
        scale_shape_manual(name=g,values = myshape)+
        scale_color_manual(name=g,values = mycol)+
        #labs(title = paste("var= ",p,"%,"," pvalue=",test_p, sep = "") ) + 
        labs(title = paste("var= ",p,"%,"," pvalue=",test_p, sep = "") ) + 
        xlab(paste(leb,"1","(",p1,"%",")", sep = "")) + 
        ylab(paste(leb,"2","(",p2,"%",")", sep = "")) +
        geom_segment(data = envarrow, aes(x = 0, y = 0, xend = envarrow[,1], yend = envarrow[,2]),
                     colour = "blue", size = 1,
                     arrow = arrow(angle = 30, length = unit(0.4, "cm"))) +
        #geom_label_repel(data = envarrow, fill = NA,segment.colour = "black", aes(x = envarrow[,1], y = envarrow[,2], label = rownames(envarrow))) +
        geom_text_repel(data = envarrow, fill = NA,segment.colour = "black", aes(x = envarrow[,1], y = envarrow[,2], label = rownames(envarrow))) +
        geom_vline(aes(xintercept = 0), linetype = "dotted") +
        geom_hline(aes(yintercept = 0), linetype = "dotted") +
        theme_bw()+ theme(  
          panel.grid=element_blank(), 
          axis.text.x=element_text(colour="black"),
          axis.text.y=element_text(colour="black"),
          panel.border=element_rect(colour = "black"),
          legend.key = element_blank(),plot.title = element_text(hjust = 0.5))
      # 是否添加置信椭圆
      if (opt$ellipse ){
        gg = gg + stat_ellipse(aes(color=fastmap[,g]),level=0.68)
      }
      #是否添加样本名
      if (opt$label){
        gg = gg + geom_text_repel(data = siteplot,label = paste(siteplot), colour="black", size=2)
      }
      #是否添加物种箭头
      if (opt$arrowsp | s==2 ){
        gg = gg +
          #geom_segment(data = speciesarrow, aes(x = 0, y = 0, xend = speciesarrow[,1], yend = speciesarrow[,2]),colour = "red", size = 1,arrow = arrow(angle = 30, length = unit(0.4, "cm"))) +
          geom_text_repel(data = speciesarrow, fill = "white",segment.colour = "black", aes(x = speciesarrow[,1], y = speciesarrow[,2], label =rownames(speciesarrow)))
      }
      
      
      png(paste(opt$outdir,"/","scale",s,"_",g,"_",i,".png",sep = ""),res=300,w=opt$width*300,h=opt$height*300)
      print(gg)
      dev.off()	
      pdf(paste(opt$outdir,"/","scale",s,"_",g,"_",i,".pdf",sep = ""),w=opt$width,h=opt$height)
      print(gg)
      dev.off()
      
    }
  }
}


