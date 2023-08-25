#!/usr/bin/Rscript
############################################################################
#北京组学生物科技有限公司
#author huangls
#date 2021.07.30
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

parser <- ArgumentParser(description=' box plot and stat : ')


parser$add_argument("-m", "--metadata", type="character",required=T,
                    help="input metadata file path[required]",
                    metavar="filepath")
parser$add_argument( "-v", "--variate", type="character",nargs='+',required=F, default=NULL,
                     help=" variate  for stat [   ]",
                     metavar="variate")

parser$add_argument( "-g", "--group", type="character",required=T,
                     help="group name from metadata to test[required]",
                     metavar="group")
parser$add_argument( "-b", "--groupby", type="character",required=F, default=NULL,
                     help="a character vector containing the name of grouping variables. [default NULL]",
                     metavar="groupby")

parser$add_argument( "-l", "--genelist", type="character",required=F,default=NULL,
                     help=" gene list file variate  for stat [ NULL ]",
                     metavar="genelist")

parser$add_argument( "-G", "--geom", type="character",required=F,default="boxplot",
                     help="set type  of plot: boxplot, violin, splitviolin  [default=%(default)s]",
                     metavar="geom")
parser$add_argument( "--paired", action='store_true',
                       help="a logical indicating whether you want a paired test. Used only in t.test and in wilcox.test.   [optional, default:  %(default)s]")

parser$add_argument( "-p", "--palette", type="character",nargs="+",required=F, default=c("#e41a1c","#377eb8","#4daf4a","#984ea3","#ff7f00","#ffff33","#a65628","#f781bf","#999999"),
                     help="fill color palette [default  %(default)s]",
                     metavar="palette")
parser$add_argument("-T", "--title", type="character", default="",
                    help="the label for main title [optional, default: %(default)s]",
                    metavar="title")
parser$add_argument( "-x", "--xlab", type="character",required=F, default="",
                     help="input xlab [default %(default)s]",
                     metavar="xlab")
parser$add_argument( "-y", "--ylab", type="character",required=F, default="value",
                     help="input ylab [default %(default)s]",
                     metavar="ylab")
parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default %(default)s]",
                     metavar="path")
parser$add_argument("-n", "--name", type="character", default="demo",
                    help="out file name prefix [default %(default)s]",
                    metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=5,
                     help="the height of pic   inches  [default %(default)s]",
                     metavar="number")
parser$add_argument("-W", "--width", type="double", default=3,
                    help="the width of pic   inches [default %(default)s]",
                    metavar="number")

opt <- parser$parse_args()

if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}


if(is.null(opt$genelist) && is.null(opt$variate)){
	stop("please set  --genelist or --variate  option for comparing ")
}

#包的加载

package_list <- c("tidyverse","reshape2","RColorBrewer","ggpubr","ggbeeswarm","rstatix")
# 判断R包加载是否成功如果加载不成功自动安装
for(p in package_list){
  if(!suppressWarnings(suppressMessages(require(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))){
    install.packages(p,  warn.conflicts = FALSE)
    suppressWarnings(suppressMessages(library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)))
  }
}
#############################################3

GeomSplitViolin <- ggproto("GeomSplitViolin", GeomViolin, draw_group = function(self, data, ..., draw_quantiles = NULL){
  data <- transform(data, xminv = x - violinwidth * (x - xmin), xmaxv = x + violinwidth * (xmax - x))
  grp <- data[1,'group']
  newdata <- plyr::arrange(transform(data, x = if(grp%%2==1) xminv else xmaxv), if(grp%%2==1) y else -y)
  newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
  newdata[c(1,nrow(newdata)-1,nrow(newdata)), 'x'] <- round(newdata[1, 'x']) 
  if (length(draw_quantiles) > 0 & !scales::zero_range(range(data$y))) {
    stopifnot(all(draw_quantiles >= 0), all(draw_quantiles <= 1))
    quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
    aesthetics <- data[rep(1, nrow(quantiles)), setdiff(names(data), c("x", "y")), drop = FALSE]
    aesthetics$alpha <- rep(1, nrow(quantiles))
    both <- cbind(quantiles, aesthetics)
    quantile_grob <- GeomPath$draw_panel(both, ...)
    ggplot2:::ggname("geom_splitviolin", grid::grobTree(GeomPolygon$draw_panel(newdata, ...), quantile_grob))
  }  else {
    ggplot2:::ggname("geom_splitviolin", GeomPolygon$draw_panel(newdata, ...))
  }
})

geom_splitviolin <- function (mapping = NULL, data = NULL, colour=NA,stat = "ydensity", position = "identity", ..., draw_quantiles = NULL, trim = TRUE, scale = "area", na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  layer(data = data, mapping = mapping, stat = stat, geom = GeomSplitViolin,position = position, show.legend = show.legend, inherit.aes = inherit.aes, params = list(trim = trim, colour=colour, scale = scale, draw_quantiles = draw_quantiles, na.rm = na.rm, ...))
}

#######################################################



metadata<-read.table(opt$metadata,header=T,check.names = F,stringsAsFactors = F,sep="\t",comment.char = "")

#head(metadata)
#c(opt$group,opt$groupby,opt$variate)


variate=NULL

if(is.null(opt$genelist)){
	variate=opt$variate

}else{
	df<-read.table(opt$genelist,header=T,check.names = F,stringsAsFactors = F,sep="\t",comment.char = "")
	variate=df[,1]
	
}

variate=variate[variate%in%colnames(metadata)]


mydata<-metadata[,c(opt$group,opt$groupby,variate),drop=F]


#head(mydata)
df<-mydata%>% pivot_longer(cols=starts_with(variate), names_to = "key", values_to = "value")

#head(df)

groupby=NULL

if(! is.null(opt$groupby)){
  groupby=paste0(".~",opt$groupby)
}

if(length(variate)<=50){
if( opt$geom=="boxplot"){
#print(head(df)) 

  p <-ggplot(data=df ,aes(x=key,y=value, fill=get(opt$group))) +
    labs(x=opt$xlab,y=opt$ylab,title=opt$title,fill=opt$group)+
    #scale_fill_viridis_d( option = "D")+
    #geom_violin(alpha=0.5, position = position_dodge(width = .75),size=1,color=NA) +
    geom_boxplot(notch = FALSE,  outlier.size = -1, color="black",lwd=0.5, alpha = 0.7,show.legend = T)+
    # geom_point( shape = 21,size=2, position = position_jitterdodge(), color="black",alpha=1)+
    ggbeeswarm::geom_quasirandom(shape = 21,size=1, dodge.width = .75, color="black",alpha=.5,show.legend = F)
  
}

head(df)
if( opt$geom=="violin"){
  p <-ggplot(data=df ,aes(x=key,y=value, fill=get(opt$group))) +
    labs(x=opt$xlab,y=opt$ylab,title=opt$title,fill=opt$group)+
    #scale_fill_viridis_d( option = "D")+
    geom_violin(alpha=0.5, position = position_dodge(width = .75),size=0.5,color="black") +
    geom_boxplot(notch = FALSE,outlier.size = -1, color="black",lwd=0.5, alpha = 0.7,show.legend = F)+
    # geom_point( shape = 21,size=2, position = position_jitterdodge(), color="black",alpha=1)+
    ggbeeswarm::geom_quasirandom(shape = 21,size=1, dodge.width = .75, color="black",alpha=.5,show.legend = F)
    

}

if( opt$geom=="splitviolin"){
  p <-ggplot(data=df ,aes(x=key,y=value, fill=get(opt$group))) +
    labs(x=opt$xlab,y=opt$ylab,title=opt$title,fill=opt$group)+
    #scale_fill_viridis_d( option = "D")+
    geom_splitviolin(alpha=1, position = position_dodge(width = .80),size=0.5,color=NA) +
    geom_boxplot(notch = FALSE,position = position_dodge(width = .55),outlier.size = -1, color="black",width=0.1,lwd=0.2,alpha = 1,show.legend = F)
    # geom_point( shape = 21,size=2, position = position_jitterdodge(), color="black",alpha=1)+
    #ggbeeswarm::geom_quasirandom(shape = 21,size=2, dodge.width = .75, color="black",alpha=.5,show.legend = F)

}

#print(head(df))
print(opt$palette)
p<-p+  scale_fill_manual(values = opt$palette)+
  #facet_wrap(~key)+
  facet_grid(groupby)+
  theme_bw()+ theme(
    panel.grid=element_blank(),
    axis.text.x=element_text(colour="black",angle=45, hjust=1),
    axis.text.y=element_text(colour="black"),
    panel.border=element_rect(colour = "black"),
    legend.key = element_blank(),
    plot.title = element_text(hjust = 0.5))

png(filename=paste0(opt$outdir,"/",opt$name,".",opt$geom,".png"), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(p)
dev.off()
pdf(file=paste0(opt$outdir,"/",opt$name,".",opt$geom,".pdf"), height=opt$height, width=opt$width)
print(p)
dev.off()

}else{
	print("skip boxplot, variate number > 50")

}




#head(mydata)
#t检验


#variate=gsub('^(.*)$','`\\1`',variate)


variate=gsub(' ','.xxxxx.',variate)
variate=gsub('\\+','.yyyyy.',variate)

variate=gsub('\\(','.aaaaa.',variate)

variate=gsub('\\)','.bbbbb.',variate)
variate=gsub('-','.zzzzz.',variate)

#variate=gsub('^(.*)$','`\\1`',variate)


colnames(mydata)<-c(opt$group,opt$groupby,variate)



if(length(variate)==1){
  f<-as.formula(paste(variate,"~",opt$group))
}else{
   f<-as.formula(paste("c(",paste(variate,collapse = ","),")","~",opt$group))
}


  
  if(is.null(opt$groupby)){
    
    t.result<-compare_means( f, data = mydata,paired =opt$paired, method = "t.test") 
    w.result<-compare_means( f, data = mydata,paired =opt$paired, method = "wilcox.test") 
    
    
    t.result$.y.<-gsub('\\.xxxxx\\.'," ",t.result$.y.)
    t.result$.y.<-gsub('\\.yyyyy\\.',"+",t.result$.y.)
    t.result$.y.<-gsub('\\.aaaaa\\.',"(",t.result$.y.)
    t.result$.y.<-gsub('\\.bbbbb\\.',")",t.result$.y.)
    t.result$.y.<-gsub('\\.zzzzz\\.',"-",t.result$.y.)
    w.result$.y.<-gsub('\\.xxxxx\\.'," ",t.result$.y.)
    w.result$.y.<-gsub('\\.yyyyy\\.',"+",t.result$.y.)
    w.result$.y.<-gsub('\\.aaaaa\\.',"(",t.result$.y.)
    w.result$.y.<-gsub('\\.bbbbb\\.',")",t.result$.y.)
    w.result$.y.<-gsub('\\.zzzzz\\.',"-",t.result$.y.)
    write.table(rbind(t.result,w.result),file =  paste0(opt$outdir,"/",opt$name,".",opt$group,"_t.test_and_wilcox.tsv"),quote =F ,row.names =F,sep = "\t" )
  }else{
    
    t.result<-compare_means( f, data = mydata,paired =opt$paired, method = "t.test", group.by=opt$groupby) 
    w.result<-compare_means( f, data = mydata,paired =opt$paired , method = "wilcox.test", group.by=opt$groupby) 
    
    t.result$.y.<-gsub('\\.xxxxx\\.'," ",t.result$.y.)
    t.result$.y.<-gsub('\\.yyyyy\\.',"+",t.result$.y.)
    t.result$.y.<-gsub('\\.aaaaa\\.',"(",t.result$.y.)
    t.result$.y.<-gsub('\\.bbbbb\\.',")",t.result$.y.)
    t.result$.y.<-gsub('\\.zzzzz\\.',"-",t.result$.y.)
    w.result$.y.<-gsub('\\.xxxxx\\.'," ",t.result$.y.)
    w.result$.y.<-gsub('\\.yyyyy\\.',"+",t.result$.y.)
    w.result$.y.<-gsub('\\.aaaaa\\.',"(",t.result$.y.)
    w.result$.y.<-gsub('\\.bbbbb\\.',")",t.result$.y.)
    w.result$.y.<-gsub('\\.zzzzz\\.',"-",t.result$.y.)
    write.table(rbind(t.result,w.result),file = paste0(opt$outdir,"/",opt$name,".",opt$groupby,"_",opt$group,"_t.test_and_wilcox.tsv"),quote =F ,row.names =F,sep = "\t" )
  }
  





############################方差检验######################################
mygroup<-mydata[,opt$group]
#mygroup

if(nlevels(as.factor(mygroup))>2){
  f<-as.formula(paste(paste("c(",variate,")"),"~",opt$group))
  
    if(is.null(opt$groupby)){
      
      anova.result<-compare_means( f, data = mydata, method = "anova")
      stat.test <- aov(f, data = mydata) %>%tukey_hsd()
      
      
      
      anova.result$.y.<-gsub('\\.xxxxx\\.'," ",anova.result$.y.)
      anova.result$.y.<-gsub('\\.yyyyy\\.',"+",anova.result$.y.)
      anova.result$.y.<-gsub('\\.aaaaa\\.',"(",anova.result$.y.)
      anova.result$.y.<-gsub('\\.bbbbb\\.',")",anova.result$.y.)
      anova.result$.y.<-gsub('\\.zzzzz\\.',"-",anova.result$.y.)
      stat.test$term<-gsub('\\.xxxxx\\.'," ",stat.test$term)
      stat.test$term<-gsub('\\.yyyyy\\.',"+",stat.test$term)
      stat.test$term<-gsub('\\.aaaaa\\.',"(",stat.test$term)
      stat.test$term<-gsub('\\.bbbbb\\.',")",stat.test$term)
      stat.test$term<-gsub('\\.zzzzz\\.',"-",stat.test$term)
      
      
      
      
      
      write.table(anova.result,file = paste0(opt$outdir,"/",opt$name,".",opt$group,"_anova.global.tsv"),quote =F,row.names =F,sep = "\t" )
      write.table(stat.test,file = paste0(opt$outdir,"/",opt$name,".",opt$group,"_anova.tukey_hsd.tsv"),quote =F,append=T ,row.names =F,sep = "\t")
    }else{
      #t.result<-compare_means( f, data = mydata, method = "anova", group.by=opt$groupby) 
      #w.result<-compare_means( f, data = mydata, method = "kruskal.test", group.by=opt$groupby) 
      #write.csv(rbind(t.result,w.result),file = paste(i,group.by=opt$groupby,opt$group,"anova_and_kruskal",".csv",sep="_"),quote =F )
    }
    
  
}






