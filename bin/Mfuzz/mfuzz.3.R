#!/path/to/Rscript
#R包
library("argparse")
#创建一个 ArgumentParser 对象
parser <- ArgumentParser(description='Mfuzz analysis')
parser$add_argument("-i", "--data", type="character",required=T,
                    help="input data  file  path[required]")
parser$add_argument("-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]")
parser$add_argument("-t", "--thres", type="double", default=0.25,
                     help="threshold for excluding genes. If the percentage of missing values (indicated by NA in the expression matrix) is larger than thres, the corresponding gene will be excluded [default 0.25]")
parser$add_argument("-m", "--min", type="integer", default=0,
                     help="threshold for minimum standard deviation. If the standard deviation of a gene's expression is smaller than min.std the corresponding gene will be excluded.[default 0]")
parser$add_argument("-c", "--cluster", type="integer", default=6,
                     help="munber of cluster [default 3]")
parser$add_argument("-n", "--name", type="character",help="cl name less")
parser$add_argument("-x", "--x_axis", type="integer",default=2,
                     help="picture placement [default 2]")
parser$add_argument("-y", "--y_axis", type="integer",default=3,
                     help="picture placement [default 3]")
parser$add_argument("-H", "--height", type="double",default=5,
                    help="picture height [default 6]")
parser$add_argument("-W", "--width", type="double",default=6,
                    help="picture width [default 10]")
opt <- parser$parse_args()
## 加载R包
library("Mfuzz")
## 导入基因表达量
df<-read.table(opt$data,header=T,check.names = F,row.names=1,stringsAsFactors = F,sep="\t",comment.char = "")
## 转换格式
gene_tpm <- data.matrix(df)
eset <- new("ExpressionSet",exprs = gene_tpm)
## 过滤缺失超过25%的基因
gene.r <- filter.NA(eset, thres=opt$thres)
## mean填补缺失
gene.f <- fill.NA(gene.r,mode="mean")
## knn/wknn方法表现更好，但是计算起来比较复杂
#gene.f <- fill.NA(gene.r,mode="knn")
#gene.f <- fill.NA(gene.r,mode="wknn")
## 过滤标准差为0的基因
pdf(file=paste(opt$outdir,"/",opt$name,".cl.pdf",sep=""),height =6,width =7)
tmp <- filter.std(gene.f,min.std=opt$min)
dev.off()
## 标准化
gene.s <- standardise(tmp)
## 计算最佳的m值
## 聚类
cl <- mfuzz(gene.s, c = opt$cluster, m = mestimate(gene.s))
## 查看每类基因数目
cl$size
## 查看每类基因ID
cl$cluster[cl$cluster == 1]
## 输出基因ID
write.table(cl$cluster,file = paste(opt$outdir,"/","mun_gene_clu.txt",sep = ""),quote=F,row.names=T,col.names=F,sep="\t")
## 绘制折线图
pdf(file=paste(opt$outdir,"/",opt$name,".pdf",sep=""), height=opt$height, width=opt$width)
mfuzz.plot(gene.s,cl,mfrow=c(opt$x_axis,opt$y_axis),new.window= FALSE)
dev.off()
png(filename=paste(opt$outdir,"/",opt$name,".png",sep=""),height=opt$height*200, width=opt$width*200,res = 300)
mfuzz.plot(gene.s,cl,mfrow=c(opt$x_axis,opt$y_axis),new.window= FALSE)
dev.off()
