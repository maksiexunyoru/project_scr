# load maSigPro library
library(maSigPro)
#加载包内模拟数据
data(data.abiotic)
data(edesign.abiotic)
#数据行列名称
#colnames(data.abiotic)
#rownames(edesign.abiotic)
#colnames(edesign.abiotic)
#rownames(data.abiotic)
#make.design.matrix 为完整的回归模型创建一个回归矩阵 degree=时间点-1
design <- make.design.matrix(edesign.abiotic, degree = 2)
#groups.vector包含了回归变量给实验组的分配。
design$groups.vector
#计算一个适合每个基因的回归方法p.vector。
#Q=FDR控制等级
fit <- p.vector(data.abiotic, design, Q = 0.05, MT.adjust = "BH", min.obs = 20)
#fit$i # returns the number of significant genes#返回重要基因的数量
#fit$alfa # gives p-value at the Q false discovery control level#在Q错误发现控制级别上给出p值
#fit$SELEC # is a matrix with the significant genes and their expression values#是一个具有重要基因及其表达值的基质
#一旦发现了重要的基因，maSigPro就会应用一个可变的选择程序来寻找每个基因的重要变量。这将最终被用来发现哪些是实验组之间的轮廓差异
#T.fit执行逐步回归
#step.method="backward"or"forward"
#在每个回归步骤中每个变量的p值，低于或高于给定的alfa时，变量就会进出模型。
#tstep也是一个列表。其元素sol是由逐步回归得到的统计结果矩阵。
tstep <- T.fit(fit, step.method = "backward", alfa = 0.05)
#根据我们想要看到结果的方式来生成重要基因的列表sigs.
#rsq是回归模型的r平方的最大值
#vars用于指示如何对变量进行分组以显示结果"groups""all""each"
sigs <- get.siggenes(tstep, rsq = 0.6, vars = "groups")
#names(sigs)
#names(sigs$sig.genes)
#names(sigs$sig.genes$ColdvsControl)
suma2Venn(sigs$summary[, c(2:4)])
suma2Venn(sigs$summary[, c(1:4)])
#使用see.genes()来可视化一组基因的结果
sigs$sig.genes$SaltvsControl$g
#see.genes()通过类似的轮廓对基因进行聚类分析
#k为数据分区的集群的数量。默认情况下为9,选择k.mclust=TRUE。
#cluster.method用于数据分区"hclust""km""Mclust"
pdf(file=paste("masig",".pdf",sep=""), height=6, width=10)
see.genes(sigs$sig.genes$ColdvsControl, show.fit = T, dis =design$dis,
          cluster.method="hclust" ,cluster.data = 1, k = 9)
dev.off()
#pdf(file=paste(opt$outdir,"/",opt$prefix,".km_plot.pdf",sep=""), height=opt$height, width=opt$width)
#print(p)
#dev.off()
