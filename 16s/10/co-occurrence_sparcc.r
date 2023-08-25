library("argparse")

p <- "argparse"
parser <- ArgumentParser(description='net work  co occor')

parser$add_argument( "-i", "--input", type="character",required=T,
                     help="input the abs abundance of tax in each sample,[required]",
                     metavar="filepath")
parser$add_argument( "-t", "--algorithm", type="character",required=F,default="SparCC",
                     help="Name of algorithm used to compute correlations (SparCC| pearson | spearman | kendall) [default=SparCC]",
                     metavar="algorithm")
parser$add_argument( "-X", "--threshold", type="double",required=F,default=NULL,
                     help=" threshold to filter low abundance otu [default=NULL]",
                     metavar="threshold")
parser$add_argument( "-p", "--pvalue", type="double",default="0.05",required=F,
                     help=" Correlation P value threshold [default 0.05 ]",
                     metavar="double")
parser$add_argument( "-r", "--correlation", type="double",default="0.6",required=F,
                     help="Correlation coefficent threshold [default 0.6 ]",
                     metavar="double")
parser$add_argument( "-c", "--cluster", type="character",default="cluster_fast_greedy",required=F,
                     help="Community structure sub module cluster method,cluster_edge_betweenness/cluster_fast_greedy/cluster_infomap/cluster_label_prop/cluster_leading_eigen/cluster_louvain/cluster_optimal/cluster_spinglass/cluster_walktrap,[default cluster_fast_greedy]",
                     metavar="cluster")
parser$add_argument( "-l", "--layout", type="character",default="fr",required=F,
                     help="set Network display style,c('star', 'circle', 'gem', 'dh', 'graphopt', 'grid', 'mds', 'randomly', 'fr', 'kk', 'drl', 'lgl'),[default fr]",
                     metavar="style")
parser$add_argument("-v", "--isolated", action='store_true',
                    help="delete isolated vertex [optional, default: False]")
parser$add_argument("-L", "--label.node", action='store_true',
                    help="show node name [optional, default: False]")

parser$add_argument("-m", "--main", type="character", default="Co-occurrence network",required=F,
                    help="out file main title [default demo]",
                    metavar="character")
parser$add_argument( "-C", "--color", type="character",nargs='+',required=F,default=c("blue", "white", "red"),
                     help="color map of heatmap, give three color [default=c('blue', 'white', 'red')",
                     metavar="color")

parser$add_argument( "-o", "--outdir", type="character", default=getwd(),
                     help="output file directory [default cwd]",
                     metavar="path")
parser$add_argument("-n", "--name", type="character", default="demo",
                    help="out file name prefix [default demo]",
                    metavar="prefix")
parser$add_argument( "-H", "--height", type="double", default=9,
                     help="the height of pic   inches  [default 9]",
                     metavar="number")
parser$add_argument("-W", "--width", type="double", default=12,
                    help="the width of pic   inches [default 8]",
                    metavar="number")



opt=parser$parse_args()
opt$outdir='/share/nas5/wanghj/project/zx-20221012-281_16s_40pig/1/ann/10.network/co-occurrence_network'
opt$input='/share/nas5/wanghj/project/zx-20221012-281_16s_40pig/1/ann/3.export_data/taxa_summary/absolute_abundance/feature_table_tax_rare_L3.txt' 
opt$onput='/share/nas5/wanghj/project/zx-20221012-281_16s_40pig/1/ann/10.network/co-occurrence_network'
opt$name='class' 
opt$threshold='0.001'
opt$isolated= 'v'
opt$correlation = '0.6'
opt$threshold = '0.001'
opt$cluster = 'cluster_fast_greedy'





if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE) ){
    stop(paste("dir.create failed: outdir=",opt$outdir,sep=""))
  }
}


library(igraph, warn.conflicts = FALSE)
library(ggraph, warn.conflicts = FALSE)
library(psych)
library('getopt')
library("stringr")
library(dplyr)
library("RColorBrewer")
myColor=c(brewer.pal(8, "Set2"),brewer.pal(12, "Paired"),brewer.pal(9, "Set3"),brewer.pal(8, "Dark2"))













#################################function############################################
#获取网络属性
net_pro<-function(igraph){  
  # network property
  # 边数量 The size of the graph (number of edges)
  num.edges <- length(E(igraph)) # length(curve_multiple(igraph))
  num.edges
  # 顶点数量 Order (number of vertices) of a graph
  num.nodes <- length(V(igraph))# length(diversity(igraph, weights = NULL, vids = 	V(igraph)))
  num.nodes
  # 连接性(connectance) 网络中物种之间实际发生的相互作用数之和（连接数之和）占总的潜在相互作用数（连接数）的比例，可以反映网络的复杂程度
  connectance <- edge_density(igraph,loops=FALSE)# 同 graph.density;loops如果为TRUE,允许自身环（self loops即A--A或B--B）的存在
  connectance
  # 平均度(Average degree)
  average.degree <- mean(igraph::degree(igraph))# 或者为2M/N,其中M 和N 分别表示网络的边数和节点数。
  average.degree
  # 平均路径长度(Average path length)
  average.path.length <- average.path.length(igraph) # 同mean_distance(igraph) # mean_distance calculates the average path length in a graph
  average.path.length
  # 直径(Diameter)
  diameter <- diameter(igraph, directed = FALSE, unconnected = TRUE, weights = NA)
  diameter
  # 群连通度 edge connectivity / group adhesion
  edge.connectivity <- edge_connectivity(igraph)
  edge.connectivity
  # 聚集系数(Clustering correlation)：分局域聚类系数和全局聚集系数，是反映网络中节点的紧密关系的参数，也称为传递性。整个网络的全局聚集系数C表征了整个网络的平均的“成簇性质”。
  clustering.correlation <- transitivity(igraph) 
  clustering.correlation
  no.clusters <- no.clusters(igraph)
  no.clusters
  # 度中心性(Degree centralization)
  centralization.degree <- centralization.degree(igraph)$centralization
  centralization.degree
  # 介数中心性(Betweenness centralization)
  centralization.betweenness <- centralization.betweenness(igraph)$centralization 
  centralization.betweenness
  # 紧密中心性(Closeness centralization)
  #centralization.closeness <- centralization.closeness(igraph)$centralization
  #centralization.closeness
  
  num.pos.edges<-sum(E(igraph)$weight>0)# number of postive correlation
  num.neg.edges<-sum(E(igraph)$weight<0)# number of negative correlation
  
  igraph.network.pro <- rbind(num.edges,num.pos.edges,num.neg.edges,num.nodes,connectance,average.degree,average.path.length,diameter,edge.connectivity,clustering.correlation,no.clusters,centralization.degree,centralization.betweenness)
  rownames(igraph.network.pro)<-c("num.edges","num.pos.edges","num.neg.edges","num.nodes","connectance","average.degree","average.path.length","diameter","edge.connectivity","clustering.correlation","no.clusters","centralization.degree","centralization.betweenness")
  colnames(igraph.network.pro)<- "value"
  igraph.network.pro
}

#获取点的属性
node_pro<-function(igraph,cluster){  
  #节点名称
  ID=V(igraph)$name
  # 节点度
  degree<-igraph::degree(igraph)
  # 节点度中心性
  igraph.cen.degree<-centralization.degree(igraph)$res
  # 节点介数中心性
  igraph.betweenness<-centralization.betweenness(igraph)$res
  # 节点中心性
  igraph.closeness<-centralization.closeness(igraph)$res
  #聚类子网络模块
  mycluster=get(cluster)
  fc = mycluster(igraph,weights =NULL)
  #模块性值
  modularity = modularity(igraph,membership(fc))
  module = membership(fc)
  
  phylum.name=V(igraph)$phylum
  taxa=V(igraph)$taxa
  absolute_abundance=V(igraph)$abundance
  
  
  
  igraph.node.pro <- cbind(ID,phylum.name,degree,absolute_abundance,igraph.closeness,igraph.betweenness,igraph.cen.degree,module,taxa)
  colnames(igraph.node.pro)<-c("node.id","node.phylum","node.degree","node.mean.abundance","node.closeness","node.betweenness","node.cen.degree","node.sub.cluster","taxonomy")
  igraph.node.pro
}

#获取线的属性
edge_pro<-function(igraph){  
  # 连线名称
  el=as_edgelist(igraph)
  # 连线相关性
  weight=E(igraph)$weight
  igraph.node.pro <- data.frame(el[,1],el[,2],weight)
  colnames(igraph.node.pro)<-c("edge.id1","edge.id2","correlation")
  igraph.node.pro
}
###############################################################################################
#数据读入
df<-read.table(opt$input,sep="\t",skip=1,row.names=1,header = TRUE,check.names=FALSE,comment.char="")

if ("taxonomy" %in% colnames(df)){
  df <- subset(df, select = -taxonomy )
}

if(!is.null(opt$threshold)){
  otu_file.t=t(df)
  otu_file.t <- otu_file.t[,colSums(otu_file.t)/sum(otu_file.t)>=opt$threshold]
  df=as.data.frame(t(otu_file.t))
}


#处理第一列物种分类名字，没有物种名字的全部归为Other
spe.names<-str_split(rownames(df),";",simplify=T)
taxa<-rownames(df)

#去掉分类标识
spe.name<-str_replace(spe.names[,ncol(spe.names)],"^\\w__","")
phylum.name<-str_replace(spe.names[,2],"^\\w__","")

#去掉无分类名字的物种

select.otu=!(spe.name=="" | spe.name=="Other" | phylum.name=="" |phylum.name=="Other"|grepl("uncultured|Unknown|metagenome|unidentified",spe.name,ignore.case=T))
df<-df[select.otu,]

spe.name=spe.name[select.otu]
phylum.name=phylum.name[select.otu]
taxa=taxa[select.otu]

#去掉第一列物种分类
rownames(df)<-spe.name

#相对丰度过滤
relative_abundance <-  rowMeans(t(t(df)/colSums(df)))
absolute_abundance <-  rowMeans(df)

#输出矩阵 Sparcc
otu_file=paste(opt$outdir,"/",opt$name,".matrix_abs.txt",sep="")
write.table(as.data.frame(df),file= otu_file, quote= F,sep = "\t",row.name = T ,col.name = T)


python="/share/work/biosoft/SparCC/spracc_env/bin/python"
sparcc="/share/work/biosoft/SparCC/yonatanf-sparcc-05f4d3f31d77/SparCC.py"
MakeBootstraps="/share/work/biosoft/SparCC/yonatanf-sparcc-05f4d3f31d77/MakeBootstraps.py"
PseudoPvals="/share/work/biosoft/SparCC/yonatanf-sparcc-05f4d3f31d77/PseudoPvals.py"

if( !file.exists(paste(opt$outdir,"/",opt$name,".corr_r.txt",sep="")) & !file.exists(paste(opt$outdir,"/",opt$name,".corr_p.txt",sep="")) ){
  shell_cmd<-paste(python,sparcc ,otu_file,
                   "-a",opt$algorithm,
                   "-c", paste(opt$outdir,"/",opt$name,".corr_r.txt",sep=""), 
                   "-v",paste(opt$outdir,"/",opt$name,".corr_cov.txt",sep=""),sep=" ")
  print(shell_cmd)
  grep_out<-system(shell_cmd, intern = TRUE)
  cat(grep_out)
  
  shell_cmd<-paste(python,MakeBootstraps ,otu_file,"-t", "boot#","-p",paste0(opt$outdir,"/Resamplings.",opt$name,"/"),sep=" ")
  print(shell_cmd)
  grep_out<-system(shell_cmd, intern = TRUE)
  cat(grep_out)
  
  for(i in 0:99){
    
    shell_cmd<-paste(python,sparcc ,paste0(opt$outdir,"/Resamplings.",opt$name,"/","boot",i),
                     "-a",opt$algorithm,
                     "-c", paste0(opt$outdir,"/Resamplings.",opt$name,"/","corr_r",i), 
                     "-v",paste0(opt$outdir,"/Resamplings.",opt$name,"/","corr_cov",i),sep=" ")
    print(shell_cmd)
    grep_out<-system(shell_cmd, intern = TRUE)
    cat(grep_out)
  }
  
  #$od/${prefix}_sparcc.txt $od/Bootstraps/${prefix}_sim_cor_#.txt 100 -o $od/${prefix}_pvals_two_sided.txt -t 'two_sided'\n";
  shell_cmd<-paste(python,PseudoPvals ,paste(opt$outdir,"/",opt$name,".corr_r.txt",sep=""),
                   paste0(opt$outdir,"/Resamplings.",opt$name,"/","corr_r#"),100,
                   "-o", paste0(opt$outdir,"/",opt$name,".corr_p.txt"),sep=" ")
  print(shell_cmd)
  grep_out<-system(shell_cmd, intern = TRUE)
  cat(grep_out)
}

# 计算OTU间两两相关系数矩阵  "pearson" "spearman" or "kendall"

occor.r = read.table(paste(opt$outdir,"/",opt$name,".corr_r.txt",sep=""),sep="\t",row.names=1,header = TRUE,check.names=FALSE,comment.char="")
#head(occor.r)
# 取相关性矩阵R值
occor.p = read.table(paste(opt$outdir,"/",opt$name,".corr_p.txt",sep=""),sep="\t",row.names=1,header = TRUE,check.names=FALSE,comment.char="")
#head(occor.p)
# 取相关性矩阵p值

# 确定物种间存在相互作用关系的阈值，将相关性R矩阵内不符合的数据转换为0
occor.r[occor.p>=opt$pvalue|abs(occor.r)<opt$correlation] = 0

#head(occor.r)
#rowSums(occor.r)
occor.r=as.matrix(occor.r)
# 构建igraph对象
igraph = graph_from_adjacency_matrix(occor.r,mode="undirected",weighted=TRUE,diag=FALSE)

#设置点的一些属性
V(igraph)$phylum=phylum.name
V(igraph)$taxa=as.character(taxa)
V(igraph)$abundance=absolute_abundance
# 是否去掉孤立顶点，根据自己实验而定
if(opt$isolated ){
  bad.vs = V(igraph)[degree(igraph) == 0]
  igraph = delete.vertices(igraph, bad.vs)
}

#保存网络信息，方便后续个性化分析
network=net_pro(igraph)
edges=edge_pro(igraph)
nodes=node_pro(igraph,opt$cluster)
write.table(network,file= paste(opt$outdir,"/",opt$name,".network_attributes.txt",sep=""), quote= F,sep = "\t",row.name = T ,col.name = T)
write.table(edges,file= paste(opt$outdir,"/",opt$name,".edge_info.txt",sep=""),quote= F,sep = "\t",row.name = F ,col.name = T)
write.table(nodes,file= paste(opt$outdir,"/",opt$name,".node_info.txt",sep=""),quote= F,sep = "\t",row.name = F ,col.name = T)

#ggraph 绘制网络图
set.seed(123)
edges$type=ifelse(as.double(edges$correlation)>0, "positive", "negative")
g = graph_from_data_frame(edges, directed = FALSE, nodes)

g


p=ggraph(g, layout = opt$layout) + 
  geom_edge_link(aes(color =type,width=abs(as.double(correlation))),alpha=0.9,show.legend = F) + 
  #geom_node_point(aes(size=as.double(node.degree),fill=node.phylum),alpha=0.9,color="#000000",show.legend = F,shape = 21) +  #按照门填色
  geom_node_point(aes(size=as.double(node.degree),fill=node.sub.cluster),alpha=0.9,color="#000000",show.legend = F,shape = 21) +   #按照子模块填色
  scale_size(range = c(5,15),name="degree")+  #node半径范围
  scale_fill_manual(values=myColor,name="cluster")+
  scale_edge_width_continuous(range = c(1, 3),name="abs(correlation)") +  #连线的粗细范围
  scale_edge_colour_manual(name="type",values=c(positive="#e41a1c",negative="#377eb8"))+
  theme_void()
#theme_graph()

if (opt$label.node){
  p=p+geom_node_text(aes(label = name), repel=TRUE)
}

png(filename=paste(opt$outdir,"/",opt$name,".",opt$layout,".cluster.png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(p)
dev.off()

pdf(file=paste(opt$outdir,"/",opt$name,".",opt$layout,".cluster.pdf",sep=""), height=opt$height, width=opt$width)
print(p)
dev.off()

#按照phylum 填充颜色
p=ggraph(g, layout = opt$layout) + 
  geom_edge_link(aes(color =type,width=abs(as.double(correlation))),alpha=0.9,show.legend = F) + 
  #geom_node_point(aes(size=as.double(node.degree),fill=node.phylum),alpha=0.9,color="#000000",show.legend = F,shape = 21) +  #按照门填色
  geom_node_point(aes(size=as.double(node.degree),fill=node.phylum),alpha=0.9,color="#000000",show.legend = F,shape = 21) +   #按照子模块填色
  scale_size(range = c(5,15),name="degree")+  #node半径范围
  scale_fill_manual(values=myColor,name="phylum")+
  scale_edge_width_continuous(range = c(1, 3),name="abs(correlation)") +  #连线的粗细范围
  scale_edge_colour_manual(name="type",values=c(positive="#e41a1c",negative="#377eb8"))+
  theme_void()
#theme_graph()

if (opt$label.node){
  p=p+geom_node_text(aes(label = name), repel=TRUE)
}

if(nrow(nodes)<60){
  p=p+geom_node_text(aes(label = name), repel=TRUE)
}

png(filename=paste(opt$outdir,"/",opt$name,".",opt$layout,".phylum.png",sep=""), height=opt$height*300, width=opt$width*300, res=300, units="px")
print(p)
dev.off()

pdf(file=paste(opt$outdir,"/",opt$name,".",opt$layout,".phylum.pdf",sep=""), height=opt$height, width=opt$width)
print(p)
dev.off()
