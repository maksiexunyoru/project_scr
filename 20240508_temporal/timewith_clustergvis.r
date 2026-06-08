#! /usr/bin/env Rscript

library (dplyr)


# set a seed to make the results reproducible
set.seed(123)

# Load the data
setwd('/home/wanghj/live/20240508_temporal')

data = read.delim('degs_data.txt', row.names = 1, check.names = FALSE) %>% as.matrix()
data = data[1:5000,]


##################################################
library (Mfuzz)

### read the data
cset = new("ExpressionSet",exprs = data)

# Filter genes with low expression or low variation
cset = filter.std(cset, min.std = 0)

# Standardise the data
cset = standardise(cset)


# Manually define the number of clusters
cluster_num = 10
#  The optimal m-value is evaluated
m = mestimate(cset)

# Perform the fuzzy c-means clustering 
plot_res = mfuzz(cset, c = cluster_num, m = m)

# plot the results
mfuzz.plot2(cset,
           cl = plot_res,
           mfrow = c(2,5),
           time.labels = colnames(cset),
           x11 = FALSE
)





##################################################
### plot with ClusterGVis
library (ClusterGVis)

# define a optimal cluster numbers
getClusters(exp = data)  # with a low TWSS

# using c-means for clustering (or type kmeans to use kmeans clustering method)
cset <- clusterData(exp = data,
                  cluster.method = "mfuzz",
                  cluster.num = 8)


# Only the gene and cluster columns are extracted
wide_data = cset$wide.res[,c("gene","cluster")]

write.table (wide_data, 'cluster_result.txt', sep = '\t', quote = F, row.names = F)

# plot the line plot
pdf('line.pdf')
visCluster(object = cset,
           plot.type = "line",
           ms.col = c("green","orange","red"),
           add.mline = FALSE)
dev.off()
# plot the heatmap
pdf('heatmap.pdf')
visCluster(object = cset,
           plot.type = "heatmap",
           column_names_rot = 45,
           ctAnno.col = ggsci::pal_npg()(8))
dev.off()
# plot both in one pdf 
pdf('test.pdf')
visCluster(object = cset,
           plot.type = "both",
           column_names_rot = 45,
           ctAnno.col = ggsci::pal_npg()(8),
           add.box = T)
dev.off()
