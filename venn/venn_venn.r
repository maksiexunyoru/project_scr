# 加载R包，没有安装请先安装  install.packages("包名") 
library(venn)         #韦恩图（venn 包，适用样本数 2-7）
library(VennDiagram) 
library(purrr)

# 读取数据文件, 不转换列名
venn_dat <- read.delim("/home/wanghj/project_scr/venn/demo.txt", check.names = FALSE)                     

# 从文件中创建一个列表
venn_list <- list(venn_dat[,1], venn_dat[,2], venn_dat[,3], venn_dat[,4], venn_dat[,5], venn_dat[,6]) 

# 把列名赋值给列表的key值
names(venn_list) <- colnames(venn_dat[1:6])    

# 删除列表中每个向量中的NA
venn_list = purrr::map(venn_list,na.omit)      

# 创建png设备
png("/home/wanghj/project_scr/venn/demo_venn.png", h = 3000, w = 3000, res = 300)

#作图
venn(venn_list,
     zcolor='style', # 调整颜色，style是默认颜色，bw是无颜色，当然也可以自定义颜色
     opacity = 0.3,  # 调整颜色透明度
     box = F,        # 是否添加边框
     ilcs = 0.5,     # 数字大小
     sncs = 1        # 组名字体大小
     )

# 关闭png设备
dev.off()

# 创建pdf设备
pdf("/home/wanghj/project_scr/venn/demo_venn.pdf", h = 10, w = 10)

#作图
venn(venn_list,
     zcolor='style', # 调整颜色，style是默认颜色，bw是无颜色，当然也可以自定义颜色
     opacity = 0.3,  # 调整颜色透明度
     box = F,        # 是否添加边框
     ilcs = 0.5,     # 数字大小
     sncs = 1        # 组名字体大小
     )

# 关闭pdf设备
dev.off()

# 查看交集详情,并导出结果
inter <- get.venn.partitions(venn_list)
for (i in 1:nrow(inter)) inter[i,'values'] <- paste(inter[[i,'..values..']], collapse = '|')
inter <- subset(inter, select = -..values.. )
inter <- subset(inter, select = -..set.. )
write.table(inter, "/home/wanghj/project_scr/venn/result.csv", row.names = FALSE, sep = ',', quote = FALSE)
