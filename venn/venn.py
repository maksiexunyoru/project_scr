from matplotlib_venn import venn3, venn3_circles
from matplotlib import pyplot as plt
import pandas as pd

# 读取数据
data = pd.read_csv("/home/wanghj/project_scr/venn/demo.txt", delimiter='\t')

# 数据转换为唯一值的列表
vec1 = data['PH3.500ppm up'].dropna().unique().tolist()
vec2 = data['PH3.500ppm down'].dropna().unique().tolist()
vec3 = data['H.1h40min up'].dropna().unique().tolist()
vec4 = data['H.1h40min down'].dropna().unique().tolist()
vec5 = data['P.H.1h40min up'].dropna().unique().tolist()
vec6 = data['P.H.1h40min down'].dropna().unique().tolist()

# 创建一个字典，每一个key都是一个集合名称，值是对应的集合
venn_data = {
    'vec1': set(vec1),
    'vec2': set(vec2),
    'vec3': set(vec3),
    'vec4': set(vec4),
    'vec5': set(vec5),
    'vec6': set(vec6),
}

# 调用matplotlib_venn的venn3函数画图
plt.figure(figsize=(8, 8))
venn = venn3(subsets=venn_data, set_labels=('vec1', 'vec2', 'vec3', 'vec4', 'vec5', 'vec6'))

# 显示图像
plt.show()
