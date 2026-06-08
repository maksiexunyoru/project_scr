# -*- coding: utf-8 -*-
import pandas as pd
import glob
import os
import re

def format_num(num):
    """
    对小于0.001的数使用科学记数法，其它的保留3位小数
    """
    return f"{num:.1e}" if num < 0.001 else f"{num:.3f}"

# 找到所有'ssgse*.csv'文件
files = glob.glob('./ssgse*.csv')

data = []

# 遍历每个文件
for file in files:
    # 使用正则表达式提取细胞类型
    match = re.search('ssgse_(.*)_group', os.path.basename(file))
    cell_type = match.group(1)

    # 读取文件内容
    df = pd.read_csv(file)
    
    # 提取T-test的p.adj并进行四舍五入
    t_test_p_adj = format_num(df.loc[df['method'] == 'T-test', 'p.adj'].values[0])
    
    # 提取Wilcoxon test的p.adj并进行四舍五入
    wilcoxon_test_p_adj = format_num(df.loc[df['method'] == 'Wilcoxon', 'p.adj'].values[0])
    
    # 将结果添加到数据列表中
    data.append([cell_type, t_test_p_adj, wilcoxon_test_p_adj])

# 创建汇总数据框
summary_df = pd.DataFrame(data, columns=['Cell Type', 'T-test p.adj', 'Wilcoxon test p.adj'])

# 将汇总数据框写入新的CSV文件，并以 tab 分隔
summary_df.to_csv('summary.tsv', sep='\t', index=False)
