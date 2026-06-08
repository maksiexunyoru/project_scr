import pandas as pd

# 读取Excel文件
xls = pd.ExcelFile('/home/wanghj/project_scr/venn/韦恩图（1h50min）.xlsx') # 修改为你的文件路径

# 获取所有的sheet名
sheet_names = xls.sheet_names

# 创建一个空的DataFrame来存储结果
df_result = pd.DataFrame()

# 对于每一个sheet，读取第一列数据并添加到结果DataFrame中
for sheet in sheet_names:
    df = pd.read_excel(xls, sheet_name=sheet)
    df_result[sheet] = df.iloc[0:, 0]  # 取第一列

# 输出新的Excel文件
df_result.to_csv("/home/wanghj/project_scr/venn/韦恩图(1h50min).txt", sep='\t',index=False)
