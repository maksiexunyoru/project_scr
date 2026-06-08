# -*- coding: utf-8 -*-
import pandas as pd

# 读取Excel文件
xls = pd.ExcelFile('附件1_样本NEG_定性.xlsx')

# 遍历每个工作表并保存为新的Excel文件
#for sheet_name in xls.sheet_names:
#    df = pd.read_excel(xls, sheet_name)
#    df.to_excel(f'{sheet_name}.xlsx', index=False)
for sheet_name in xls.sheet_names:
    df = pd.read_excel(xls, sheet_name)
    df.to_excel('NEG.' + sheet_name + '.xlsx', index=False)

# 读取Excel文件
xls = pd.ExcelFile('附件1_样本POS_定性.xlsx')

# 遍历每个工作表并保存为新的Excel文件
#for sheet_name in xls.sheet_names:
#    df = pd.read_excel(xls, sheet_name)
#    df.to_excel(f'{sheet_name}.xlsx', index=False)
for sheet_name in xls.sheet_names:
    df = pd.read_excel(xls, sheet_name)
    df.to_excel('POS.' + sheet_name + '.xlsx', index=False)



