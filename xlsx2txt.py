#!/usr/bin/env python3
import pandas as pd
import argparse
import os

# 解析命令行参数
parser = argparse.ArgumentParser(description="Convert Excel sheets to tab-separated TXT files with selected columns")
parser.add_argument("input_file", help="Input Excel file path (.xlsx)")
parser.add_argument("-c", "--columns", required=True, help="Columns to select (1-based, comma-separated, e.g., '1,2', '1-3,5', or 'all')")
args = parser.parse_args()

# 验证输入文件存在
if not os.path.exists(args.input_file):
    print(f"Error: File '{args.input_file}' not found.")
    exit(1)

# 解析列索引
if args.columns.lower() == "all":
    col_indices = None  # 表示选择所有列
else:
    col_indices = []
    for part in args.columns.split(","):
        if "-" in part:
            start, end = map(int, part.split("-"))
            col_indices.extend(range(start - 1, end))  # 转换为 0-based
        else:
            col_indices.append(int(part) - 1)  # 转换为 0-based
    col_indices = sorted(set(col_indices))  # 去重并排序

# 读取 Excel 文件
xlsx = pd.ExcelFile(args.input_file)

# 遍历每个 sheet
for sheet_name in xlsx.sheet_names:
    # 读取 sheet 数据
    df = pd.read_excel(xlsx, sheet_name=sheet_name)
    
    # 选择列
    if col_indices is None:
        selected_df = df  # 选择所有列
    else:
        # 确保列索引有效
        valid_cols = [i for i in col_indices if i < len(df.columns)]
        if not valid_cols:
            print(f"Warning: No valid columns for sheet '{sheet_name}'")
            continue
        selected_df = df.iloc[:, valid_cols]
    
    # 输出文件名使用 sheet 名称
    output_file = f"{sheet_name}.txt"
    
    # 保存为 tab 分隔的 txt 文件
    selected_df.to_csv(output_file, sep="\t", index=False, header=True)

print("Conversion completed.")