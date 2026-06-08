#!/usr/bin/env python3
import pandas as pd
import os, argparse, time



parser = argparse.ArgumentParser()
parser.add_argument("-i", "--input", help="input file")
args = parser.parse_args()

input_file = args.input
output_file = input_file.replace(".xlsx", "_sheet1.xlsx")

# input_file = "/share/nas1/wanghj/project/zx-20240531-716-1_ref_12corn/join_analysis/res/03.差异相关性分析/03.1.九象限图/meta_CK-ZD_vs_CK-RD_neg.xlsx"
df = pd.read_excel(input_file, sheet_name=0, engine='openpyxl')
df.to_excel(output_file, index=False)


