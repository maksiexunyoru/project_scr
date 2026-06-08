#!/usr/bin/env python3

import argparse, glob, os, subprocess
import pandas as pd


def file_aggregate(input_dir):
    files = glob.glob(os.path.join(input_dir, '*.final.xls'))
    merged_data_up = pd.DataFrame()  # 用于存储'up'条件下的合并数据
    merged_data_down = pd.DataFrame()  # 用于存储'down'条件下的合并数据

    # 分别处理每个条件
    for condition in ['up', 'down']:
        for file in files:
            df = pd.read_csv(file, sep='\t', index_col=None)
            filename = os.path.basename(file).split('.')[0]
            filtered_df = df[df['regulated'] == condition]

            first_col = filtered_df.iloc[:, 0].to_frame().reset_index(drop=True)
            first_col.columns = [filename]

            
            # 根据条件将数据合并到相应的DataFrame中
            if condition == 'up':
                if merged_data_up.empty:
                    merged_data_up = first_col
                else:
                    merged_data_up = pd.concat([merged_data_up, first_col], axis=1)
            elif condition == 'down':
                if merged_data_down.empty:
                    merged_data_down = first_col
                else:
                    merged_data_down = pd.concat([merged_data_down, first_col], axis=1)

    merged_data_up.to_csv(os.path.join(input_dir, 'up_fin.xls'), index=False, sep='\t')
    merged_data_down.to_csv(os.path.join(input_dir, 'down_fin.xls'), index=False, sep='\t')

def file_aggregate2(input_dir):
    for condition in ['up', 'down']:
        command = [
            "Rscript", "/home/wanghj/piplines/rna_seqv2.0/deg_analysis/bin/draw_venn.r",
            "-i", os.path.join(input_dir, f"{condition}_fin.xls"), 
            "-o", ".",
            "-n", condition
        ]
        print("Running command:", " ".join(command) + "\n")
        subprocess.run(command, check=True)


def main():
    parser = argparse.ArgumentParser(description="Run R scripts for RNA-seq analysis")
    parser.add_argument("--input_dir", "-i", required=False, help="Input directory path")
    args = parser.parse_args()

    if not args.input_dir:
        args.input_dir = os.getcwd()
    args.input_dir = os.path.abspath(args.input_dir)
    print (f"Input directory: {args.input_dir}")
    file_aggregate(args.input_dir)
    file_aggregate2(args.input_dir)

if __name__ == "__main__":
    main()


