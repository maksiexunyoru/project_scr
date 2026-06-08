import sys
import argparse
import pandas as pd
import numpy as np

def group_by_value(input_file, output_file, column_start, method='median'):
    df = pd.read_csv(input_file, sep='\t')

    for column in df.columns[column_start:]:
        if method == 'median':
            value = df[column].median()
        elif method == 'mean':
            value = df[column].mean()
        else:
            raise ValueError(f"Invalid method: {method}. Choose 'median' or 'mean'.")

        df[column] = np.where(df[column] > value, 'group_high', 'group_low')

    df.to_csv(output_file, sep='\t', index=False)

def main():
    parser = argparse.ArgumentParser(description='Group columns of a data frame by median or mean value.')
    parser.add_argument('-i', '--input_file', required=True, help='Input file (tab-separated).')
    parser.add_argument('-o', '--output_file', required=True, help='Output file (tab-separated).')
    parser.add_argument('-c', '--column_start', type=int, required=True, help='Column index (0-based) to start grouping.')
    parser.add_argument('-m', '--method', choices=['median', 'mean'], default='median', help='Grouping method: median (default) or mean.')

    args = parser.parse_args()

    group_by_value(args.input_file, args.output_file, args.column_start, args.method)

if __name__ == "__main__":
    main()
