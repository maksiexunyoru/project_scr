#!/usr/bin/env python3

import subprocess
import argparse
import os
import shutil

from concurrent.futures import ThreadPoolExecutor


def delete_folder(folder_path):
    if os.path.exists(folder_path) and os.path.isdir(folder_path):
        shutil.rmtree(folder_path)
        print(f"The folder '{folder_path}' has been deleted.")
    else:
        print(f"The folder '{folder_path}' does not exist or is not a directory.")

def run_r_script(command, log_file):
    print("Running command:", " ".join(command) + "\n")
    with open(log_file, "w") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)

def main():
    parser = argparse.ArgumentParser(description="Run R scripts for RNA-seq analysis")
    parser.add_argument("--input_dir", "-i", required=True, help="Input directory path")
    parser.add_argument("--dont_run", "-d", action="store_true", help="Don't run the R scripts, just print the commands")
    parser.add_argument("--report", "-r", action="store_true", help="Generate report")
    args = parser.parse_args()

    log_file1 = os.path.join(args.input_dir, "fpkm_and_plot.log")
    log_file2 = os.path.join(args.input_dir, "heatmap.log")
    log_file3 = os.path.join(args.input_dir, "report.log")

    command1 = [
        "Rscript", "/share/work/wanghj/piplines/rna_seqv2.0/gene_expression/fpkm_and_plot.R",
        "-i", os.path.join(args.input_dir, "ann/4.gene_expression/all_gene_count.xls"),
        "-l", os.path.join(args.input_dir, "ann/4.gene_expression/gene_length.txt"),
        "-o", os.path.join(args.input_dir, "ann/4.gene_expression/"),
        "-r"
    ]
    os.path.abspath(args.input_dir)
    command2 = [
        "Rscript", "/share/work/wanghj/piplines/rna_seqv2.0/deg_analysis/bin/heatmap.r",
        "--scale", "row", "--width", "4000", "--height", "6000", "--rowname", "F", "--color", "blue,white,red",
        "--infile", os.path.join(os.path.abspath(args.input_dir), "ann/6.DEG_Analysis/All_DEG/All.DEG_final.xls"),
        "--outfile", os.path.join(os.path.abspath(args.input_dir), "ann/6.DEG_Analysis/All_DEG/DEG_Cluster/All.DEG_final")
    ]

    if args.dont_run:
        print(" ".join(command1) + "\n")
        print(" ".join(command2) + "\n")
    else:
        with ThreadPoolExecutor(max_workers=2) as executor:
            executor.submit(run_r_script, command1, log_file1)
            executor.submit(run_r_script, command2, log_file2)

    if args.report:
        command3 = [
            "perl", "/share/work/wangq/piplines/bin/rna_seqv2.0/rna_seq.pl", 
            "-cfg", os.path.join(args.input_dir, "config.txt"), "-od", os.path.join(args.input_dir, "ann"), "-step", "12"
        ]
        print (" ".join(command3) + "\n")
        executor.submit(run_r_script, command3, log_file3)

        delete_folder(os.path.join(args.input_dir, "ann/report/0.data_assess"))
        os.chdir(os.path.join(args.input_dir, "ann"))
        
        command4 = [
            'sh', 'tar.sh'
        ]
        executor.submit(run_r_script, command4)

if __name__ == "__main__":
    main()
