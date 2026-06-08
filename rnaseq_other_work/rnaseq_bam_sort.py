#!/usr/bin/env python3

import os
import subprocess
import sys
from multiprocessing import Pool

def sort_bam(file_path):
    os.rename(file_path, file_path + ".bak")

    sorted_file = file_path
    subprocess.run(["sambamba", "sort", "-o", sorted_file, file_path + ".bak"])

def main(directory):
    bam_files = [os.path.join(directory, f) for f in os.listdir(directory) if f.endswith('ReSort.bam')]

    with Pool(processes=8) as pool:
        pool.map(sort_bam, bam_files)

if __name__ == "__main__":
    dir_to_process = sys.argv[1] if len(sys.argv) > 1 else '.'
    main(dir_to_process)
