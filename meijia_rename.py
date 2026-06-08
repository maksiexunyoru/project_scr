#!/usr/bin/env python3
import os

def read_rename_file(filename):
    """读取重命名文件，返回一个字典，其中包含原名到新名的映射。"""
    rename_map = {}
    with open(filename, 'r') as file:
        for line in file:
            parts = line.strip().split('\t')
            if len(parts) == 2:
                rename_map[parts[0]] = parts[1]
    return rename_map

def rename_files(directory, rename_map):
    """遍历指定目录，根据重命名映射更改文件名。"""
    for root, dirs, files in os.walk(directory):
        for filename in files:
            base_name, extension = os.path.splitext(filename)
            for old_name in sorted(rename_map, key=len, reverse=True):
                if old_name in base_name.split('_'):
                    new_base_name = base_name.replace(old_name, rename_map[old_name])
                    new_filename = new_base_name + extension
                    old_file_path = os.path.join(root, filename)
                    new_file_path = os.path.join(root, new_filename)
                    print(f"Renaming {old_file_path} to {new_file_path}")
                    os.rename(old_file_path, new_file_path)
                    break

def main():
    rename_file = 'rename.tsv'
    directory = '.'
    rename_map = read_rename_file(rename_file)
    rename_files(directory, rename_map)

if __name__ == "__main__":
    main()