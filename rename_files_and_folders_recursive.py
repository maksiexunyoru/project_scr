#!/share/work/biosoft/python/Python3/bin/python3

import os
import argparse

def rename_files_in_folder(folder_path):
    for file_name in os.listdir(folder_path):
        file_path = os.path.join(folder_path, file_name)
        if os.path.isfile(file_path) and file_name.endswith(".fastq.gz") and "extendedFrags" not in file_name:
            # 将文件名分割成部分
            name_parts = file_name.split("_")
            
            # 重新组合文件名，保留最后的 "_1" 和 "_2"，其余下划线替换为破折号
            new_name_parts = ["-".join(name_parts[:-1]), name_parts[-1]]
            new_file_name = "_".join(new_name_parts)
            
            # 重命名文件
            os.rename(os.path.join(folder_path, file_name), os.path.join(folder_path, new_file_name))
        elif os.path.isdir(file_path):
            rename_files_in_folder(file_path)

def rename_folder(folder_path):
    folder_name = os.path.basename(folder_path)
    new_folder_name = folder_name.replace("_", "-")
    new_folder_path = os.path.join(os.path.dirname(folder_path), new_folder_name)
    os.rename(folder_path, new_folder_path)
    return new_folder_path

def process_folder_recursively(folder_path):
    for file_name in os.listdir(folder_path):
        file_path = os.path.join(folder_path, file_name)
        if os.path.isdir(file_path):
            # 修改文件夹名
            new_folder_path = rename_folder(file_path)

            # 修改文件名
            rename_files_in_folder(new_folder_path)
            
            # 递归处理子文件夹
            process_folder_recursively(new_folder_path)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Rename files and folders recursively")
    parser.add_argument("folder_path", help="The path to the root folder containing the files and folders to be renamed")
    args = parser.parse_args()

    # 递归处理文件夹
    process_folder_recursively(args.folder_path)

