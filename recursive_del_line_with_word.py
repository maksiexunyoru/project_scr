import argparse
import os
import glob

def process_files(input_dir, file_ext, target_word):
    # 递归遍历指定文件夹中的所有特定后缀的文件
    search_pattern = os.path.join(input_dir, f'**/*.{file_ext}')
    for filepath in glob.glob(search_pattern, recursive=True):
        with open(filepath, 'r', encoding='utf-8') as file:
            lines = file.readlines()

        # 删除包含特定词的行
        new_lines = [line for line in lines if target_word not in line]

        # 将更改后的内容写回文件
        with open(filepath, 'w', encoding='utf-8') as file:
            file.writelines(new_lines)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='删除包含特定词的行')
    parser.add_argument('input_dir', help='输入文件夹')
    parser.add_argument('file_ext', help='目标文件的后缀')
    parser.add_argument('target_word', help='要删除的目标词')

    args = parser.parse_args()

    process_files(args.input_dir, args.file_ext, args.target_word)
