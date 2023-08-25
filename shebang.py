#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
import glob
import stat

def update_shebang_and_permissions(files, shebang, add_utf8):
    utf_8 = "# -*- coding: utf-8 -*-"

    for pattern in files:
        for filename in glob.glob(pattern):
            with open(filename, 'r') as file:
                lines = file.readlines()

            # 如果文件为空，跳过
            if not lines:
                continue

            # 检查第一行是否以 #! 开头
            if lines[0].startswith("#!"):
                lines[0] = shebang + '\n'
            else:
                lines.insert(0, shebang + '\n')

            # 如果需要，则添加UTF-8编码声明，并确保与shebang连接
            if add_utf8 and utf_8 not in lines[1]:
                lines.insert(1, utf_8 + '\n')

            # 确保指定行后面有且仅有一个空行
            index_to_check = 1 if add_utf8 else 0
            if lines[index_to_check + 1].strip() != '':                lines.insert(index_to_check + 1, '\n')
            while lines[index_to_check + 2].strip() == '':
                lines.pop(index_to_check + 2)

            with open(filename, 'w') as file:
                file.writelines(lines)

            # 更改文件权限为755
            os.chmod(filename, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP | stat.S_IROTH | stat.S_IXOTH)
            print(f"Updated shebang and permissions for {filename}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Update shebang and permissions for specified files.")
    parser.add_argument('files', metavar='file', type=str, nargs='+',
                        help='file patterns to update (e.g. *.py, *.r)')
    parser.add_argument('-s', '--shebang', type=str, default="#!/usr/bin/env python3",
                        help='shebang line to set (default: #!/usr/bin/env python3 )')
    parser.add_argument('-u', '--utf8', action='store_true', default=False,
                        help='whether to add UTF-8 encoding declaration')
    args = parser.parse_args()

    update_shebang_and_permissions(args.files, args.shebang, args.utf8)
    print("All files processed.")
