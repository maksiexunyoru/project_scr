#!/usr/bin/env python3

import os
import argparse
import glob
import stat

def update_shebang_and_permissions(files, shebang=None, replace=False, directory=None):
    supported_extensions = ['.py', '.r', '.R', '.sh', '.pl', '.rb', '.php']

    def get_shebang_for_extension(ext, shebang):
        # This function maps file extensions to default shebangs or uses the one provided
        default_shebangs = {
            '.py': "#!/usr/bin/env python3",
            '.r': "#!/usr/bin/env Rscript",
            '.R': "#!/usr/bin/env Rscript",
            '.sh': "#!/usr/bin/env bash",
            '.pl': "#!/usr/bin/env perl",
            '.rb': "#!/usr/bin/env ruby",
            '.php': "#!/usr/bin/env php"
        }
        return '#!' + shebang if shebang else default_shebangs.get(ext, None)

    # This function will handle file pattern matching using glob
    def expand_file_patterns(patterns, recursive):
        expanded_files = []
        for pattern in patterns:
            if recursive:
                # Recursive search through the file system
                for root, dirs, files in os.walk(directory or '.'):
                    for filename in files:
                        if glob.fnmatch.fnmatch(filename, pattern):
                            expanded_files.append(os.path.join(root, filename))
            else:
                # Non-recursive search in the current directory
                expanded_files.extend(glob.glob(pattern))
        return expanded_files

    if directory:
        # When directory is provided, search recursively for files
        files = expand_file_patterns(files, True)
    else:
        # When no directory is provided, match patterns in the current directory
        files = expand_file_patterns(files, False)

    # Process the files and update shebangs and permissions
    for filename in files:
        if not os.path.isfile(filename):
            continue
        ext = os.path.splitext(filename)[-1]
        new_shebang = get_shebang_for_extension(ext, shebang)
        if new_shebang is None:
            print(f"Unrecognized file extension {ext}. Skipping {filename}.")
            continue

        with open(filename, 'r') as file:
            lines = file.readlines()

        if not lines:
            continue

        # Replace shebang if replace is True, regardless of whether a shebang is present
        if replace:
            lines[0] = new_shebang + '\n'
        elif not lines[0].startswith("#!"):
            # Add a shebang only if it's missing
            lines.insert(0, new_shebang + '\n')

        with open(filename, 'w') as file:
            file.writelines(lines)

        # Update permissions to make the file executable
        os.chmod(filename, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP | stat.S_IROTH | stat.S_IXOTH)
        print(f"Updated shebang and permissions for {filename}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Update shebang and permissions for specified files.")
    parser.add_argument('files', metavar='file', type=str, nargs='*', help='file patterns to update (e.g. *.py, *.sh)')
    parser.add_argument('-s', '--shebang', type=str, help='shebang line to set (default: determined by file extension)')
    parser.add_argument('-r', '--replace', action='store_true', help='replace the existing shebang line')
    parser.add_argument('-d', '--directory', type=str, help='directory to search for files to update')
    args = parser.parse_args()

    # If a directory is provided, it implies recursive search
    if args.directory:
        args.files = args.files or ['*']  # If no files are provided, default to all files

    # No need to handle file patterns with glob since os.walk will be used for directory search
    update_shebang_and_permissions(args.files, args.shebang, args.replace, args.directory)
    print("All files processed.")
