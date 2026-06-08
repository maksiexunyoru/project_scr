iimport argparse

def compare_files(file1, file2):
    files1 = {}
    with open(file1, "r") as f:
        for line in f:
            path, md5 = line.strip().split(" ")
            files1[path] = md5
    with open(file2, "r") as f:
        for line in f:
            path, md5 = line.strip().split(" ")
            if path in files1:
                if files1[path] != md5:
                    print(f"File {path} does not match")
            else:
                print(f"File {path} not found in {file1}")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Compare two files containing file path and MD5 values')
    parser.add_argument('file1', help='The first file to compare')
    parser.add_argument('file2', help='The second file to compare')
    args = parser.parse_args()

    compare_files(args.file1, args.file2)

