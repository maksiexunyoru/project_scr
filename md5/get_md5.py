import os
import hashlib
import argparse

def get_md5(file_path):
    hash_md5 = hashlib.md5()
    with open(file_path, "rb") as f:
        for chunk in iter(lambda: f.read(4096), b""):
            hash_md5.update(chunk)
    return hash_md5.hexdigest()

def store_md5_to_file(dir, file_path):
    with open(file_path, "w") as f:
        for root, dirs, files in os.walk(dir):
            for file in files:
                file_path = os.path.join(root, file)
                md5 = get_md5(file_path)
                f.write(f"{file_path} {md5}\n")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Store MD5 of all files in a directory to a file')
    parser.add_argument('input_directory', help='The input directory to compute MD5 for all files')
    parser.add_argument('output_file', help='The output file to store the MD5 values')
    args = parser.parse_args()

    store_md5_to_file(args.input_directory, args.output_file)

