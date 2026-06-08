import os
import subprocess

def verify_md5(root_dir):
    for root, dirs, files in os.walk(root_dir):
        for file in files:
            file_path = os.path.join(root, file)
            if file.endswith(".txt"):
                with open(file_path, "r") as f:
                    line = f.readline().strip()
                    md5, filename = line.split("  ")
                    file_to_check = os.path.join(root, filename)
                    result = subprocess.run(["md5sum", "-c", f"<<< '{md5}  {file_to_check}'"], stdout=subprocess.PIPE, shell=True)
                    if result.returncode != 0:
                        print(f"{file_to_check} failed the MD5 check")

if __name__ == '__main__':
    import sys
    if len(sys.argv) != 2:
        print("Usage: python verify_md5.py /path/to/root_directory")
        sys.exit(1)
    verify_md5(sys.argv[1])

