import csv
import sys

def merge_files(file1, file2, output_file):
    with open(file1, 'r') as f1, open(file2, 'r') as f2:
        csv_reader1 = csv.reader(f1, delimiter='\t')
        csv_reader2 = csv.reader(f2, delimiter='\t')

        # 从两个文件中读取标题行
        header1 = next(csv_reader1)
        header2 = next(csv_reader2)

        # 读取数据并存储到字典中
        data1 = {row[0]: row[1:] for row in csv_reader1}
        data2 = {row[0]: row[1:] for row in csv_reader2}

    with open(output_file, 'w', newline='') as output:
        csv_writer = csv.writer(output, delimiter='\t')

        # 将标题行写入输出文件
        csv_writer.writerow(header1 + header2[1:])

        # 遍历第一个文件中的 ID，并与第二个文件中的数据进行匹配
        for id_key in data1:
            if id_key in data2:
                row_data = data1[id_key] + data2[id_key]
                row_data_rounded = [round(float(value)) if '.' in value else value for value in row_data]
                row = [id_key] + row_data_rounded
                csv_writer.writerow(row)

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("用法：python3 script.py <input_file1> <input_file2> <output_file>")
        sys.exit(1)

    file1 = sys.argv[1]
    file2 = sys.argv[2]
    output_file = sys.argv[3]

    merge_files(file1, file2, output_file)
