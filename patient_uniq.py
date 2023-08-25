import sys
import random

def remove_duplicates(input_file, output_file, column):
    with open(input_file, 'r') as infile:
        header = infile.readline().strip()
        lines = infile.readlines()

    data = [line.strip().split() for line in lines]
    unique_ids = set([row[column] for row in data])
    filtered_data = []

    for unique_id in unique_ids:
        duplicate_rows = [row for row in data if row[column] == unique_id]
        if len(duplicate_rows) > 1:
            filtered_data.append(random.choice(duplicate_rows))
        else:
            filtered_data.extend(duplicate_rows)

    with open(output_file, 'w') as outfile:
        outfile.write(header + "\n")
        for row in filtered_data:
            outfile.write("\t".join(row) + "\n")

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python remove_duplicates.py <input_file> <output_file> <column>")
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = sys.argv[2]
    column = int(sys.argv[3]) - 1  # Subtract 1 to make it zero-based
    remove_duplicates(input_file, output_file, column)
