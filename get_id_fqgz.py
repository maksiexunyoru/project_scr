import gzip
import argparse

def extract_gene_names(input_fastq_gz, output_file):
    with gzip.open(input_fastq_gz, 'rt') as fastq_gz, open(output_file, 'w') as out_file:
        line_count = 0
        for line in fastq_gz:
            line_count += 1
            if line_count % 4 == 1:
                gene_name = line.strip().split()[0]
                out_file.write(gene_name + '\n')

def main():
    parser = argparse.ArgumentParser(description='Extract gene names from a gzipped fastq file.')
    parser.add_argument('input_fastq_gz', help='Path to the input fastq.gz file')
    parser.add_argument('output_file', help='Path to the output file containing gene names')

    args = parser.parse_args()

    extract_gene_names(args.input_fastq_gz, args.output_file)

if __name__ == '__main__':
    main()
