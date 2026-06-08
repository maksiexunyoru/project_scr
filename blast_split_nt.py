#!/usr/bin/env python3
import os
import subprocess
import argparse
from concurrent.futures import ProcessPoolExecutor

def run_blast(db_path, fasta_file, output_dir):
    os.environ['BLASTDB'] = '/share/backup01/database/blastdb/nt/core_nt:/share/backup01/database/blastdb/nt/tax'

    db_name = os.path.basename(db_path).replace('.db.nal', '')
    output_file = os.path.join(output_dir, f"{db_name}_results.txt")
    cmd = [
        '/share/work/biosoft/blast/ncbi-blast-2.13.0+/bin/blastn',
        '-query', fasta_file,
        '-db', db_path[:-4],
        '-out', output_file,
        '-evalue', '1e-5',
        '-num_threads', '83',  # Adjust this depending on how many cores each BLAST process should use
        '-max_target_seqs', '1',
        '-outfmt', "6 qseqid staxids bitscore std sscinames scomnames stitle"
    ]
    print("Running command:", ' '.join(cmd))  # This will print the command
    subprocess.run(cmd, check=True)

def best_hit(results):
    best_scores = {}
    for line in results:
        parts = line.strip().split()
        qseqid, bitscore = parts[0], float(parts[2])
        if qseqid not in best_scores or best_scores[qseqid][1] < bitscore:
            best_scores[qseqid] = (line, bitscore)
    return [v[0] for v in best_scores.values()]

def main(args):
    fasta_file = args.fasta_file
    output_dir = os.path.dirname(fasta_file)
    db_directory = '/share/backup01/database/blastdb/nt'

    db_files = [os.path.join(db_directory, f) for f in os.listdir(db_directory) if f.endswith('.db.nal')]

    with ProcessPoolExecutor(max_workers=1) as executor:  # Adjust max_workers based on your available CPU cores
        futures = [executor.submit(run_blast, db, fasta_file, output_dir) for db in db_files]
        for future in futures:
            future.result()

    # Read and combine results
    all_results = []
    for db_file in db_files:
        db_name = os.path.basename(db_file).replace('.db.nal', '')
        result_file = os.path.join(output_dir, f"{db_name}_results.txt")
        with open(result_file, 'r') as infile:
            all_results.extend(infile.readlines())

    # Determine best hits
    best_results = best_hit(all_results)
    combined_file = os.path.join(output_dir, 'combined_best_results.txt')
    with open(combined_file, 'w') as outfile:
        outfile.writelines(best_results)

    print("All tasks have been completed and the best results have been combined。")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run BLAST jobs in parallel and merge best results.")
    parser.add_argument("fasta_file", type=str, help="Path to the input FASTA file.")
    args = parser.parse_args()
    main(args)
