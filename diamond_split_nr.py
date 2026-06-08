#!/usr/bin/env python3

import os, time, re, glob, pickle
import subprocess
import argparse
from concurrent.futures import ThreadPoolExecutor



def write_results(best_results, write_file):
    if os.path.exists(write_file):
        os.remove(write_file)

    with open(write_file, 'w') as file:  
        for result in best_results:
            file.write(result) 


def diamond_all(query_file, output_file):
    dia_cmd = f"diamond blastx --threads 64  --block-size 8 --max-target-seqs 1 --evalue 1e-6 -d /share/backup01/database/blastdb/nr/nr.dmnd -q {query_file} -o {output_file}"
    print (dia_cmd)
    subprocess.run(dia_cmd, shell=True, check=True, capture_output=True, text=True)



def taxon_name(taxfile):
    stat_command = f"/share/work/wanghj/project_scr/stat_column_rate {taxfile} -c 2 -t all -f 0.0001"
    result_stat = subprocess.run(stat_command, shell=True, capture_output=True, text=True)

    matches = re.findall(r"ref\|([\w\.]+)\|:\s+(\d+\.\d+%)", result_stat.stdout)
    query_list = [match[0] for match in matches]
    # print (query_list)
    
    change_command = ["/share/work/wanghj/project_scr/cpp_file/simple_code/accestotaxid"] + query_list
    # print (change_command)
    result_change = subprocess.run(change_command, capture_output=True, text=True)

    # print (result_change.stdout)
    # print (matches)
    return result_change.stdout, matches


def res_to_taxid(map, files):
    with open('/share/work/wanghj/project_scr/taxid2sciname.pkl', 'rb') as f:
        taxid2sciname = pickle.load(f)

    taxid_dict = {}
    taxid_percentage = {}
    fin_res = []
    for line in map.strip().split('\n'):
        parts = line.split()
        taxid_dict[parts[0]] = parts[1]

    for accession_id, percentage in files:
        taxid = taxid_dict.get(accession_id)
        if taxid:
            sciname = taxid2sciname.get(str(taxid), taxid)
            
            percentage_value = float(percentage.rstrip('%'))
            
            if taxid in taxid_percentage:
                taxid_percentage[taxid]['percentage'] += percentage_value
            else:
                taxid_percentage[taxid] = {'sciname': sciname, 'percentage': percentage_value}

    sorted_taxid_percentage = sorted(taxid_percentage.items(), key=lambda x: x[1]['percentage'], reverse=True)
    
    fin_res.append("taxid\tsciname\tpercentage\n")
    for taxid, info in sorted_taxid_percentage:
        fin_res.append(f"{taxid}\t{info['sciname']}\t{info['percentage']:.2f}%\n")

    return fin_res


def main(args):
    fasta_file = os.path.abspath(args.fasta_file)
    output_dir = os.path.dirname(fasta_file)
    fasta_name = re.sub(r'(\.fastq\.gz|\.fq\.gz|\.gz|\.fasta\.gz|\.fa\.gz)$', '', os.path.basename(fasta_file))
    fasta_result = os.path.join(output_dir, f"{fasta_name}.txt")
    taxresult = os.path.join(output_dir, f"{fasta_name}_result.txt")

    if not glob.glob(fasta_result):
        diamond_all(fasta_file, fasta_result)

    taxmap, percentagefile = taxon_name(fasta_result)
    # print(taxid)
    res_file2 = res_to_taxid(taxmap, percentagefile)
    write_results(res_file2, taxresult)





if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run BLAST jobs in parallel and merge best results.")
    parser.add_argument("fasta_file", type=str, help="Path to the input FASTA file.")
    args = parser.parse_args()
    
    main(args)






# def submit_job(database_file, query_file, output_dir):
#     qsub_dir = os.path.join(output_dir, "qsub_dir")
#     os.makedirs(qsub_dir, exist_ok=True)
#     output_file = os.path.join(output_dir, f"{database_file}_results.txt")

#     database_path = os.path.join("/share/backup01/database/blastdb/part_nr", f"{database_file}.dmnd")
#     blast_command = f"/share/work/biosoft/tools/diamond blastx --threads 12 -d {database_path} -q {query_file} -o {output_file}"
#     # print(blast_command)

#     stdout_path = os.path.join(qsub_dir, f"{database_file}.o")
#     stderr_path = os.path.join(qsub_dir, f"{database_file}.e")
#     # print (stderr_path)

#     job_command = f"echo '{blast_command}' | qsub -o {stdout_path} -e {stderr_path} -l h_rt=02:00:00 -N diamond_blast_{database_file}"
#     # print(f"Job submission command: {job_command}")

#     completed_job = subprocess.run(job_command, shell=True, check=True, capture_output=True, text=True)
#     job_output = completed_job.stdout.strip()
#     job_id = job_output.split()[2]  # Adjust the index according to the output format
#     return job_id

# def wait_for_jobs(job_ids):
#     """Check if all jobs for a given ID are completed."""
#     all_done = False
#     while not all_done:
#         all_done = True
#         for job_id in job_ids:
#             check_command = f"qstat -j {job_id}"
#             result = subprocess.run(check_command, shell=True, capture_output=True, text=True)

#             if "Following jobs do not exist" in result.stderr or "do not exist" in result.stderr:
#                 print(f"Job {job_id} Completed or does not exist。")
#             else:
#                 all_done = False
#                 break
        
#         if not all_done:
#             time.sleep(10)  # Check every 10 seconds


# def best_hit(database_files, output_dir):
#     """
#     This function reads through all results from multiple database files and returns
#     the best hit for each query based on the lowest E-value, highest Bit score (if E-values tie),
#     and filters out hits where the identity percentage is below 80%.
#     """
#     best_hits = {}
#     for db_file in database_files:
#         result_file = os.path.join(output_dir, f"{db_file}_results.txt")
#         with open(result_file, 'r') as file:
#             for line in file:
#                 if not line.strip() or line.startswith('#'):
#                     continue
#                 parts = line.strip().split()
                
#                 qseqid = parts[0]
#                 identity = float(parts[2])  # Assuming identity is always in the third column
#                 e_value = float(parts[10])
#                 bit_score = float(parts[11])
                
#                 # Filter out hits with less than 80% identity
#                 if identity < 80.0:
#                     continue
                
#                 # Check if this query has been seen before and if the new hit is better
#                 if qseqid not in best_hits or \
#                    (e_value < best_hits[qseqid][0]) or \
#                    (e_value == best_hits[qseqid][0] and bit_score > best_hits[qseqid][1]):
#                     best_hits[qseqid] = (e_value, bit_score, line)
                    
#     return [hit[2] for hit in best_hits.values()]



# def get_node_loads():
#     # 获取当前节点的负载情况
#     result = subprocess.run(['qhost'], capture_output=True, text=True)
#     lines = result.stdout.split('\n')
#     node_loads = {}
#     for line in lines:
#         if line.strip() and 'lx-amd64' in line:
#             parts = line.split()
#             if parts[5] != '-':  # 确保LOAD列不是'-'，即节点已启动并报告了负载
#                 node_name = parts[0]
#                 load_avg = float(parts[5])
#                 node_loads[node_name] = load_avg
#     return node_loads



# if not glob.glob(os.path.join(output_dir, "*results.txt")):
    # database_files = [f"nr.part_{i:03}" for i in range(1, 51)]
    # round_size = 20

    # if os.path.exists(fasta_file):
    #     job_ids = []

    #     with ThreadPoolExecutor(max_workers=round_size) as executor:
    #         futures = [executor.submit(submit_job, db_file, fasta_file, output_dir) for db_file in database_files]
    #         for future in futures:
    #             job_ids.append(future.result())

    #     print("Submitted all jobs. Waiting for them to finish...")
        
    # else:
    #     print(f"FASTA file {fasta_file} does not exist.")
    # # print (job_ids)
    # print ("Waiting for jobs to finish...")
    # wait_for_jobs(job_ids)  

    # # print ("All jobs are done. Merging best results...")
    # best_results = best_hit(database_files, output_dir)
    
    # write_results(best_results, os.path.join(output_dir, "results.txt"))
