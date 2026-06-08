#!/usr/bin/env python3

# Auther xun
# data 20250702

import subprocess
import sys
import time
import re

def submit_sge_job(sh_file, maxproc=24, queue="all.q", resource="vf=100G"):
    qsub_cmd = (
        f"qsub-sge.pl --maxproc {maxproc} --queue {queue} --resource {resource} --reqsub {sh_file} --independent"
    )
    p = subprocess.Popen(qsub_cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    stdout, stderr = p.communicate()
    exit_code = p.wait()

    if exit_code != 0:
        sys.stderr.write(f"SGE 提交失败: {stderr.decode()}\n")
        sys.exit(1)

    stdout_str = stdout.decode()
    job_ids = []
    for line in stdout_str.splitlines():
        match = re.search(r"Your job (\d+)", line)
        if match:
            job_ids.append(match.group(1))


    sys.stderr.write(f"SGE 任务提交成功, Job IDs: {', '.join(job_ids)}\n")

    sys.stderr.write("等待 SGE 任务完成...\n")
    max_wait_time = 5 * 60
    start_time = time.time()
    while True:
        if time.time() - start_time > max_wait_time:
            sys.stderr.write("任务等待超时\n")
            sys.exit(1)

        all_done = True
        for job_id in job_ids:
            qstat_cmd = f"qstat -j {job_id}"
            p = subprocess.Popen(qstat_cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            stdout, stderr = p.communicate()
            if p.returncode == 0:
                all_done = False
            elif p.returncode != 0 and "Following jobs do not exist" not in stderr.decode():
                sys.stderr.write(f"Job {job_id} 失败或异常: {stderr.decode()}\n")
                sys.exit(1)

        if all_done:
            break
        time.sleep(10)

    sys.stderr.write("所有 SGE 任务已完成\n")
    return job_ids




