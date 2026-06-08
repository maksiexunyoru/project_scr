#!/usr/bin/env python3
import pandas as pd

# 生成10个不同的sleep时间（单位：秒）
sleep_times = [10, 15, 20, 25, 30, 35, 40, 45, 50, 60]

# 创建 DataFrame
df = pd.DataFrame({'cmd': [f'sleep {s}' for s in sleep_times]})

# 写入 sleep.sh 文件
df.to_csv('sleep.sh', index=False, header=False, sep='\n', quoting=3)

print("sleep.sh 文件已生成，包含以下命令：")



from sub import submit_sge_job

print ("SGE 任务已提交，等待完成...")

submit_sge_job('sleep.sh')

print ("next step...")