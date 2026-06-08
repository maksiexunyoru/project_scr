import os, re
import subprocess
import urllib.parse

def download_and_rename(urls, target_directory, input_file_name, filter_symbol=None):
    log_file_path = os.path.join(target_directory, "wget_commands.log")
    with open(log_file_path, 'w') as log_file:
        for url in urls:
            if filter_symbol and urllib.parse.quote(filter_symbol) not in url.split('?')[0]:
                continue

            match = re.search(rf"/{input_file_name}/(.*?)\?OSSAccessKeyId", url)
            filename = urllib.parse.unquote(match.group(1))

            target_file_path = os.path.join(target_directory, input_file_name, filename)
            os.makedirs(os.path.dirname(target_file_path), exist_ok=True)

            wget_command = f'wget -nc -O "{target_file_path}" "{url}"'
            print (wget_command)
            log_file.write(wget_command + '\n')  # 写入日志文件

            subprocess.run(wget_command, shell=True)


# urls = [
#     'https://novo-intelligent-tj.oss-cn-beijing.aliyuncs.com/css_home/CP2023041300095/H101SC23112950/RSHR00104/X101SC23112950-Z01/X101SC23112950-Z01-J033/00.CleanData/GA100-FS_2/MD5.txt?OSSAccessKeyId=LTAIBg5ZREoSx2z9&Expires=1706737409&Signature=rvdazds%2BRprwRVkF45Mhb7%2BYRdE%3D', 
#     'https://novo-intelligent-tj.oss-cn-beijing.aliyuncs.com/css_home/CP2023041300095/H101SC23112950/RSHR00104/X101SC23112950-Z01/X101SC23112950-Z01-J033/00.CleanData/GA15_1/MD5.txt?OSSAccessKeyId=LTAIBg5ZREoSx2z9&Expires=1706737409&Signature=FM0WU6Il%2Bn6pN%2Bq7ZoPOVIvdSW4%3D', 
#     'https://novo-intelligent-tj.oss-cn-beijing.aliyuncs.com/css_home/CP2023041300095/H101SC23112950/RSHR00104/X101SC23112950-Z01/X101SC23112950-Z01-J033/00.CleanData/GA100-FS_3/GA100-FS_3_2.clean.fq.gz?OSSAccessKeyId=LTAIBg5ZREoSx2z9&Expires=1706737409&Signature=Iqw%2Fkr%2BPAWj2%2B6b6xntmDMgv6Gw%3D', 
#     'https://novo-intelligent-tj.oss-cn-beijing.aliyuncs.com/css_home/CP2023041300095/H101SC23112950/RSHR00104/X101SC23112950-Z01/X101SC23112950-Z01-J033/00.CleanData/GA30-PR_%E6%9E%9C%E7%9A%AE_%2BGA30-FS_%E6%9E%9C%E8%82%89__1/GA30-PR_%E6%9E%9C%E7%9A%AE_%2BGA30-FS_%E6%9E%9C%E8%82%89__1_1.clean.fq.gz?OSSAccessKeyId=LTAIBg5ZREoSx2z9&Expires=1706737409&Signature=eTbKuf0IlMka78Ny0%2FU%2Bixlblq0%3D',
#     'https://novo-intelligent-tj.oss-cn-beijing.aliyuncs.com/css_home/CP2023041300095/H101SC23112950/RSHR00104/X101SC23112950-Z01/X101SC23112950-Z01-J033/00.CleanData/GA30-PR_%E6%9E%9C%E7%9A%AE_%2BGA30-FS_%E6%9E%9C%E8%82%89__1/GA30-PR_%E6%9E%9C%E7%9A%AE_%2BGA30-FS_%E6%9E%9C%E8%82%89__1_2.clean.fq.gz?OSSAccessKeyId=LTAIBg5ZREoSx2z9&Expires=1706737409&Signature=oDxytoBBNcDmTaEQlMCXn8TCh7U%3D']

# download_and_rename(urls, "/share/backup01/wanghj/test", "X101SC23112950-Z01-J033", "+")
