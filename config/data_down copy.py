#!/share/work/biosoft/python/Python3/bin/python3

"""

Purpose, daownload data with lnd
Version, v1.0
Author, Xun
Mail, makise.kurisu.yoru@gmail.com
Date, 2023-06-10

"""

import argparse, subprocess, os, getpass, re

class LndHandler:
    def __init__(self, username, password, projectid, forced):
        self.username = username
        self.password = password
        self.projectid = projectid
        self.forced = forced
        self.downloadpath = '/share/backup01/{}/{}/'.format(getpass.getuser(), projectid)
        os.makedirs(self.downloadpath, exist_ok=True)

    @staticmethod
    def longest_common_path(data):
        paths = [line.split()[-1] for line in data.split("\n") if line.strip() != ""]
        return os.path.commonprefix(paths)

    @staticmethod
    def check_disk_usage(path):
        stats = os.statvfs(path)
        total = stats.f_blocks * stats.f_frsize
        free = stats.f_bavail * stats.f_frsize
        used = total - free
        usage_percentage = used / total * 100
        return usage_percentage


    def download_files(self):
        login_list_cmd = f'/share/work/biosoft/nuohe/linuxnd/lnd login -u {self.username} -p {self.password} && /share/work/biosoft/nuohe/linuxnd/lnd list'
        result_login_list = subprocess.run(login_list_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, shell=True, text=True)
        output = result_login_list.stderr.strip()
        next_cmd = f'/share/work/biosoft/nuohe/linuxnd/lnd list {output} .'
        result_next = subprocess.run(next_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, shell=True, text=True)
        result_next_res = result_next.stderr.strip()
        common_path = self.longest_common_path(result_next_res)
        netpath = output + common_path
        lst_name = re.search(r"/([^/]+)/$", common_path)
        # print ('*******************','\t')
        # print (common_path,'\t')
        # print (lst_name , '\t')
        # print ('*******************','\t')
        self.md5_file = os.path.join(self.downloadpath, lst_name.group(1)) # type: ignore
        os.chdir(self.downloadpath)
        cp_cmd = f'/share/work/biosoft/nuohe/linuxnd/lnd cp -d {netpath} {self.downloadpath}'
        print(cp_cmd)
        subprocess.run(cp_cmd, shell=True, text=True)

    def verify_md5(self):
        md5_filepath = self.md5_file + '/MD5.txt'
        md5_cmd = f'md5sum -c {md5_filepath} >> {self.downloadpath}/md5sum.txt'
        os.chdir(self.md5_file)
        subprocess.run(md5_cmd, shell=True, text=True)

    
    def run(self):
        usage = self.check_disk_usage(self.downloadpath)
        if usage > 80 and not self.forced:
            print('Disk usage is {}. If you are sure to download, please add -f or --forced'.format(usage))
        elif usage > 80 and self.forced:
            self.download_files()
            self.verify_md5()
        else:
            self.download_files()
            self.verify_md5()



if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Process some arguments.')
    parser.add_argument('-i', '--projectid', type=str, required=True, help='Project ID', dest='projectid')
    parser.add_argument('-u', '--username', type=str, required=True, help='Username')
    parser.add_argument('-p', '--password', type=str, required=True, help='Password')
    parser.add_argument('-f', '--forced', type=bool, required=False, help='Forced download')
    args = parser.parse_args()

    handler = LndHandler(args.username, args.password, args.projectid, args.forced)
    handler.run()

