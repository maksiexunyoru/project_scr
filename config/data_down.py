#!/share/work/biosoft/python/Python3/bin/python3

"""

Purpose, daownload data with lnd
Version, v1.1
Author, Xun
Mail, makise.kurisu.yoru@gmail.com
Date, 2023-06-10

unprade v1.1 at 2024-01-31 with wget download function
"""

import argparse, subprocess, os, getpass, re
from script_for_data_download.wget_url import download_and_rename


class BaseHandler:
    def __init__(self, projectid, forced):
        self.forced = forced
        self.projectid = projectid
        if '/' in projectid:
            self.downloadpath = projectid
        else:
            self.downloadpath = f'/share/backup01/{getpass.getuser()}/{projectid}/'
        os.makedirs(self.downloadpath, exist_ok=True)

    @staticmethod
    def longest_common_path(data):
        if isinstance(data, list):
            paths = data
        else:        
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

    def verify_md5(self, md5_filepath, name):
        error_name = os.path.join(self.downloadpath, 'errors.log')
        error_change_name = os.path.join(self.downloadpath, f'errors_{name}.log')
        os.rename(error_name, error_change_name)

        md5_cmd = f'md5sum -c {md5_filepath} >> {self.downloadpath}/md5sum_{name}.txt'
        os.chdir(os.path.dirname(md5_filepath))
        subprocess.run(md5_cmd, shell=True, text=True)
    
    
class LndHandler(BaseHandler):
    def __init__(self, username, password, projectid, forced):
        super().__init__(projectid, forced)
        self.username = username
        self.password = password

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
        print (lst_name.group(1))
        self.md5_file = os.path.join(self.downloadpath, lst_name.group(1), 'MD5.txt') # type: ignore
        
        os.chdir(self.downloadpath)
        cp_cmd = f'/share/work/biosoft/nuohe/linuxnd/lnd cp -d {netpath} {self.downloadpath}'
        subprocess.run(cp_cmd, shell=True, text=True)



    def run(self):
        usage = self.check_disk_usage(self.downloadpath)
        if usage > 80 and not self.forced:
            print(f'Disk usage is {usage}%. If you are sure to download, please add -f or --forced')
        else:
            self.download_files()
            self.verify_md5(self.md5_file, self.username.split('-')[-1])



class volcano_download(BaseHandler):
    def __init__(self, volcano_path, projectid, forced):
        super().__init__(projectid, forced)
        self.volcano_path = volcano_path


    def download_files(self):
        # self.md5_file = os.path.join(self.downloadpath, 'MD5.txt') # type: ignore        

        os.chdir(self.downloadpath)

        cp_cmd = f'/share/work/biosoft/tosutil/tosutil cp -r -j 12 -p 12 {self.volcano_path} {self.downloadpath}'
        print (cp_cmd)
        subprocess.run(cp_cmd, shell=True, text=True)


    def run(self):
        usage = self.check_disk_usage(self.downloadpath)
        if usage > 80 and not self.forced:
            print(f'Disk usage is {usage}%. If you are sure to download, please add -f or --forced')
        else:
            self.download_files()
            # self.verify_md5(self.md5_file, self.projectid.split('-')[-1])

class aliyun_download(BaseHandler):
    def __init__(self, key_id, secret_key, data_path, projectid, forced):
        super().__init__(projectid, forced)
        self.key_id = key_id
        self.secret_key = secret_key
        self.data_path = data_path

    def download_files(self):
        os.chdir(self.downloadpath)
        cp_cmd = f'ossutil64 cp -r -j 12 {self.data_path} {self.downloadpath} -i {self.key_id} -k {self.secret_key} -e https://oss-cn-qingdao.aliyuncs.com --region cn-qingdao'
        print (cp_cmd)
        subprocess.run(cp_cmd, shell=True, text=True)
    
    def run(self):
        usage = self.check_disk_usage(self.downloadpath)
        if usage > 80 and not self.forced:
            print(f'Disk usage is {usage}%. If you are sure to download, please add -f or --forced')
        else:
            self.download_files()

class WgetHandler(BaseHandler):
    def __init__(self, wget_input, wget_spe_symbol, projectid, forced):
        super().__init__(projectid, forced)
        self.wget_input = wget_input
        self.wget_spe_symbol = wget_spe_symbol

    def get_urls(self):
        with open(self.wget_input, 'r') as f:
            urls = [url.strip() for url in f.readlines()]
        mofile_name = self.longest_common_path(urls)
        return mofile_name, urls

    def run(self):
        usage = self.check_disk_usage(self.downloadpath)
        if usage > 80 and not self.forced:
            print(f'Disk usage is {usage}%. If you are sure to download, please add -f or --forced')
        else:
            mofile_name, urls = self.get_urls()
            lst_name = re.search(r"/([^/]+)/$", mofile_name)
            download_and_rename(urls, self.downloadpath, lst_name.group(1), self.wget_spe_symbol)
            md5_filepath = os.path.join(self.downloadpath, lst_name.group(1), 'MD5.txt')
            if os.path.exists(md5_filepath) :
                self.verify_md5(md5_filepath, lst_name.split('-')[1])

class longlinkdownload(BaseHandler):
    def __init__(self, wget_input, projectid, forced):
        super().__init__(projectid, forced)
        self.wget_input = wget_input

    def download_files(self):   
        os.chdir(self.downloadpath)

        wget_cmd = f'wget -c -P {self.downloadpath} -O rawdata.tar \'{self.wget_input}\''
        print (wget_cmd)
        subprocess.run(wget_cmd, shell=True, text=True)

        tar_cmd = f'tar -xvf rawdata.tar'
        print (tar_cmd)
        subprocess.run(tar_cmd, shell=True, text=True)

    def run(self):
        usage = self.check_disk_usage(self.downloadpath)
        if usage > 80 and not self.forced:
            print(f'Disk usage is {usage}%. If you are sure to download, please add -f or --forced')
        else:
            self.download_files()
            # self.verify_md5(self.md5_file, self.projectid.split('-')[-1])



if __name__ == "__main__":
    red = '\033[95m'
    blue = '\033[96m'
    END = '\033[0m'
    parser = argparse.ArgumentParser(description='Process arguments.', formatter_class=argparse.RawTextHelpFormatter)

    subparsers = parser.add_subparsers(help=f"When you find that there are some special symbols in the file such as + that cause the download to fail, you can use wget to download \
                                       \nand you can download long link with longlink", dest='subparser_name')

    parser.add_argument('-i', '--projectid', type=str, required=True,
                        help=f"If you want to download to the default location, enter only the Project ID, like {red}zx-123123-123{END} \
                            \notherwise please enter the full path, like {red}/share/xxxx/xxxxx/zx-123123-123{END}")
    parser.add_argument('-u', '--username', type=str, required=False, help='Enter your Username')
    parser.add_argument('-p', '--password', type=str, required=False, help='Enter your Password')
    parser.add_argument('-f', '--forced', action='store_true', default=False, required=False,
                        help=f"Type the -f to forced download, {blue}Note, don't turn it on as default{END}")


    parser_wget = subparsers.add_parser('wget', help='Wget download options')
    parser_wget.add_argument('--wget_input', type=str, required=True, help="Input file path for wget download")
    parser_wget.add_argument('--wget_spe_symbol', type=str, default='all',
                             help=f"Special symbol for wget download, \
                                 \n{red}you can type 'all' to download all files, or type some special symbol like '+' or '%%'{END}")

    parser_volcano = subparsers.add_parser('volcano', help='Volcano download options')
    parser_volcano.add_argument('-v', '--volcano_input', type=str, required=True, help="Input file path for volcano download")

    parser_aliyun = subparsers.add_parser('aliyun', help='Aliyun download options')
    parser_aliyun.add_argument('-a', '--key_id', type=str, required=True, help="Input file path for aliyun download")
    parser_aliyun.add_argument('-s', '--secret_key', type=str, required=True, help="Input file path for aliyun download")
    parser_aliyun.add_argument('-d', '--data_path', type=str, required=True, help="Input file path for aliyun download")


    parser_longlink = subparsers.add_parser('longlink', help='Long link download options')
    parser_longlink.add_argument('-l', '--long_link', type=str, required=True, help="Input file path for long link download")

    args = parser.parse_args()

    if hasattr(args, 'wget_input'): 
        handler = WgetHandler(args.wget_input, args.wget_spe_symbol, args.projectid, args.forced)
        handler.run()
    elif hasattr(args, 'long_link'):
        handler = longlinkdownload(args.long_link, args.projectid, args.forced)
        handler.run()
    elif hasattr(args, 'volcano_input'):
        handler = volcano_download(args.volcano_input, args.projectid, args.forced)
        handler.run()
    elif hasattr(args, 'key_id'):
        handler = aliyun_download(args.key_id, args.secret_key, args.data_path, args.projectid, args.forced)
        handler.run()
    else:
        handler = LndHandler(args.username, args.password, args.projectid, args.forced)
        handler.run()