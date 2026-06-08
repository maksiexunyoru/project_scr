#!/usr/bin/env python3

"""

result_wrap.py
Version, v1.1
Author, Xun
Mail, makise.kurisu.yoru@gmail.com
Date, 2023-09-27

"""
import os, argparse, shutil, tarfile, subprocess, re, zipfile, fileinput, sys
import datetime


import smtplib
from email.mime.text import MIMEText
from email.mime.multipart import MIMEMultipart


from subdir.forefile_deal import forefile_deal



# class MyClass:
#     def __init__(self):
#         self.email_text = "This is your result."

#     def send_email(self):
#         smtp_server = 'smtp.exmail.qq.com'
#         smtp_port = 465

#         imap_server = 'imap.exmail.qq.com'
#         imap_port = 993

#         username = 'wanghj@biomics.com.cn'
#         password = 'EtFL8dAq8EpDAemK'

#         subject = "Results report"
#         receiver = 'wangq@biomics.com.cn'  # 收件人邮箱

#         # Fetch the Message-ID of the email to reply to
#         imap_conn = imaplib.IMAP4_SSL(imap_server, imap_port)
#         imap_conn.login(username, password)
#         imap_conn.select('inbox')
#         result, data = imap_conn.search(None, 'ALL')
#         email_ids = data[0].split()
#         latest_email_id = email_ids[-1]
#         result, msg_data = imap_conn.fetch(latest_email_id, '(BODY[HEADER.FIELDS (MESSAGE-ID)])')
#         raw_email = msg_data[0][1]
#         msg = email.message_from_bytes(raw_email)
#         msg_id = msg.get("Message-ID")

#         # Setup the MIME
#         msg = MIMEMultipart()
#         msg['From'] = username
#         msg['To'] = receiver
#         msg['Subject'] = subject
#         msg['In-Reply-To'] = msg_id
#         msg['References'] = msg_id

#         # Attach the plain text
#         msg.attach(MIMEText(self.email_text, 'plain'))

#         # Send the email
#         with smtplib.SMTP_SSL(smtp_server, smtp_port) as server:
#             server.login(username, password)
#             server.sendmail(username, receiver, msg.as_string())

#         print("The message was sent")


class resHandler():
    def __init__(self, project_name, project_path, subdir = False, dont_upload = False, force_share = False):
        self.project_name = project_name
        self.project_path = project_path
        self.dont_upload = dont_upload
        self.force_share = force_share
        self.subdir = subdir
        self.result_file = 'result'
        self.report_file = 'report'

    def run_command_and_capture_output(self, command):
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        stdout, stderr = process.communicate()
        return stdout.decode('utf-8'), stderr.decode('utf-8')

    def build(self):
        if self.subdir:
            self.folder_name = self.subdir
        else:
            self.folder_name = self.project_name

        self.subfolder_name = self.folder_name + "_report"


        self.result_name = self.folder_name + "_result.tar.gz"

        os.makedirs(os.path.join(self.folder_name, self.report_file, self.subfolder_name), exist_ok=True)
        os.makedirs(os.path.join(self.folder_name, self.result_file), exist_ok=True)
    def move(self):

        result_file = [f for f in  os.listdir() if f.endswith('.tar.gz')]
        md5_file = "md5.txt"


        if len(result_file) == 1:
            file_to_move = result_file[0]
            shutil.copy(file_to_move, os.path.join(self.folder_name, self.result_file, file_to_move))
            os.rename(os.path.join(self.folder_name, self.result_file, file_to_move), os.path.join(self.folder_name, self.result_file, self.result_name))

            if os.path.exists(md5_file):
                shutil.copy(md5_file, os.path.join(self.folder_name, self.result_file, md5_file))
                with fileinput.input(files = os.path.join(self.folder_name, self.result_file, md5_file), inplace=True) as f:
                    for line in f:
                        sys.stdout.write(line.replace(file_to_move, self.result_name))

            else:
                os.system(f"md5sum {file_to_move} > {os.path.join(self.folder_name, self.result_file, md5_file)}")
        report_folder_path = os.path.join(os.getcwd(), 'report')
        report_file = [f for f in os.listdir(report_folder_path) if f.startswith('zx-')]

        if len(report_file) == 2:
            rep_1 = report_file[0]
            rep_2 = report_file[1]
            shutil.copy(os.path.join(report_folder_path, rep_1), os.path.join(self.folder_name, self.report_file, self.subfolder_name, rep_1))
            shutil.copy(os.path.join(report_folder_path, rep_2), os.path.join(self.folder_name, self.report_file, self.subfolder_name, rep_2))
            if os.path.exists(os.path.join(report_folder_path, 'src')) and not os.path.exists(os.path.join(self.folder_name, self.report_file, self.subfolder_name, 'src')):
                shutil.copytree(os.path.join(report_folder_path, 'src'), os.path.join(self.folder_name, self.report_file, self.subfolder_name, 'src'))

        pass
    
    def targz(self):
        with tarfile.open(os.path.join(self.folder_name, self.report_file, self.subfolder_name) + '.tar.gz', 'w:gz') as tar:
            tar.add(os.path.join(self.folder_name, self.report_file, self.subfolder_name), arcname=self.subfolder_name)
        shutil.rmtree(os.path.join(self.folder_name, self.report_file, self.subfolder_name))

    def zip_folder(self):
        zip_file_path = os.path.join(self.folder_name, self.report_file, f"{self.subfolder_name}.zip")
        with zipfile.ZipFile(zip_file_path, 'w', zipfile.ZIP_DEFLATED) as zipf:
            for root, _, files in os.walk(os.path.join(self.folder_name, self.report_file, self.subfolder_name)):
                for file in files:
                    file_path = os.path.join(root, file)
                    arcname = os.path.relpath(file_path, start=self.folder_name)
                    zipf.write(file_path, arcname)
        shutil.rmtree(os.path.join(self.folder_name, self.report_file, self.subfolder_name))

    def check_if_shared(self, file_path):

        check_command = "BaiduPCS-Go share l"
        print ("shareing ...")
        shared_features, _ = self.run_command_and_capture_output(check_command)

        result_regex = r"(\d+)\s+https://pan.baidu.com/s/\S+\s+\S+\s+(/Project/[^\s]+)\s+(/Project/[^\s]+)\s+(\d{4}/\d{2}/\d{2} \d{2}:\d{2}:\d{2})"
        shares = re.findall(result_regex, shared_features)

        current_time = datetime.datetime.now()
        for share_id, feature_dir, shared_path, expiry in shares:
            expiry_time = datetime.datetime.strptime(expiry, "%Y/%m/%d %H:%M:%S")
            if file_path in shared_path and current_time < expiry_time:
                print(f"directory : {file_path} has already been shared，Expiration time: {expiry}")
                return True
            elif file_path in shared_path:
                print(f"directory :  {file_path}  share link has expired。")
                return False

        return False
    
    def upload(self):
        if self.subdir:
            # baidu_command = f"BaiduPCS-Go upload --policy overwrite {self.folder_name}/* /Project/{self.project_name}/personalize/{self.subdir}"
            baidu_command = f"BaiduPCS-Go upload {self.folder_name}/* /Project/{self.project_name}/personalize/{self.subdir}"
            report_file_path = os.path.join('/Project', self.project_name, 'personalize', self.subdir, self.report_file)
            result_file_path = os.path.join('/Project', self.project_name, 'personalize', self.subdir, self.result_file)
        else:
            baidu_command = f"BaiduPCS-Go upload {self.folder_name} /Project"   # rsync for overwrite with changed
            report_file_path = os.path.join('/Project', self.folder_name, self.report_file)
            result_file_path = os.path.join('/Project', self.folder_name, self.result_file)

        print(baidu_command)
        os.system(baidu_command)

        if not self.check_if_shared(report_file_path) or self.force_share :
            share_command = f"BaiduPCS-Go share s --period 30 {report_file_path} && BaiduPCS-Go share s --period 30 {result_file_path}"
            
            print(share_command)
            self.run_command_and_capture_output(share_command)

            stdout, _ = self.run_command_and_capture_output(share_command)
            result_regex = r"链接: (https:\/\/pan\.baidu\.com\/s\/\S+), 密码: (\S+)"
            self.matches = re.findall(result_regex, stdout)
        else:
            self.matches = []

    
    def mail(self):
        username = os.getlogin()
        # n_id = re.match(r"zx[\d\-]+(?<=\d)", self.project_name)
        # n_id.group()
        p_re = os.path.dirname(self.project_path)
        if len(self.matches) == 2:
            result_link, result_password = self.matches[1]
            report_link, report_password = self.matches[0]
            
            self.email_text = f"""dear wangqi/other:

        result_link: {result_link}  password: {result_password}
        report_link: {report_link}  password: {report_password}

        The location for project:        project:\{username}/{self.project_name}
        The location for raw data:      /share/backup01/{username}/{self.project_name}
        The location for configfile:       {p_re}

Best wishes"""
            print(self.email_text)
        else:
            print ("done!")

    def run(self):
        self.build()
        self.move()
        self.zip_folder()
        if not self.dont_upload:
            self.upload()
            self.mail()
            

        pass


if __name__ == "__main__":
    red = '\033[95m'
    blue = '\033[96m'
    END = '\033[0m' 
    parser = argparse.ArgumentParser(description='Process arguments.', formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument('-i', '--project_name', type=str, required=False, 
                        help=f"enter your project name, {blue}Note, Enter the full project name,if you have forefile ,you can Empty {END}")
    parser.add_argument('-s', '--subdir', type=str, required=False,
                        help=f"type the -s to set the subdir")
    parser.add_argument('-p', '--project_path', type=str, required=False, default=os.getcwd(),
                        help=f"enter your project path, default is current path")
    parser.add_argument('-n', '--dont_upload', action='store_const', const=True, default=False, required=False,
                        help=f"type the -n to not upload, {blue}Note, don't turn it on as default{END}")
    parser.add_argument('-f', '--force_share', action='store_const', const=True, default=False, required=False,
                        help=f"type the -f to force share, {blue}Note, don't turn it on as default{END}")

    parser.add_argument('-M', '--Mail_send', action='store_const', const=True, default=False, required=False, 
                        help=f"type the -M to send email , {red} !!!!!DONT USE IT {END}")
                                      
    args = parser.parse_args()

    if args.project_name is None:
        fore_file = os.path.dirname(args.project_path) + '/fore.txt'
        data_f = forefile_deal()
        data_f.parse_config_lines(fore_file)
        args.project_name =data_f.data['project_name']



    res_h = resHandler(args.project_name, args.project_path, args.subdir, args.dont_upload, args.force_share)
    res_h.run()
