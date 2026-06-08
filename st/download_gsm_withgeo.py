#!/usr/bin/env python3
import os
import requests
import ftplib
import argparse
from bs4 import BeautifulSoup
from urllib.parse import urlparse, unquote

def get_gsm_links(gse_id):
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse_id}"
    response = requests.get(url)
    soup = BeautifulSoup(response.text, 'html.parser')

    gsm_links = []
    for link in soup.find_all('a'):
        href = link.get('href')
        if href and 'acc.cgi?acc=GSM' in href:
            gsm_links.append(f"https://www.ncbi.nlm.nih.gov{href}")

    return gsm_links

def download_ftp_file(ftp_url, output_dir, timeout, retries=3):
    parsed_url = urlparse(ftp_url)
    file_name = unquote(parsed_url.path.split('/')[-1])
    output_path = os.path.join(output_dir, file_name)
    
    def get_remote_file_size(ftp, path):
        return ftp.size(path)

    for attempt in range(retries):
        try:
            ftp = ftplib.FTP(parsed_url.hostname, timeout=timeout)
            ftp.login()

            remote_file_size = get_remote_file_size(ftp, parsed_url.path)

            if os.path.exists(output_path):
                local_file_size = os.path.getsize(output_path)
                if local_file_size == remote_file_size:
                    print(f"File {file_name} already exists and is complete, skipping download.")
                    ftp.quit()
                    return
                else:
                    print(f"File {file_name} is incomplete, re-downloading...")

            with open(output_path, 'wb') as f:
                ftp.retrbinary(f'RETR {parsed_url.path}', f.write)
            
            ftp.quit()
            print(f"Downloaded {file_name} ")
            return
        
        except EOFError:
            print(f"EOFError encountered during download of {file_name}, attempt {attempt + 1} of {retries}")
            if attempt < retries - 1:
                continue
            else:
                raise
        except Exception as e:
            print(f"An error occurred: {e}")
            if attempt < retries - 1:
                continue
            else:
                raise

def download_gsm_files(gsm_links, output_dir, timeout):
    for gsm_link in gsm_links:
        gsm_data_dir = f"{output_dir}/{gsm_link.split('=')[1]}"
        print (gsm_data_dir)
        os.makedirs(gsm_data_dir, exist_ok=True)
        
        response = requests.get(gsm_link)
        soup = BeautifulSoup(response.text, 'html.parser')

        for link in soup.find_all('a'):
            href = unquote(link.get('href'))
            if href.startswith('ftp'):
                for file_url in href.split('\n'):
                    print(f"Downloading {file_url}")
                    download_ftp_file(file_url, gsm_data_dir, timeout)
                    print(f"Downloaded {file_url}")
        print("\n")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Download GSM files from GEO.")
    parser.add_argument('-i', '--input', required=False, help='GSE ID')
    parser.add_argument('-o', '--output', default='.', help='Output directory (default: current directory)')
    parser.add_argument('-t', '--timeout', type=int, default=240, help='Timeout for FTP connection in seconds (default: 240)')
    args = parser.parse_args()

    gse_id = args.input
    output_dir = args.output
    timeout = args.timeout

    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    gsm_links = get_gsm_links(gse_id)
    # gsm_links = get_gsm_links('GSE212903')
    download_gsm_files(gsm_links, output_dir, timeout)