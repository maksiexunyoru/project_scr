#!/share/work/biosoft/python/Python3/bin/python3

"""

Purpose, profile generation
Version, v1.3
Adaptation, rnaseq, reseq, amplicon(new)
Author, Xun
Mail, makise.kurisu.yoru@gmail.com
Date, 2023-06-15

next update in 2023-08-15

next updata in 2023-10-21

"""

import re , os , argparse, subprocess, zipfile, io
import pandas as pd

from colorama import init, Fore


from subdir.ref_database import type_database



class ConfigManager:
    """Class to manage the config data."""

    class AutoVivification(dict):
        """Implementation of perl's autovivification feature."""
        def __getitem__(self, item):
            try:
                return dict.__getitem__(self, item)
            except KeyError:
                value = self[item] = type(self)()
                return value


    def __init__(self):
        self.data = self.AutoVivification()
        self.meta = self.AutoVivification()
        self.sep_counter = 1  # Counter for sep keys
    
    def parse_config_lines(self, file_path):
        with open(file_path, 'r') as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('#'):
                    key, *values = re.split(r'\s+', line)
                    # Convert all values to strings
                    values = [str(v) for v in values]

                    if key.lower() == 'sep':
                        key = "sep" + str(self.sep_counter)
                        self.sep_counter += 1
                    if key.lower().startswith('sep'):
                        self.data['sep'][key] = ' '.join(values)

                    elif key.lower() == 'com':
                        self.data['group'] = ' '.join(values)
                        self.data['group_keys'] = self.data['group'].split()
                        # print (self.data)


                    elif key.lower() in ['project', 'project_name', 'ref', 'ref_url', 'type', 'datapath', 'datatype']:
                        self.data[key] = ' '.join(values)
                    else:
                        if self.data['project'] == 'rnaseq':
                            if len(values) == 1:
                                self.meta[key]['group'] = values[0]
                            elif len(values) == 2:
                                self.meta[key]['new_name'] = values[0]
                                self.meta[key]['group'] = values[1]
                        elif self.data['project'] == 'reseq':
                            if len(values) == 0:
                                self.meta[key]['new_name'] = key
                            elif len(values) == 1:
                                self.meta[key]['new_name'] = values[0]
                            elif len(values) > 1:
                                print ('{} 有多个值,请检查'.format(key))
                        elif self.data['project'] in {'16s', '18s', 'its'}:
                            if len(values) == 1:
                                self.meta[key]['group'] = values[0]
                            elif len(values) == 2:
                                if len(self.data['group_keys']) == 1:
                                    self.meta[key]['new_name'] = values[0]
                                    self.meta[key]['group'] = values[1]
                                elif len(self.data['group_keys']) == 2:
                                    self.meta[key]['group'] = values[0]
                                    self.meta[key]['group2'] = values[1]
                                else :
                                    print ('check your com keys')
                            elif len(values) == 3:
                                self.meta[key]['new_name'] = values[0]
                                self.meta[key]['group'] = values[1]
                                self.meta[key]['group2'] = values[2]

    def process_sep_keys(self):
        for key in self.data['sep']:
            values = self.data['sep'][key].split() # type: ignore
            match_found = False
            sep_check_flag = False  # Reset the flag for each value
            for value in values:
                if ',' in value:
                    for sub_value in value.split(','):
                        if any(sub_value == v.get('new_name', '') for v in self.meta.values()):
                            if not sep_check_flag:
                                print('{} 比对上了 new_name'.format(key))
                                sep_check_flag = True
                        elif sub_value in self.meta:
                            if not sep_check_flag:
                                print('{} 比对上了 row_name'.format(key))
                                sep_check_flag = True
                        else:
                            raise ValueError("无法比对: {}".format(sub_value))
                    self.data['new_sep'][key] = ';'.join(values)  # Save to new_sep in data dictionary
                else:
                    if any(value == v.get('new_name', '') for v in self.meta.values()):
                        match_found = True
                        if not sep_check_flag:
                            print('{} 比对上了 new_name'.format(key))
                            sep_check_flag = True
                        self.data['com'][key] = ','.join(values)  # Save to com in data dictionary
                    elif value in self.meta:
                        match_found = True
                        if not sep_check_flag:
                            print('{} 比对上了 row_name'.format(key))
                            sep_check_flag = True
                        self.data['com'][key] = ','.join(values)  # Save to com in data dictionary
                    elif any(value in v.get('group', '') for value in values for v in self.meta.values()):
                        match_found = True
                        new_group_values = []
                        group_dict = {}
                        for value in values:
                            group_dict[value] = [k for k, v in self.meta.items() if v.get('group', '') == value]
                        for group, group_keys in group_dict.items():
                            new_names = [v.get('new_name', '') for k, v in self.meta.items() if k in group_keys and v.get('new_name', '')]
                            row_names = [k for k, v in self.meta.items() if k in group_keys and not v.get('new_name', '')]
                            group_names = new_names if new_names else row_names
                            new_group_values.append(','.join(group_names))
                        new_group_value = ( '_vs_'.join(values) + ':' + ';'.join(new_group_values))
                        if not sep_check_flag:
                            print ('{} 比对上了 group'.format(key))
                            sep_check_flag = True
                        self.data['new_sep'][key] = new_group_value  # Save to new_sep in data dictionary
                    if not match_found:
                        raise ValueError("无法比对: {}".format(value))

    def calculate_kmean(self):
        #Kmean
        group_dict = {}
        for key, value in self.meta.items():
            if value['group'] not in group_dict:
                group_dict[value['group']] = []
            if value.get('new_name', None):
                group_dict[value['group']].append(value.get('new_name', key))
            else:
                group_dict[value['group']].append(key)
        # print (group_dict)
        if len(group_dict) < 3:
            print ('样品组少于3组,无法进行Kmean分析')
        else:
            group_strings = []
            for key, value in group_dict.items():
                group_strings.append(','.join(value))
            result_string = ';'.join(group_strings)
            self.data['Kmean'] = result_string

    def get_qstat_and_other(self, file_path):
        global dir_path
        global para_config
        dir_path = os.path.dirname(file_path)
        # report_files = [f for f in os.listdir(self.data['datapath']) if 'Report' in f and f.endswith('.zip')]
        report_files = [os.path.join(dirpath, f)
            for dirpath, _, filenames in os.walk(self.data['datapath'])
            for f in filter(lambda f: ('report' in f.lower() or 'result' in f.lower()) and f.endswith('.zip'), filenames)]
        print ('report_files')
        print (report_files)
        if report_files:    
            if len(report_files) == 1:
                with zipfile.ZipFile(report_files[0], 'r') as myzip:
                    target_files = {
                        'data_table': None,
                        'project_info': None,
                        'qc.summary': None
                    }
                    for name in myzip.namelist():
                        for key in target_files:
                            if key in name and name.endswith('.xls'):
                                target_files[key] = name

                    if self.data['project'] == 'rnaseq':
                        ref_qc_r = pd.read_csv(io.BytesIO(myzip.open(target_files['qc.summary']).read()), sep='\t')
                        if all('new_name' in info for info in self.meta.values()):
                            ref_qc_r['Sample'] = ref_qc_r['Sample'].replace({sample_name: info['new_name'] for sample_name, info in self.meta.items()})
                        ref_qc_r = ref_qc_r.sort_values(by='Sample')
                        # print (ref_qc_r)
                        columns_to_convert = ['Raw Base(G)', 'Clean Base(G)']
                        ref_qc_r[columns_to_convert] = ref_qc_r[columns_to_convert].apply(lambda x: (x / 1000000000).round(2) if (x > 100000000).all() else x)

                        ref_qc_r.to_csv(dir_path + '/qstat.xls', sep='\t', index=False)
                        if ref_qc_r is not None:
                            print ('qstat.xls已生成')
                    if self.data['project'] in {'16s', '18s', 'its'}:
                        data_r = pd.read_csv(io.BytesIO(myzip.open(target_files['data_table']).read()), sep='\t')
                        info_r = pd.read_csv(io.BytesIO(myzip.open(target_files['project_info']).read()), sep='\t')
                        if all('new_name' in info for info in self.meta.values()):
                            data_r['Sample'] = data_r['Sample'].replace({sample_name: info['new_name'] for sample_name, info in self.meta.items()})
                        data_r.to_csv(dir_path + '/qstat.xls', sep='\t', index=False)
                        para_config = info_r.iloc[3,1].split(",")
                        para_config.append(data_r['Avglen(nt)'].min())

                        # print(para_config)
                        
                        if data_r is not None:
                            print ('qstat.xls已生成')
            else:
                print ('报告文件有多个或者没有,请检查')

    def touch_fastmap(self, file_path):

        def create_pattern(sample):
            # return re.sub(r'[-_]', '[-_]', sample)
                pattern = r'\b' + re.escape(sample) + r'\b'
                pattern = re.sub(r'[-_]', '[-_]', pattern)
                return pattern
        def matches_any_pattern(s, patterns):
            return any(re.match(pattern, s) for pattern in patterns)
        def replace_sample_id(original_sample, valid_samples):
            if not isinstance(original_sample, str):
                original_sample = str(original_sample)


            for sample in valid_samples:
                if re.match(create_pattern(sample), original_sample):
                    return sample
            return original_sample

        global dir_path
        dir_path = os.path.dirname(file_path)
        file_fastmap = dir_path + '/fastmap.txt'
   
        report_files = [os.path.join(dirpath, f)
        for dirpath, _, filenames in os.walk(self.data['datapath'])
        for f in filter(lambda f: 'SampleSeq_info.xls' == f , filenames)]
        bar_pri = pd.read_csv(report_files[0], sep='\t', header=None)

        final_data = pd.DataFrame(columns=['#SampleID', 'BarcodeSequence', 'LinkerPrimerSequence'])

        valid_samples = [sample_name for sample_name, info in self.meta.items()]


        final_data['#SampleID'] = bar_pri.iloc[:, 0].apply(lambda s: replace_sample_id(s, valid_samples))
        final_data['BarcodeSequence'] = bar_pri.iloc[:, 1]
        final_data['LinkerPrimerSequence'] = bar_pri.iloc[:, 2]

        for group in self.data['group_keys']:
            final_data[group] = 1
        final_data['Description'] = 'amplicon'

        
        if len(self.data['group_keys']) == 1:
            final_data[self.data['group_keys'][0]] = final_data['#SampleID'].map({sample_name: info['group'] for sample_name, info in self.meta.items()})
        elif len(self.data['group_keys']) == 2:
            final_data[self.data['group_keys'][0]] = final_data['#SampleID'].map({sample_name: info['group'] for sample_name, info in self.meta.items()})
            final_data[self.data['group_keys'][1]] = final_data['#SampleID'].map({sample_name: info['group2'] for sample_name, info in self.meta.items()})

        valid_patterns = [create_pattern(sample) for sample in valid_samples]
        mask = final_data['#SampleID'].apply(lambda s: matches_any_pattern(s, valid_patterns))
        final_data = final_data[mask]
        if  {sample_name: info['new_name'] for sample_name, info in self.meta.items() if 'new_name' in info and info['new_name']}:
            final_data['#SampleID'] = final_data['#SampleID'].replace({sample_name: info['new_name'] for sample_name, info in self.meta.items()})

        if file_fastmap is not None:
            print('fastmap.txt已生成')
        final_data.to_csv(file_fastmap, sep='\t', index=False)

    def get_id_meta(self):
        global dir_path
        global file_id
        global file_meta
        file_id = dir_path + '/id.txt'
        if self.data['project'] == 'rnaseq':
            file_meta = dir_path + '/meta.txt'
            with open(file_meta, 'w') as f:
                f.write('ID\tgroup\n')
                for key, value in self.meta.items():
                    if value['new_name']:
                        f.write(f"{value['new_name']}\t{value['group']}\n")
                    else:
                        f.write(f"{key}\t{value['group']}\n")

        with open(file_id, 'w') as g:
            for key, value in self.meta.items():
                if value['new_name']:
                    g.write(f"{value['new_name']}\t{key}\n")
                else:
                    g.write(f"{key}\n")

    def get_cfg(self):
        global file_cfg
        file_cfg = dir_path + '/data.cfg.txt'
        if self.data['project'] == 'rnaseq' or self.data['project'] == 'reseq':
            if 'raw' in self.data['datatype'].lower():
                print ('\nexecute get_data_cfg.pl')
                print ('perl /share/nas5/wanghj/project_scr/config/get_data_cfg.pl -idlist {} -o {} -id {} -type raw\n'.format(file_id, file_cfg, self.data['datapath']))
                perl_command = 'perl /share/nas5/wanghj/project_scr/config/get_data_cfg.pl -idlist {} -o {} -id {} -type raw'.format(file_id, file_cfg, self.data['datapath'])
            else:
                print ('\nexecute get_data_cfg.pl')
                print ('perl /share/nas5/wanghj/project_scr/config/get_data_cfg.pl -idlist {} -o {} -id {}\n'.format(file_id, file_cfg, self.data['datapath']))
                perl_command = 'perl /share/nas5/wanghj/project_scr/config/get_data_cfg.pl -idlist {} -o {} -id {}'.format(file_id, file_cfg, self.data['datapath'])
        if self.data['project'] in {'16s', '18s', 'its'}:
            print ('\nexecute get_data_cfg.pl')
            print ('perl /share/nas5/wanghj/project_scr/config/get_data_cfg.pl -idlist {} -o {} -id {} -type amp\n'.format(file_id, file_cfg, self.data['datapath']))
            perl_command = 'perl /share/nas5/wanghj/project_scr/config/get_data_cfg.pl -idlist {} -o {} -id {} -type amp'.format(file_id, file_cfg, self.data['datapath'])
        result = subprocess.run(perl_command, shell=True, capture_output=True, text=True)
    
    def touch_wsh(self):
        global dir_path
        wsh_path = os.path.join(dir_path, 'w.sh')
        if not os.path.exists(wsh_path):
            with open(wsh_path, 'w') as f:
                if self.data['project'] == 'rnaseq':
                    f.write('perl /share/work/wangq/piplines/bin/rna_seqv2.0/rna_seq.pl -cfg config.txt -od ann -step ')
                elif self.data['project'] == 'reseq':
                    f.write('perl /share/work/pipline/reseqv2.0/reseq_pip.pl -cfg config.txt -od ann -step ')
                elif self.data['project'] in {'16s', '18s', 'its'}:
                    f.write('perl /share/work/wanghj/piplines/micro_biome_v2/qiime2_deblur_pip.pl -cfg config.txt -od ann -step ')

    ### working on this function ###
    def read_config_file(self, file_path):
        self.parse_config_lines(file_path)
        self.get_qstat_and_other(file_path)
        self.get_id_meta()
        self.touch_wsh()
        if self.data['project'] == 'rnaseq' or self.data['project'] == 'reseq':
            if self.data['project'] == 'rnaseq':
                self.process_sep_keys()
                self.calculate_kmean()
        if self.data['project'] in {'16s', '18s', 'its'}:
            self.touch_fastmap(file_path)
        self.get_cfg()

        return self.data, self.meta, dir_path, file_cfg





class rnaseq_ConfigGenerator:
    def __init__(self, config_path, data, cfg):
        self.config_path = config_path
        self.data = data
        self.cfg = cfg

    def name_group(self):
        n_id = re.match(r"zx[\d\-]+(?<=\d)", self.data['project_name'])
        current_path = os.getcwd()
        with open(self.config_path, 'w') as n:
            n.write('### Sample_info ###########################' + '\n\n')
            n.write('Project_name' + '\t' + self.data['project_name'] + '\n')
            n.write('Project_id' + '\t' + n_id.group()+ '\n') # type: ignore
            n.write('only_analysis    0   #只分析项目' + '\n\n')
            n.write('qstat' + '\t' + current_path + '/qstat.xls'+'\n')
            n.write('metadata' + '\t' + current_path + '/meta.txt'+'\n')
            n.write('group' + '\t' + 'group'+'\n\n')
            n.write ('# data_type cleanData #cleanData rawData\n')
            if 'raw' in self.data['datatype'].lower():
                n.write('data_type   rawData\n\n')
            else:
                n.write('data_type   cleanData\n\n')
            n.write('\n\n')
            n.write('### Sample_group ###########################' + '\n\n')
            if self.data['com']:
                for key, value in self.data['com'].items():
                    n.write(f'Com  {value}\n')
            elif self.data['new_sep']:
                for key, value in self.data['new_sep'].items():
                    n.write(f'Sep  {value}\n')
            else:
                print ('分组信息为空，请检查配置文件')
            if self.data['Kmean']:
                n.write(f'Kmean  {self.data["Kmean"]}\n\n')
            else:
                n.write('\n\n')



    def copy_file(self, input_file_path):
        # Update the paths to the software and settings files
        software_path = '/share/nas5/wanghj/project_scr/config/defult/software_ref.txt'
        set_info = '/share/nas5/wanghj/project_scr/config/defult/defult_ref.txt'
        # Do the copying
        self._copy_to_config_file(software_path, '### Software_info ###########################')
        self._copy_ref_genome_info(input_file_path)
        self._copy_to_config_file(set_info)

    def _copy_to_config_file(self, input_file_path, heading=None):
        with open(input_file_path, 'r') as input_file, open(self.config_path, 'a') as output_file:
            if heading:
                output_file.write(heading + '\n\n')
            for line in input_file:
                output_file.write(line)
            output_file.write('\n\n')

    def _copy_ref_genome_info(self, input_file_path):
        with open(input_file_path, 'r') as input_file, open(self.config_path, 'a') as output_file:
            output_file.write('### Ref_Genome_info ###########################' + '\n\n')
            if self.data['ref_url']:
                output_file.write('ref_url' + '\t' + self.data['ref_url'] + '\n')
            for line in input_file:
                output_file.write(line)
            output_file.write('\n\n')
        
    def generate_config_file(self, species_input):
        type_database(self.config_path, species_input)


    def data_cfg(self, input_file_path):
        self._copy_to_config_file(input_file_path, '### data_cfg ###########################')



    def run(self):
        self.name_group()
        self.copy_file(self.data['ref']+'/cfg.txt')
        self.generate_config_file(self.data['type'])
        self.data_cfg(self.cfg)



class reseq_ConfigGenerator():
    def __init__(self, config_path, data, meta, cfg_path):
        self.config_path = config_path
        self.data = data
        self.meta = meta
        self.cfg = cfg_path
    
    def name_group(self):
        n_id = re.match(r"zx[\d\-]+(?<=\d)", self.data['project_name'])
        current_path = os.getcwd()
        with open(self.config_path, 'w') as n:
            n.write('### Sample_info ###########################' + '\n\n')
            n.write('projectTitle' + '\t' + self.data['project_name'] + '\n')
            n.write('projectID' + '\t' + n_id.group()+ '\n') # type: ignore
            # print (self.meta)
            if self.meta:
                n.write('Sample_Project' + '\t' + self.meta[list(self.meta.keys())[0]].get('new_name', None) + '\t' + '#用于展示结果的代表样品' + '\n\n')
            else:
                n.write('Sample_Project' + '\t' + 'None' + '\t' + '#用于展示结果的代表样品' + '\n\n')
            n.write('\n\n')




    def copy_file(self, input_file_path):
        # Update the paths to the software and settings files
        software_path = '/share/nas5/wanghj/project_scr/config/defult/software_reseq.txt'
        set_info = '/share/nas5/wanghj/project_scr/config/defult/defult_reseq.txt'
        # Do the copying
        self._copy_to_config_file(software_path, '### Software_info ###########################')
        self._copy_ref_genome_info(input_file_path)
        self._copy_to_config_file(set_info)

    def _copy_to_config_file(self, input_file_path, heading=None):
        with open(input_file_path, 'r') as input_file, open(self.config_path, 'a') as output_file:
            if heading:
                output_file.write(heading + '\n\n')
            for line in input_file:
                output_file.write(line)
            output_file.write('\n\n')

    def _copy_ref_genome_info(self, input_file_path):
        with open(input_file_path, 'r') as input_file, open(self.config_path, 'a') as output_file:
            output_file.write('### Ref_Genome_info ###########################' + '\n\n')
            output_file.write('ref_url' + '\t' + self.data['ref_url'] + '\n')
            for line in input_file:
                output_file.write(line)
            output_file.write('\n\n')
        
    def data_cfg(self, input_file_path):
        self._copy_to_config_file(input_file_path, '### data_cfg ###########################')



    def run(self):
        self.name_group()
        self.copy_file(self.data['ref']+'/cfg.txt')
        self.data_cfg(self.cfg)



class amp_ConfigGenerator():
    def __init__(self, config_path, data, meta, cfg_path):
        self.config_path = config_path
        self.data = data
        self.meta = meta
        self.cfg = cfg_path
    
    def name_group(self):
        global para_config
        n_id = re.match(r"zx[\d\-]+(?<=\d)", self.data['project_name'])
        current_path = os.getcwd()
        with open(self.config_path, 'w') as n:
            n.write('### Sample_info ###########################' + '\n\n')
            n.write('Project' + '\t' + self.data['project'].upper() + '\n')
            n.write('projectID' + '\t' + n_id.group()+ '\n')
            n.write('projectTitle' + '\t' + self.data['project_name'] + '\n')
            n.write('fastmap' + '\t' + current_path + '/fastmap.txt'+'\n')
            n.write('env_factor' + '\t' + current_path + '/env.txt'+'\n')
            n.write('\n\n')
            n.write('### Sample_group ###########################' + '\n\n')
            if len(self.data['group_keys']) == 1:
                n.write('Com' + '\t' + self.data['group_keys'][0] + '\n')
            elif len(self.data['group_keys']) == 2:
                n.write('Com' + '\t' + self.data['group_keys'][0] + ',' + self.data['group_keys'][1] + '\n')
            else:
                print ('please check your com keys')
            n.write('\n\n')
            n.write('### DataBase ###########################' + '\n\n')
            if self.data['project'] == '16s':
                n.write('classifier_16S=/share/nas5/wanghj/data/w_q2/database/qiime2_database/16s_18s/silva-138-99-nb-classifier.qza\n')
            elif self.data['project'] == '18s':
                n.write('classifier_18S=/share/nas5/wanghj/data/w_q2/database/qiime2_database/16s_18s/silva-138-99-nb-classifier.qza\n')
                n.write('18S_ref=/share/nas5/wanghj/data/w_q2/database/qiime2_database/refs/gb203_pr2_all_10_28_99p_clean_prob-rm.qza\n')
            elif self.data['project'] == 'its':
                n.write('classifier_ITS=/share/nas5/wanghj/data/w_q2/database/qiime2_database/its/classifier_sh_refs_qiime_ver9_99_s_all_27.10.2022_ITS.qza\n')
                n.write('ITS_ref=/share/work/database/16srRNA_database/qiime2_classifier_database/UNITE_sh_refs_qiime_ver8_99_s_all_02.02.2019.qza\n')
            
            n.write('primerf' + '\t' + para_config[0] + '\n')
            n.write('primerr' + '\t' + para_config[1] + '\n')
            n.write('trim_length' + '\t' + str(int(para_config[2])) + '\n')

            n.write('\n\n')

    def copy_file(self):
        # Update the paths to the software and settings files
        set_info = '/share/nas5/wanghj/project_scr/config/defult/defult_amp.txt'
        # self._copy_ref_genome_info(input_file_path)
        self._copy_to_config_file(set_info)
    
    def _copy_to_config_file(self, input_file_path, heading=None):
        with open(input_file_path, 'r') as input_file, open(self.config_path, 'a') as output_file:
            if heading:
                output_file.write(heading + '\n\n')
            for line in input_file:
                output_file.write(line)
            output_file.write('\n\n')
    def data_cfg(self, input_file_path):
        self._copy_to_config_file(input_file_path, '### data_cfg ###########################')

    def run(self):
        self.name_group()
        self.copy_file()
        self.data_cfg(self.cfg)

    

def main():
    global data
    parser = argparse.ArgumentParser(description='Read fore file script')
    parser.add_argument('-i', '--file', default=os.getcwd() + '/fore.txt', help='File to read')
    args = parser.parse_args()
    file_path = os.path.abspath(args.file)

    config_manager = ConfigManager()
    data, meta, path, cfg_path = config_manager.read_config_file(file_path)
    
    

    config_path = path + '/config.txt'
    print_rna = '/share/nas5/wanghj/project_scr/config/defult/print_rnaseq.txt'

    if data['project'] == 'rnaseq':
        print (['本分析为转录组测序'])
        with open(print_rna, 'r') as file:
            print(Fore.LIGHTMAGENTA_EX + file.read() + Fore.RESET)
        rnaseq_ConfigGenerator(config_path, data, cfg_path).run()
    elif data['project'] == 'reseq':
        print ('本分析为重测序')
        reseq_ConfigGenerator(config_path, data, meta, cfg_path).run()
    elif data['project'] in {'16s', '18s', 'its'}:
        print ('本分析为' + data['project'] + '测序' )
        amp_ConfigGenerator(config_path, data, meta, cfg_path).run()
        # reseq_ConfigGenerator(config_path, data, meta, cfg_path).run()



if __name__ == "__main__":
    main()



