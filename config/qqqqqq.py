#!/share/work/biosoft/python/Python3/bin/python3

"""

Purpose, profile generation
Version, v1.0
Adaptation, rnaseq, reseq, amplicon
Author, Xun
Mail, makise.kurisu.yoru@gmail.com
Date, 2023-06-15

"""

import re , os , argparse, subprocess, zipfile, io
import pandas as pd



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
                    elif key.lower() in ['project', 'project_name', 'ref', 'ref_url', 'type', 'datapath']:
                        self.data[key] = ' '.join(values)
                    else:
                        if self.data['project'] == 'rnaseq':
                            if len(values) == 1:
                                self.meta[key]['group'] = values[0]
                            elif len(values) > 1:
                                self.meta[key]['new_name'] = values[0]
                                self.meta[key]['group'] = values[1]
                        elif self.data['project'] == 'reseq':
                            if len(values) == 1:
                                self.meta[key]['new_name'] = values[0]
                            elif len(values) > 1:
                                print ('{} 有多个值,请检查'.format(key))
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
            group_dict[value['group']].append(value.get('new_name', key))

        if len(group_dict) < 3:
            print ('样品组少于3组,无法进行Kmean分析')
        else:
            group_strings = []
            for key, value in group_dict.items():
                group_strings.append(','.join(value))
            result_string = ';'.join(group_strings)
            self.data['Kmean'] = result_string
    def get_qstat_and_other(self):
        # report_files = [f for f in os.listdir(self.data['datapath']) if 'Report' in f and f.endswith('.zip')]
        report_files = [os.path.join(dirpath, f)
                for dirpath, _, filenames in os.walk(self.data['datapath'])
                for f in filter(lambda f: 'Report' in f and f.endswith('.zip'), filenames)]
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
                    print (ref_qc_r)
                if self.data['project'] == '16s' or self.data['project'] == '18s' or self.data['project'] == 'its':
                    data_r = pd.read_csv(io.BytesIO(myzip.open(target_files['data_table']).read()), sep='\t')
                    info_r = pd.read_csv(io.BytesIO(myzip.open(target_files['project_info']).read()), sep='\t')
                    print (data_r)
                    print (info_r)
    def get_id_meta(self,file_path):
        global dir_path
        global file_id
        global file_meta
        dir_path = os.path.dirname(file_path)
        file_id = dir_path + '/id.txt'
        file_meta = dir_path + '/meta.txt'
        if data['project'] == 'rnaseq':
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
        perl_command = 'perl /share/nas5/wanghj/project_scr/config/get_data_cfg_ref.pl -idlist {} -o {} -id {}'.format(file_id, file_cfg, self.data['datapath'])
        result = subprocess.run(perl_command, shell=True, capture_output=True, text=True)
    
    

    ### working on this function ###

    def read_config_file(self, file_path):
        self.parse_config_lines(file_path)
        if self.data['project'] == 'rnaseq':
            self.process_sep_keys()
            self.calculate_kmean()
        return self.data, self.meta


    def id_meta_cfg(self, file_path):
        self.get_id_meta(file_path)
        self.get_cfg()
        return dir_path, file_cfg

        


            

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
            n.write('group' + '\t' + 'group'+'\n')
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
        software_path = '/share/nas5/wanghj/project_scr/config/software_ref.txt'
        set_info = '/share/nas5/wanghj/project_scr/config/defult_ref.txt'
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
            n.write('Sample_Project' + '\t' + self.meta[list(self.meta.keys())[0]].get('new_name', None) + '\t' + '#用于展示结果的代表样品' + '\n\n')
            n.write('\n\n')


    def copy_file(self, input_file_path):
        # Update the paths to the software and settings files
        software_path = '/share/nas5/wanghj/project_scr/config/software_reseq.txt'
        set_info = '/share/nas5/wanghj/project_scr/config/defult_reseq.txt'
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
        n_id = re.match(r"zx[\d\-]+(?<=\d)", self.data['project_name'])
        current_path = os.getcwd()
        with open(self.config_path, 'w') as n:
            n.write('### Sample_info ###########################' + '\n\n')
            n.write('projectID' + '\t' + self.data['project_name'] + '\n')
            n.write('projectID' + '\t' + n_id.group()+ '\n')
            n.write('fastemap' + '\t' + current_path + '/fastemap.txt'+'\n')
            n.write('env_factor' + '\t' + current_path + '/env.txt'+'\n')
        


    def copy_file(self, input_file_path):
        # Update the paths to the software and settings files
        set_info = '/share/nas5/wanghj/project_scr/config/defult_amp.txt'
        # Do the copying
        self._copy_ref_genome_info(input_file_path)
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
        self.copy_file(self.data['ref']+'/cfg.txt')
        self.data_cfg(self.cfg)



def main():
    global data
    parser = argparse.ArgumentParser(description='Read fore file script')
    parser.add_argument('-i', '--file', default=os.getcwd() + '/fore.txt', help='File to read')
    args = parser.parse_args()
    file_path = os.path.abspath(args.file)

    config_manager = ConfigManager()
    data, meta = config_manager.read_config_file(file_path)
    path, cfg_path= config_manager.id_meta_cfg(file_path)
    config_manager.get_qstat_and_other()


    config_path = path + '/config.txt'

    if data['project'] == 'rnaseq':
        print (['本分析为转录组测序'])
        rnaseq_ConfigGenerator(config_path, data, cfg_path).run()
    elif data['project'] == 'reseq':
        print ('本分析为重测序')
        reseq_ConfigGenerator(config_path, data, meta, cfg_path).run()
    elif data['project'] == '16s' or data['project'] == '18s' or data['project'] == 'its':
        print ('本分析为16s/18s/ITS')
        # amp_ConfigGenerator(config_path, data, meta, cfg_path).run()
        reseq_ConfigGenerator(config_path, data, meta, cfg_path).run()









if __name__ == "__main__":
    main()




