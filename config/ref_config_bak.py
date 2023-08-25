#!/share/work/biosoft/python/Python3/bin/python3

"""

Purpose, profile generation
Version, v1.0
Adaptation, rnaseq, reseq
Author, Xun
Mail, makise.kurisu.yoru@gmail.com
Date, 2023-06-15

"""

import re , os , argparse, subprocess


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
        perl_command = 'perl /home/wanghj/project_scr/config/get_data_cfg_ref.pl -idlist {} -o {} -id {}'.format(file_id, file_cfg, self.data['datapath'])
        result = subprocess.run(perl_command, shell=True, capture_output=True, text=True)
    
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
        species_file = species_input.upper()

        base_path_dict = {
            'nr_nt': '/share/work/database/blastdb/nr_splited',
            'TrEMBL': '/share/work/database/blastdb/trembl_splited',
            'kegg_keep_pathway': '/share/work/database/kegg_kobas3/kegg_database/pathways_',
            'Kegg': '/share/work/database/kegg_kobas3/kegg_database/kegg_divide',
            'String': '/share/work/database/STRING/latest'
        }
        species_mapping = {
        'nr_nt': {'ARC': 'UNA', 'BCT': 'BCT', 'HUM': 'PRI', 'INV': 'INV', 'MAM': 'MAM', 'PHG': 'PHG', 'PLN': 'PLN', 'FUN': 'PLN', 'PRI': 'PRI', 'ROD': 'ROD', 'VRL': 'VRL', 'VRT': 'VRT', 'SYN': 'SYN', 'UNA': 'UNA', 'ENV': 'ENV'},
        'TrEMBL': {'ARC': 'archaea', 'BCT': 'bacteria', 'HUM': 'human', 'FUN': 'fungi', 'INV': 'invertebrates', 'MAM': 'mammals', 'PHG': 'viruses', 'PLN': 'plants', 'PRI': 'mammals', 'ROD': 'rodents', 'VRL': 'viruses', 'VRT': 'vertebrates', 'UNA': '', 'SYN': '', 'ENV': ''},
        'kegg_keep_pathway': {'ARC': 'n', 'BCT': 'bacteria', 'HUM': 'human', 'INV': 'animal', 'MAM': 'animal', 'PHG': 'n', 'PLN': 'plant', 'FUN': 'fungi', 'PRI': 'animal', 'ROD': 'animal', 'VRL': 'n', 'VRT': 'animal', 'SYN': 'n', 'UNA': 'n', 'ENV': 'n'},
        'Kegg': {'ARC': 'Archaea', 'BCT': 'Bacteria', 'HUM': 'Animals', 'INV': 'Animals', 'MAM': 'Animals', 'PHG': 'Protists', 'PLN': 'Plants', 'FUN': 'Fungi', 'PRI': 'Animals', 'ROD': 'Animals', 'VRL': 'Protists', 'VRT': 'Animals', 'SYN': 'Protists', 'UNA': 'Protists', 'ENV': 'Protists'},
        'String': {'ARC': 'ENV', 'BCT': 'BCT', 'HUM': 'PRI', 'INV': 'INV', 'MAM': 'MAM', 'PHG': 'ENV', 'PLN': 'PLN', 'FUN': 'PLN', 'PRI': 'PRI', 'ROD': 'ROD', 'VRL': 'ENV', 'VRT': 'VRT', 'SYN': 'ENV', 'UNA': 'ENV', 'ENV': 'ENV'}
        }



        with open(self.config_path, 'a') as f:
            f.write('### DataBase ###########################' + '\n\n')
            for key in base_path_dict.keys():
                for abbr, full_name in species_mapping[key].items():
                    if abbr == species_file:
                        if key == 'nr_nt' and full_name:
                            f.write(f"nr    {base_path_dict[key]}/{full_name}_nr.fa\n")
                            f.write(f"nt    {base_path_dict[key]}/{full_name}_nt.fa\n")
                        elif key == 'TrEMBL':
                            if full_name:
                                f.write(f"TrEMBL    {base_path_dict[key]}/uniprot_trembl_{full_name}.fasta\n")
                            else:
                                f.write("TrEMBL    /share/nas2/database/uniprot/knowledgebase/current/complete/uniprot_trembl.fasta\n")
                            f.write(f"Swissprot    /share/work/database/blastdb/swissprot/uniprot_sprot.fasta\n")
                        elif key == 'String' and full_name:
                            f.write(f"string_actions    {base_path_dict[key]}/{full_name}_actions.txt\n")
                            f.write(f"string_links    {base_path_dict[key]}/{full_name}_links.txt\n")
                            f.write(f"string_sequences    {base_path_dict[key]}/{full_name}_sequences.fa\n")
                            if full_name == 'PLN' or full_name == 'FUN':
                                f.write(f"TF_sequences    /share/work/database/blastdb/transcription_factors/PLN_protein.sequences.fa\n")
                                f.write(f"CNCI_type    pl\n")
                            else:
                                f.write(f"TF_sequences    /share/work/database/blastdb/transcription_factors/MAM_protein.sequences.fa\n")
                                f.write(f"CNCI_type    ve\n\n\n")
                        elif key == 'Kegg' and full_name:
                            f.write(f"{key}    {base_path_dict[key]}/{full_name}.fa\n")
                            f.write(f"Pfam    /share/work/database/blastdb/pfam/Pfam-A.hmm\n")
                            f.write(f"Cog    /share/work/database/blastdb/cog/myva\n")
                            f.write(f"Kog    /share/work/database/blastdb/kog/kyva\n")
                        elif key == 'kegg_keep_pathway' and full_name != 'n':
                            f.write(f"{key}   {base_path_dict[key]}{full_name}.txt\n")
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







def main():
    global data
    parser = argparse.ArgumentParser(description='Read fore file script')
    parser.add_argument('-i', '--file', default=os.getcwd() + '/fore.txt', help='File to read')
    args = parser.parse_args()
    file_path = os.path.abspath(args.file)

    config_manager = ConfigManager()
    data, meta = config_manager.read_config_file(file_path)
    path, cfg_path= config_manager.id_meta_cfg(file_path)



    config_path = path + '/config.txt'

    if data['project'] == 'rnaseq':
        print (['本分析为转录组测序'])
        rnaseq_ConfigGenerator(config_path, data, cfg_path).run()
    elif data['project'] == 'reseq':
        print ('本分析为重测序')
        reseq_ConfigGenerator(config_path, data, meta, cfg_path).run()








if __name__ == "__main__":
    main()
































'''
    species_mapping = {
        'nr_nt': {
            'ARC': 'UNA',   
            'BCT': 'BCT',
            'HUM': 'PRI',
            'INV': 'INV',
            'MAM': 'MAM',
            'PHG': 'PHG',
            'PLN': 'PLN',
            'FUN': 'PLN',
            'PRI': 'PRI',
            'ROD': 'ROD',
            'VRL': 'VRL',
            'VRT': 'VRT',
            'SYN': 'SYN',
            'UNA': 'UNA',
            'ENV': 'ENV',
        },
        'TrEMBL': {
            'ARC': 'archaea',
            'BCT': 'bacteria',
            'HUM': 'human',
            'FUN': 'fungi',            
            'INV': 'invertebrates',
            'MAM': 'mammals',
            'PHG': 'viruses',
            'PLN': 'plants',
            'PRI': 'mammals',
            'ROD': 'rodents',
            'VRL': 'viruses',
            'VRT': 'vertebrates',
            'UNA': '',
            'SYN': '',
            'ENV': '',
        },
        'Kegg': {
            'ARC': 'Archaea',   
            'BCT': 'Bacteria',
            'HUM': 'Animals',
            'INV': 'Animals',
            'MAM': 'Animals',
            'PHG': 'Protists',
            'PLN': 'Plants',
            'FUN': 'Fungi',
            'PRI': 'Animals',
            'ROD': 'Animals',
            'VRL': 'Protists',
            'VRT': 'Animals',
            'SYN': 'Protists',
            'UNA': 'Protists',
            'ENV': 'Protists',
        },
        'String': {
            'ARC': 'ENV',   
            'BCT': 'BCT',
            'HUM': 'PRI',
            'INV': 'INV',
            'MAM': 'MAM',
            'PHG': 'ENV',
            'PLN': 'PLN',
            'FUN': 'PLN',
            'PRI': 'PRI',
            'ROD': 'ROD',
            'VRL': 'ENV',
            'VRT': 'VRT',
            'SYN': 'ENV',
            'UNA': 'ENV',
            'ENV': 'ENV',
        }
        'keep_pathway': {
            'ARC': 'n', 
            'BCT': 'bacteria',
            'HUM': 'human',
            'INV': 'animal',
            'MAM': 'animal',
            'PHG': 'n',
            'PLN': 'plant',
            'FUN': 'fungi',
            'PRI': 'animal',
            'ROD': 'animal',
            'VRL': 'n',
            'VRT': 'animal',
            'SYN': 'n',
            'UNA': 'n',
            'ENV': 'n',      
        }
    }
'''