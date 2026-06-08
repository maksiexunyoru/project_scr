def type_database(config_path, species_input):
    species_file = species_input.upper()

    base_path_dict = {
        'nr_nt': '/share/backup01/database/blastdb/nr_splited',
        'TrEMBL': '/share/backup01/database/blastdb/trembl_splited',
        'kegg_keep_pathway': '/share/backup01/database/kegg_kobas3/kegg_database/pathways_',
        'Kegg': '/share/backup01/database/kegg_kobas3/kegg_database/kegg_divide',
        'String': '/share/backup01/database/STRING/latest'
    }
    species_mapping = {
    'nr_nt': {'ARC': 'UNA', 'BCT': 'BCT', 'HUM': 'PRI', 'INV': 'INV', 'MAM': 'MAM', 'PHG': 'PHG', 'PLN': 'PLN', 'FUN': 'PLN', 'PRI': 'PRI', 'ROD': 'ROD', 'VRL': 'VRL', 'VRT': 'VRT', 'SYN': 'SYN', 'UNA': 'UNA', 'ENV': 'ENV'},
    'TrEMBL': {'ARC': 'archaea', 'BCT': 'bacteria', 'HUM': 'human', 'FUN': 'fungi', 'INV': 'invertebrates', 'MAM': 'mammals', 'PHG': 'viruses', 'PLN': 'plants', 'PRI': 'mammals', 'ROD': 'rodents', 'VRL': 'viruses', 'VRT': 'vertebrates', 'UNA': '', 'SYN': '', 'ENV': ''},
    'kegg_keep_pathway': {'ARC': 'n', 'BCT': 'bacteria', 'HUM': 'human', 'INV': 'animal', 'MAM': 'animal', 'PHG': 'n', 'PLN': 'plant', 'FUN': 'fungi', 'PRI': 'animal', 'ROD': 'animal', 'VRL': 'n', 'VRT': 'animal', 'SYN': 'n', 'UNA': 'n', 'ENV': 'n'},
    'Kegg': {'ARC': 'Archaea', 'BCT': 'Bacteria', 'HUM': 'Animals', 'INV': 'Animals', 'MAM': 'Animals', 'PHG': 'Protists', 'PLN': 'Plants', 'FUN': 'Fungi', 'PRI': 'Animals', 'ROD': 'Animals', 'VRL': 'Protists', 'VRT': 'Animals', 'SYN': 'Protists', 'UNA': 'Protists', 'ENV': 'Protists'},
    'String': {'ARC': 'ENV', 'BCT': 'BCT', 'HUM': 'PRI', 'INV': 'INV', 'MAM': 'MAM', 'PHG': 'ENV', 'PLN': 'PLN', 'FUN': 'PLN', 'PRI': 'PRI', 'ROD': 'ROD', 'VRL': 'ENV', 'VRT': 'VRT', 'SYN': 'ENV', 'UNA': 'ENV', 'ENV': 'ENV'}
    }



    with open(config_path, 'a') as f:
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
                        f.write(f"Swissprot    /share/backup01/database/blastdb/swissprot/uniprot_sprot.fasta\n")
                    elif key == 'String' and full_name:
                        f.write(f"string_actions    {base_path_dict[key]}/{full_name}_actions.txt\n")
                        f.write(f"string_links    {base_path_dict[key]}/{full_name}_links.txt\n")
                        f.write(f"string_sequences    {base_path_dict[key]}/{full_name}_sequences.fa\n")
                        if full_name == 'PLN' or full_name == 'FUN':
                            f.write(f"TF_sequences    /share/backup01/database/blastdb/transcription_factors/PLN_protein.sequences.fa\n")
                            f.write(f"CNCI_type    pl\n")
                        else:
                            f.write(f"TF_sequences    /share/backup01/database/blastdb/transcription_factors/MAM_protein.sequences.fa\n")
                            f.write(f"CNCI_type    ve\n\n\n")
                    elif key == 'Kegg' and full_name:
                        f.write(f"{key}    {base_path_dict[key]}/{full_name}.fa\n")
                        f.write(f"Pfam    /share/backup01/database/blastdb/pfam/Pfam-A.hmm\n")
                        f.write(f"Cog    /share/backup01/database/blastdb/cog/myva\n")
                        f.write(f"Kog    /share/backup01/database/blastdb/kog/kyva\n")
                    elif key == 'kegg_keep_pathway' and full_name != 'n':
                        f.write(f"{key}   {base_path_dict[key]}{full_name}.txt\n")




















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