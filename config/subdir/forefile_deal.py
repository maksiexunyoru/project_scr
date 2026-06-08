import re

class AutoVivification(dict):
    """Implementation of perl's autovivification feature."""
    def __getitem__(self, item):
        try:
            return dict.__getitem__(self, item)
        except KeyError:
            value = self[item] = type(self)()
            return value

class forefile_deal:
    def __init__(self):
        self.data = AutoVivification()
        self.meta = AutoVivification()
        self.sep_counter = 1

    def parse_config_lines(self, file_path):
        with open(file_path, 'r') as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('#'):
                    key, *values = re.split(r'\s+', line)
                    values = [str(v) for v in values]  # Convert all values to strings

                    if key.lower() == 'sep':
                        key = "sep" + str(self.sep_counter)
                        self.sep_counter += 1
                    if key.lower().startswith('sep'):
                        self.data['sep'][key] = ' '.join(values)
                    elif key.lower() == 'com':
                        self.data['group'] = ' '.join(values)
                        self.data['group_keys'] = self.data['group'].split()
                    elif key.lower() in ['project', 'project_name', 'ref', 'ref_url', 'type', 'datapath']:
                        self.data[key] = ' '.join(values)
                    else:
                        project = self.data.get('project', '')
                        if project == 'rnaseq':
                            self.handle_rnaseq(key, values)
                        elif project == 'reseq':
                            self.handle_reseq(key, values)
                        elif project in {'16s', '18s', 'its'}:
                            self.handle_16s_18s_its(key, values)
                        else:
                            print(f"未知项目类型: {project}")

    def handle_rnaseq(self, key, values):
        if len(values) == 1:
            self.meta[key]['group'] = values[0]
        elif len(values) == 2:
            self.meta[key]['new_name'] = values[0]
            self.meta[key]['group'] = values[1]

    def handle_reseq(self, key, values):
        if len(values) == 1:
            self.meta[key]['new_name'] = values[0]
        elif len(values) > 1:
            print(f"{key} 有多个值,请检查")

    def handle_16s_18s_its(self, key, values):
        group_keys_len = len(self.data.get('group_keys', []))
        if len(values) == 1:
            self.meta[key]['group'] = values[0]
        elif len(values) == 2:
            if group_keys_len == 1:
                self.meta[key]['new_name'] = values[0]
                self.meta[key]['group'] = values[1]
            elif group_keys_len == 2:
                self.meta[key]['group'] = values[0]
                self.meta[key]['group2'] = values[1]
            else:
                print('检查你的com键')
        elif len(values) == 3:
            self.meta[key]['new_name'] = values[0]
            self.meta[key]['group'] = values[1]
            self.meta[key]['group2'] = values[2]

