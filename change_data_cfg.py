import os, re

name = 'name.txt'
file_path = 'data.cfg'

#换字符串
def updateFile(fun, file, old_str, *new_str):
    with open(file, "r") as f1, open("%s.bak" % file, "w") as f2:
        if fun == 1:
            for i in f1:
                if 'share' not in i:
                    f2.write(re.sub(old_str, *new_str, i))
                else:
                    f2.write(i)
        if fun == 0:
            lines = f1.readlines()
            for i in lines:
                if old_str not in i:
                    f2.write(i)
    os.remove(file)
    os.rename("%s.bak" % file, file)

#这两是修改data.cfg
def dic():
    with open (name,'r',encoding='utf-8') as f:
        content = f.readlines()   
    content = [x.strip() for x in content]
    global c_dict
    c_dict={}
    for line in content:
        key, value = line.split('\t')
        c_dict[key + '>'] = value+ '>'
        c_dict[' ' + key] = ' ' + value
def main():
    with open(file_path) as g,open("%s.bak" % file_path,'w') as h:
        p = g.read()
        for key,value in c_dict.items():
            p = p.replace(key,value)
        h.write(p)
    os.remove(file_path)
    os.rename("%s.bak" % file_path, file_path)

dic()
main()
