import os
import argparse

class PerlConverter:
    def __init__(self, idlist, id, output="data.cfg", meta=None):
        self.idlist = idlist
        self.id = os.path.abspath(id)
        self.output = output
        self.meta = meta
        self.sample = {}
        self.reportID = {}
        self.amp = 0

    def run(self):
        self.read_info()
        self.read_directory(self.id)
        sample_num = len(self.sample)
        print("\nget data sample num :{}".format(sample_num))

        for k in self.reportID.keys():
            if k not in self.sample:
                print("ID: {} not get data, please check".format(k))
        self.writeConfig()

    def read_info(self):
        with open(self.idlist, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                s, v = line.split()
                self.sample[s] = {"fq1": 0}
                self.sample[s]["mName"] = v if v else s
                if s in self.reportID:
                    raise ValueError("please check duplicated ID : {}".format(s))
                else:
                    self.reportID[s] = 1

    def read_directory(self, dir):
        for filename in os.listdir(dir):
            filepath = os.path.join(dir, filename)
            if os.path.isdir(filepath):
                self.read_directory(filepath)
            elif filename.endswith(('.fq', '.fastq')):
                for s in self.sample.keys():
                    if self.amp:
                        if self.sample[s]["mName"] in filename:
                            if "raw_1" in filename:
                                self.sample[s]["fq1"] = filepath
                            elif "raw_2" in filename:
                                self.sample[s]["fq2"] = filepath
                    else:
                        if filename.startswith(self.sample[s]["mName"]):
                            if "_1." in filename or "R1." in filename:
                                self.sample[s]["fq1"] = filepath
                            elif "_2." in filename or "R2." in filename:
                                self.sample[s]["fq2"] = filepath
                            else:
                                self.sample[s]["fq1"] = filepath

    def writeConfig(self):
        with open(self.output, 'w') as f:
            f.write("<sample>\n")
            for s, attrs in self.sample.items():
                f.write("\t<{}>\n".format(s))
                for k, v in attrs.items():
                    f.write("\t\t{}  {}\n".format(k, v))
                f.write("\t</{}>\n".format(s))
            f.write("</sample>\n")
            f.write("<sample_id_check>\n")
            for s, attrs in self.sample.items():
                f.write("\t{}  {}\n".format(s, attrs["mName"]))
            f.write("</sample_id_check>\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-idlist", required=True, help="Input file")
    parser.add_argument("-id", required=True, help="data dir")
    parser.add_argument("-o", default="data.cfg", help="output file")
    args = parser.parse_args()

    converter = PerlConverter(args.idlist, args.id, args.o)
    converter.run()
